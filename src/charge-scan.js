/* Quasi-Monte Carlo comparison of lateral collection. Identical Float32
   samples on CPU and GPU. Each point carries equal charge within one source. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js");
const charge=L.q*1e15;
function radicalInverse(i,base){
 let factor=1/base,value=0;
 while(i){
   value+=(i%base)*factor;
   i=Math.floor(i/base);
   factor/=base;
 }
 return value;
}
function distribution(r,profile,particle){
 const {g,p,field}=r;
 const bands=[];
 let weight=0;
 for(let i=0;i<g.nz;i++){
   if(!g.active[i]||g.x[i]>=g.back)continue;
   const dz=g.dz[i]*1e6,x=g.x[i]*1e6;
   const efficiency=p.collection*Math.exp(-Math.max(0,x-dz/2)/p.photoDepth)*
     (-Math.expm1(-dz/p.photoDepth))*p.photoDepth/dz;
   const n=particle?1:g.nr;
   for(let j=0;j<n;j++){
     const a=i*g.nr+j;
     const pairs=particle?profile[i].particle_pairs_um*dz:field.pairs[a]*g.volume[a]*1e6;
     if(!(efficiency*pairs>0))continue;
     weight+=efficiency*pairs;
     bands.push({x,edge:weight,inner:(g.R[j]*1e6)**2,outer:(g.R[j+1]*1e6)**2});
   }
 }
 return {weight,bands};
}
function sample(r,result,settings,count=65536){
 if(!Number.isInteger(count)||count<=0||count>1048576)throw Error("Некорректный объём выборки.");
 const {p}=r,points=new Float32Array(count*4),total=[];
 for(let arm=0;arm<2;arm++){
   const {bands,weight}=distribution(r,result.profile,arm);
   total.push(weight*charge);
   if(!weight)continue;
   let index=0;
   for(let i=0;i<count;i++){
     const target=(i+.5)*weight/count;
     while(index+1<bands.length&&bands[index].edge<target)index++;
     const {x,inner,outer}=bands[index];
     const u=radicalInverse(i+1,2),angle=2*Math.PI*radicalInverse(i+1,3);
     const radius=arm?settings.spread*Math.sqrt(-2*Math.log(u)):Math.sqrt(inner+(outer-inner)*u);
     const variance=2*p.D*1e-4*x/settings.velocityE;
     const diffusion=Math.sqrt(-2*variance*Math.log(radicalInverse(i+1,5)));
     const phase=2*Math.PI*radicalInverse(i+1,7);
     const at=4*i+arm*2;
     points[at]=radius*Math.cos(angle)+diffusion*Math.cos(phase);
     points[at+1]=radius*Math.sin(angle)+diffusion*Math.sin(phase);
   }
 }
 const extent=Math.max(p.L,4*settings.spread,2*r.b.waist*1e6,p.offset);
 const offsets=Float32Array.from({length:257},(_,i)=>(i-128)*extent/128);
 return {points,total,offsets,count,halfLength:Math.fround(p.L/2),halfWidth:Math.fround(p.W/2)};
}
// Sorted offsets give one contiguous acceptance interval per event.
function cpuScan(input){
 const {points,offsets,count,halfLength,halfWidth}=input;
 const hits=new Uint32Array(2*offsets.length);
 function boundary(value,after){
   let lo=0,hi=offsets.length;
   while(lo<hi){
     const m=(lo+hi)>>>1;
     const distance=Math.fround(offsets[m]+value);
     if(after?distance<=halfLength:distance< -halfLength)lo=m+1;else hi=m;
   }
   return lo;
 }
 for(let arm=0;arm<2;arm++){
   const changes=new Int32Array(offsets.length+1);
   for(let i=0;i<count;i++){
     const at=i*4+arm*2;
     if(Math.abs(points[at+1])>halfWidth)continue;
     changes[boundary(points[at],false)]++;
     changes[boundary(points[at],true)]--;
   }
   let sum=0;
   for(let i=0;i<offsets.length;i++){
     sum+=changes[i];
     hits[2*i+arm]=sum;
   }
 }
 return hits;
}
const kernel=String.raw`
@group(0) @binding(0) var<storage,read> points: array<vec4f>;
@group(0) @binding(1) var<storage,read> offsets: array<f32>;
@group(0) @binding(2) var<storage,read> halfSize: vec2f;
@group(0) @binding(3) var<storage,read_write> counts: array<vec2u>;
var<workgroup> partial: array<vec2u,128>;
@compute @workgroup_size(128)
fn main(@builtin(workgroup_id) group: vec3u,@builtin(local_invocation_index) lane: u32) {
  let shift=vec2f(offsets[group.x],0);
  var sum=vec2u(0);
  for(var i=lane;i<arrayLength(&points);i+=128u){
    let p=points[i];
    sum+=vec2u(select(0u,1u,all(abs(p.xy+shift)<=halfSize)),
               select(0u,1u,all(abs(p.zw+shift)<=halfSize)));
  }
  partial[lane]=sum;
  workgroupBarrier();
  for(var step=64u;step>0u;step/=2u){
    if(lane<step){partial[lane]+=partial[lane+step];}
    workgroupBarrier();
  }
  if(lane==0u){counts[group.x]=partial[0];}
}`;
async function gpuScan(input){
 const adapter=await root.navigator?.gpu?.requestAdapter({powerPreference:"high-performance"});
 if(!adapter||adapter.info?.isFallbackAdapter)throw Error("Нет аппаратного WebGPU");
 const {points,offsets,halfLength,halfWidth}=input;
 const device=await adapter.requestDevice();
 const buffers=[];
 function buffer(usage,size,data){
   const b=device.createBuffer({size,usage});
   buffers.push(b);
   if(data)device.queue.writeBuffer(b,0,data);
   return b;
 }
 try{
   device.pushErrorScope("validation");
   const module=device.createShaderModule({code:kernel});
   const pipeline=await device.createComputePipelineAsync({layout:"auto",compute:{module,entryPoint:"main"}});
   const U=GPUBufferUsage,size=offsets.length*8;
   const storage=[points,offsets,new Float32Array([halfLength,halfWidth])].map(a=>buffer(U.STORAGE|U.COPY_DST,a.byteLength,a));
   const output=buffer(U.STORAGE|U.COPY_SRC,size),read=buffer(U.MAP_READ|U.COPY_DST,size);
   const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),
     entries:[...storage,output].map((buffer,binding)=>({binding,resource:{buffer}}))});
   const encoder=device.createCommandEncoder(),pass=encoder.beginComputePass();
   pass.setPipeline(pipeline);pass.setBindGroup(0,group);
   pass.dispatchWorkgroups(offsets.length);pass.end();
   encoder.copyBufferToBuffer(output,0,read,0,size);
   device.queue.submit([encoder.finish()]);
   const error=await device.popErrorScope();
   if(error)throw error;
   await read.mapAsync(GPUMapMode.READ);
   const hits=new Uint32Array(read.getMappedRange()).slice();
   read.unmap();
   return {hits,backend:"WebGPU · "+(adapter.info?.vendor||"GPU")};
 }finally{
   for(const b of buffers)b.destroy();
   device.destroy();
 }
}
async function scan(input,preferGPU=true){
 let output;
 if(preferGPU){
   try{output=await gpuScan(input)}
   catch(error){output={backend:"CPU",reason:String(error.message||error),hits:cpuScan(input)}}
 }else output={backend:"CPU",hits:cpuScan(input)};
 const {offsets,total,count}=input;
 const rows=Array.from(offsets,(offset_um,i)=>({offset_um,
   laser_fC:total[0]*output.hits[2*i]/count,particle_fC:total[1]*output.hits[2*i+1]/count}));
 return {rows,backend:output.backend,reason:output.reason};
}
root.ChargeScan={sample,cpuScan,gpuScan,scan};
if(typeof module!=="undefined")module.exports=root.ChargeScan;
})(globalThis);
