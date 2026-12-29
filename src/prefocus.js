/* Forward paraxial propagation in expanding annuli, upstream of the
   bidirectional window. Keep excitation and optical losses on this grid. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js");
const {vec,pi,c,q,e0}=L;

function batch(timing,start,limit){
 const count=Math.max(0,Math.min(limit,timing.count)-start);
 if(!count)return null;
 const averages=timing.power.map(samples=>{
   let sum=0;
   for(let i=start;i<start+count;i++)sum+=samples[i];
   return sum/count;
 });
 return {count,averages};
}

function make(p,b,g){
 const n=g.nr,modes=p.vectorPump?3:1,width=n*modes,port=g.pump.left;
 if(port<=1e-12)return null;
 const focus=p.focus*1e-6,zr=b.zr,w=2*pi*c/(p.lambda*1e-9),k=w*b.n/c;
 const angle=z=>Math.atan((z-focus)/zr);
 const left=angle(0),right=angle(port),waistAtPort=b.radius(port);
 const count=Math.max(16,Math.ceil(p.inletMesh*(36+60*(right-left))));
 const faces=Array.from({length:count+1},(_,i)=>focus+zr*Math.tan(left+(right-left)*i/count));
 faces[0]=0;faces[count]=port;
 const radial={
   nr:n,R:Float64Array.from(g.R,r=>r/waistAtPort),
   radius:Float64Array.from(g.radius,r=>r/waistAtPort),
   area:Float64Array.from(g.area,a=>a/(waistAtPort**2))
 };
 const stages=Array.from({length:count},(_,i)=>{
   const a=faces[i],z=faces[i+1],distance=z-a;
   const step=(angle(z)-angle(a))/2;
   const operators=Array.from({length:modes},(_,m)=>({
     forward:root.CausalPump.diffraction(radial,m,step,2,true),
     inverse:root.CausalPump.diffraction(radial,m,-step,2,true)
   }));
   return {distance,areaScale:b.radius((a+z)/2)**2,operators};
 });
 const curvature=(port-focus)/((port-focus)**2+zr*zr);
 const cs=Float64Array.from(g.radius,r=>Math.cos(.5*k*curvature*r*r));
 const sn=Float64Array.from(g.radius,r=>Math.sin(.5*k*curvature*r*r));
 const dose=vec(count*n),density=vec(count*n),A=vec(width),B=vec(width),AI=vec(width),BI=vec(width);
 const stats={absorbed:[0,0],two:0,carriers:0,port:[0,0],phase:0,edge:0,maxDensity:0,peakDose:0,doseZ_um:null,planes:count,minDz_um:Math.min(...stages.map(s=>s.distance))*1e6};
 const coupling=q*q/(e0*.18*9.1093837e-31*(w*w+9e28));
 const gamma=p.gammaPair*1e-6,k0=w/c;
 function pass(stage,re,im,inverse){
   for(let m=0;m<modes;m++)stage.operators[m][inverse?"inverse":"forward"](re,im,m*n);
 }
 function chirp(re,im,sign){
   for(let i=0;i<width;i++){
     const x=re[i],y=im[i],a=cs[i%n],v=sign*sn[i%n];
     re[i]=x*a-y*v;im[i]=x*v+y*a;
   }
 }
 // Use a common physical focal-plane pupil when moving the entrance port.
 // Back-propagation through the linear similarity model initializes z=0.
 const focalGrid={
   nr:n,radius:Float64Array.from(radial.radius,r=>r*b.waist),
   area:Float64Array.from(radial.area,a=>a*b.waist*b.waist),
   rmax:radial.R[n]*b.waist
 };
 const plane=[p.focus*1e-6,p.focusB*1e-6];
 const waists=[b.waist,b.pair.B.waist];
 const surface=plane.map((z,a)=>{
   const {re,im}=root.CausalPump.launch(p,b,focalGrid,z,waists[a],p.vectorPump,focus);
   const length=-left;
   const steps=Math.max(32,Math.ceil(90*p.inletMesh*length));
   for(let m=0;m<modes;m++){
     const inverse=root.CausalPump.diffraction(radial,m,-length/steps,2,true);
     for(let j=0;j<steps;j++)inverse(re,im,m*n);
   }
   return {re,im};
 });
 function advance(powerA,powerB,dt){
   const pa=Math.sqrt(powerA),pb=Math.sqrt(powerB);
   for(let i=0;i<width;i++){
     A[i]=surface[0].re[i]*pa;AI[i]=surface[0].im[i]*pa;
     B[i]=surface[1].re[i]*pb;BI[i]=surface[1].im[i]*pb;
   }
   for(let i=0;i<count;i++){
     const stage=stages[i],d=stage.distance;
     pass(stage,A,AI,false);pass(stage,B,BI,false);
     let edge=0,total=0;
     for(let j=0;j<n;j++){
       const cell=i*n+j,area=radial.area[j]*stage.areaScale;
       let power0=0,power1=0;
       for(let m=0;m<modes;m++){
         const h=m*n+j;
         power0+=A[h]**2+AI[h]**2;power1+=B[h]**2+BI[h]**2;
       }
       const power=power0+power1,I=power/area,nc=density[cell];
       const real=b.n*b.n-coupling*nc,loss=coupling*nc*3e14/w;
       const index=Math.sqrt((Math.hypot(real,loss)+real)/2);
       const fca=nc?k0*loss/index:0;
       const a=b.alpha+fca+p.parasitic*100;
       const [out,one,two]=L.attenuation(I,a,b.beta,d);
       const pairs=(a?one*b.alpha/a:0)/b.photon+two/(2*b.photon)+
         (a?one*fca/a:0)*p.ionShare*Math.max(0,1-nc/5e28)/(1.5*b.m.gap*q);
       density[cell]=root.PulsePair.decay(nc,pairs*dt/d,dt,gamma);
       stats.maxDensity=Math.max(stats.maxDensity,density[cell]);
       if(!power)continue;
       const absorbed=dt*area*(one+two),fraction=power0/power;
       dose[cell]+=(one+two)*dt/d;
       if(dose[cell]*1e-6>stats.peakDose){
         stats.peakDose=dose[cell]*1e-6;
         stats.doseZ_um=(faces[i]+faces[i+1])*.5e6;
       }
       stats.absorbed[0]+=absorbed*fraction;stats.absorbed[1]+=absorbed*(1-fraction);
       stats.two+=two*area*dt;stats.carriers+=pairs*area*dt;
       const phase=k0*d*(index-b.n+p.kerr*1e-4*(I+out)/2);
       if(I>1e-5*(powerA+powerB)/stage.areaScale)stats.phase=Math.max(stats.phase,Math.abs(phase));
       const amp=Math.sqrt(out/I),cr=amp*Math.cos(phase),ci=amp*Math.sin(phase);
       for(let m=0;m<modes;m++){
         const h=m*n+j,x=A[h],y=AI[h],z=B[h],v=BI[h];
         A[h]=x*cr-y*ci;AI[h]=x*ci+y*cr;B[h]=z*cr-v*ci;BI[h]=z*ci+v*cr;
       }
       total+=power;if(j>=.88*n)edge+=power;
     }
     if(total>1e-8*(powerA+powerB))stats.edge=Math.max(stats.edge,edge/total);
     pass(stage,A,AI,false);pass(stage,B,BI,false);
   }
   chirp(A,AI,1);chirp(B,BI,1);
   for(let i=0;i<width;i++){
     stats.port[0]+=(A[i]**2+AI[i]**2)*dt;
     stats.port[1]+=(B[i]**2+BI[i]**2)*dt;
     if(pa){A[i]/=pa;AI[i]/=pa}
     if(pb){B[i]/=pb;BI[i]/=pb}
   }
   return [{re:A,im:AI},{re:B,im:BI}];
 }
 function relax(dt){
   for(let j=0;j<density.length;j++)density[j]/=1+gamma*density[j]*dt;
 }
 const parts=surface.map(({re,im})=>{
   const sums=[0,0,0];
   for(let i=0;i<re.length;i++)sums[Math.floor(i/n)]+=re[i]*re[i]+im[i]*im[i];
   return sums;
 });
 return {advance,relax,stats,parts};
}
root.Prefocus={make,batch};
if(typeof module!=="undefined")module.exports=root.Prefocus;
})(globalThis);
