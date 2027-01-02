"use strict";
// Independent homogeneous, dilute-O-reservoir test at r=0, z=8 µm.
// [V, VO, VO2, 1] normalized to initial VO. Column-vector convention.
// Exponentiate each interval with its own rates. Keep the order of the
// intervals (including time between shots) before raising one cycle to N.
const X=require("../src/oxygen.js"),A=require("../src/oxide43.js"),K=require("../src/anneal41.js");
const H=require("../src/heating41.js"),F=require("../src/source43.js");
const {write}=require("./study41.cjs");
const eye=()=>Float64Array.from({length:16},(_,i)=>+(i%5===0));
function mul(a,b){
 const c=new Float64Array(16);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)c[4*i+j]+=a[4*i+k]*b[4*k+j];
 return c;
}
function power(m,n){
 let r=eye();
 for(;n;n=Math.floor(n/2)){
   if(n%2)r=mul(m,r);
   m=mul(m,m);
 }
 return r;
}
function step({v,d,k,r,y},prompt){
 const a=Float64Array.of(-v,d,0,prompt?0:y,v,-k-d,r,prompt?y:0,0,k,-r,0,0,0,0,0);
 const m=eye(),s=Math.max(0,Math.ceil(Math.log2(8*Math.max(v,d+k,r,y))));
 for(let i=0;i<16;i++)a[i]*=2**-s;
 let term=eye();
 for(let n=1;n<=13;n++){
   term=mul(a,term);
   for(let i=0;i<16;i++)m[i]+=term[i]/=n;
 }
 return power(m,2**s);
}
function replay(steps,pulses,prompt=false,release=false,average=false){
 const rates=steps.map(t=>({...t,d:release?t.d:0}));
 const sum=rates.reduce((a,t)=>{for(const key of Object.keys(a))a[key]+=t[key];return a},{v:0,d:0,k:0,r:0,y:0});
 let m=eye();
 for(const t of average?[sum]:rates)m=mul(step(t,prompt),m);
 m=power(m,pulses);
 const V=m[1]+m[3],VO=m[5]+m[7],VO2=m[9]+m[11],newV=pulses*sum.y;
 const residual=Math.abs(V+VO+VO2-1-newV);
 if(!(residual<1e-6&&Math.min(V,VO,VO2)>=0))throw Error("V balance failed");
 return {...sum,newV,V,VO,VO2,residual,removed_pct:100*(1-V-VO)};
}
function trace(c){
 const rows=[];
 const h=A.heat(c,{observer:(g,lut,out,T0)=>{
   const hook=A.observe(c,g,lut,out,T0);
   const [l,h,w]=H.bracket(g.z,c.center_um*1e-6);
   const value=x=>x[l*g.nr]*(1-w)+x[h*g.nr]*w;
   let y=0;
   return (H,dt,n,p)=>{
     hook(H,dt,n,p);
     const z=value(out.photoFP)+value(out.thermalFP);
     rows.push({dt,y:(z-y)*c.survival/c.density_cm3});
     y=z;
   };
 }});
 const gap=c.seconds/c.pulses-rows.reduce((s,t)=>s+t.dt,0);
 if(gap<0)throw Error("Pulse interval too short");
 rows.push({dt:gap,y:0});
 return rows.map(({dt,y},i)=>({dt,y,lo:h.thermal[i].axis_K,hi:h.thermal[i+1]?.axis_K??c.bath_K}));
}
function local(c,rows,bindV=1.8){
 const ambient=F.create(c).rate(c.bath_K)*c.survival/c.density_cm3;
 return rows.map(({lo,hi,dt,y},i)=>{
   const z={v:0,d:0,k:0,r:0,y:y+dt*ambient};
   // As in the field solver, the cold gap is at bath temperature.
   for(const T of [i===rows.length-1?hi:lo,hi]){
     const a=A.rates(c,T),D=.0012*Math.exp(-.45/(K.kB*T));
     const cap=K.cap*(D+a.O);
     z.v+=.5*dt*cap*c.oxygen_cm3;
     z.d+=.5*dt*cap*F.sites_cm3*Math.exp(-bindV/(K.kB*T));
     z.k+=.5*dt*a.capture*c.oxygen_cm3;
     z.r+=.5*dt*a.reverse;
   }
   return z;
 });
}
function study(){
 const a=[];
 for(const quality of [1,2,3]){
   const {c}=X.setup({quality}),rows=trace(c);
   for(const bind_eV of [1.1,1.6]){
     for(const [mode,bindV] of [["prompt",0],["capture",0],["release",1.5],["release",1.8],["release",2.1]]){
       const steps=local({...c,bind_eV},rows,bindV);
       const args=[steps,c.pulses,mode==="prompt",mode==="release"];
       const result=replay(...args),avg=replay(...args,true);
       a.push({quality,bind_eV,mode,bindV,...result,avg_pct:avg.removed_pct,error_pp:avg.removed_pct-result.removed_pct});
       console.log(quality,bind_eV,mode,bindV,result.removed_pct,avg.removed_pct);
     }
   }
 }
 write("replay43",a);
}
if(require.main===module)study();
module.exports={step,power,replay,trace,local};
