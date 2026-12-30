"use strict";
// Sensitivity of the two-site *observation* model to plasma decay.
// The gain is fixed once at +20 ps, never by labels from the delay scan.
const {record}=require("./wang-analysis.cjs");
const fs=require("node:fs"),path=require("node:path");
const {csv}=require("../src/experiment.js");
function response({density=0,width=10,bare=625,seed=345,fs=200,order=2048,distribution=null,reference=null}={}){
 if(![density,width,bare,seed,fs].every(Number.isFinite)||density<0||width<=0||
    bare<seed||seed<=0||fs<=0||!Number.isInteger(order)||order<16)throw Error("Invalid memory inputs");
 const sigma=Math.hypot(width,fs*.001)/Math.sqrt(8*Math.LN2);
 const gamma=1.7e-21*density; // 1.7e-15 m^3/s times cm^-3, in ps^-1
 if(distribution&&(Math.abs(distribution.reduce((s,r)=>s+r.weight,0)-1)>1e-10||
    distribution.some(r=>!(r.weight>=0&&r.density_cm3>=0&&Number.isFinite(r.weight+r.density_cm3)))))
   throw Error("Invalid density distribution");
 function memory(age){
   if(!distribution)return 1/(1+gamma*age);
   const scaled=1.7e-21*Math.max(0,age-2*fs*.001);
   let m=0;
   for(const r of distribution)m+=r.weight/(1+scaled*r.density_cm3);
   return m;
 }
 function moments(delay){
   let f=0,m=0;
   const lower=Math.max(-9,-delay/sigma),dx=(9-lower)/order;
   for(let i=0;i<order&&dx>0;i++){
     const x=lower+(i+.5)*dx,y=Math.exp(-.5*x*x)*dx/Math.sqrt(2*Math.PI);
     f+=y;m+=y*memory(delay+sigma*x);
   }
   return {f,m};
 }
 const anchor=reference||moments(20);
 const gain=(bare/seed-anchor.f)/anchor.m;
 return (delay,B=700)=>{
   const {f,m}=moments(delay);
   const relative=distribution?.[0]?.relative??1;
   const free=B*(1-f)/bare,front=B*(f+gain*relative*m)/bare;
   return {width_ps:width,delay_ps:delay,density_cm3:density,B_nJ:B,gain,
     seeded:f,memory:m,bare:free,front,score:Math.max(free,front),record:+(Math.max(free,front)>=1)};
 };
}
function spatial(distribution,width=10,order=2048){
 const fn=response({distribution,width,order,density:distribution[0].mean_cm3});
 return [fn(20,400),...Array.from({length:11},(_,i)=>fn(2*i-10))];
}
function energyDependent(base,high,order=2048){
 const at20=spatial(base,10,order)[0];
 const reference={f:at20.seeded,m:at20.memory};
 const fn=response({distribution:high,reference,order,density:high[0].mean_cm3});
 return [at20,...Array.from({length:11},(_,i)=>fn(i*2-10))];
}
// Interpolate only the plasma contribution between the two calculated
// fluences, keeping the anchor at the nominal +20 ps and 400 nJ.
function scanMemory(base,high,{B=700,ps=10,fs=200,mix=0,shift=0,bare=625,seed=345}={}){
 if(ps!==10||fs!==200||![B,mix,shift].every(Number.isFinite)||B<0||mix<0||mix>1||
    Math.abs(shift)>10||!(high[0].relative>0))throw Error("Invalid input for the calibrated 200 fs / 10 ps series");
 const low=response({distribution:base,bare,seed});
 const at20=low(20,400);
 const reference={f:at20.seeded,m:at20.memory};
 const upper=response({distribution:high,reference,bare,seed});
 function calc(delay,energy){
   const a=low(delay+shift,energy),b=upper(delay+shift,energy);
   const m=Math.max(0,Math.min(1,(energy-400)/300));
   const front=a.front+(b.front-a.front)*m;
   const scoreBare=a.bare+mix*front,scoreSeed=front+mix*a.bare;
   const score=Math.max(scoreBare,scoreSeed);
   return {delay_ps:delay,B_nJ:energy,ps,mix,shift,scoreBare,scoreSeed,score,record:+(score>=1)};
 }
 const positive=calc(20,400);
 const scan=Array.from({length:11},(_,i)=>calc(i*2-10,B));
 const zeros=scan.filter(v=>!v.record).map(v=>v.delay_ps);
 return {positive,scan,zeros,gain:at20.gain,weightRatio:high[0].relative,
   outsideProfiles:B<400||B>700,crosses:Boolean(positive.record)&&zeros.join(",")==="-4,-2",
   text:Boolean(positive.record)&&zeros.join(",")==="0,2,4"};
}
function evaluate(density,width){
 const fn=response({density,width});
 return [fn(20,400),...Array.from({length:11},(_,i)=>fn(2*i-10))];
}
function bound(width){
 const absent=n=>evaluate(n,width).filter(r=>!r.record).map(r=>r.delay_ps).join(",");
 if(absent(0)!=="-4,-2")return null;
 let lo=0,hi=1e17;
 while(hi<=1e22&&absent(hi)==="-4,-2"){lo=hi;hi*=2}
 if(hi>1e22)return null;
 for(let i=0;i<54;i++){
   const x=(lo+hi)*.5;
   if(absent(x)==="-4,-2")lo=x;else hi=x;
 }
 return lo;
}
function table(n){
 const data=[];
 for(const width of [10,11]){
   if(!record({ps:width}).crosses)throw Error("Wrong sign");
   for(const density of [0,1e18,1e19,5e19,n,2e20])data.push(...evaluate(density,width));
 }
 return data;
}
module.exports={response,bound,table,evaluate,spatial,energyDependent,scanMemory};
if(require.main===module){
 const seed=require("./study-table.cjs")("march33").find(r=>r.name==="seed");
 const rows=table(seed.nMax_cm3);
 fs.writeFileSync(path.join(__dirname,"../data/memory33.csv"),csv(rows)+"\r\n");
 const weights=["base","joint"].flatMap(grid=>{
   const histogram=require("./study-table.cjs")("overlap33-"+grid);
   const high=require("./study-table.cjs")("overlap33-"+grid+"-700");
   return [...spatial(histogram).map(v=>({grid,shape:400,...v})),
     ...energyDependent(histogram,high).map(v=>({grid,shape:700,...v}))];
 });
 fs.writeFileSync(path.join(__dirname,"../data/sites33.csv"),csv(weights)+"\r\n");
 for(const w of [10,11])console.log(w,bound(w));
}
