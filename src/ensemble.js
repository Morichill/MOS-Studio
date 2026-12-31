"use strict";
// Reuse equilibrium and optical quadrature across statistically independent
// point-process realizations. No state persists across shots.
const J=require("./junction.js"),D=require("./drift.js"),I=require("./illumination.js");
const T=require("./transient.js"),M=require("./mos2d.js");
function moments(rows,key){
 const x=rows.map(r=>r[key]).sort((a,b)=>a-b),n=x.length;
 const mean=x.reduce((s,v)=>s+v/n,0),variance=x.reduce((s,v)=>s+(v-mean)**2/(n-1),0);
 const median=x.length%2?x[(n-1)/2]:.5*(x[n/2]+x[n/2-1]);
 return {mean,sd:Math.sqrt(variance),standardError:Math.sqrt(variance/n),
   p05:x[Math.ceil(.05*n)-1],median,p95:x[Math.ceil(.95*n)-1]};
}
function ensemble(raw,progress=()=>{}){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid ensemble");
 const {shots=32,first=1,...base}=raw;
 if(!Number.isInteger(shots)||shots<2||shots>10000||!Number.isInteger(first)||first<1||
    first+shots>4294967296||base.time?.shotSeed)throw Error("Invalid shots or first index");
 const P=require("./complementary.js"),complement=raw.device?.channel==="p";
 const config=M.settings(complement?P.dual(base):base);
 if(config.mode!=="pulse")throw Error("Use pulse mode for shots");
 const {device:p,light:l,time:t,heat:h}=config;
 const g=J.makeGrid(p),d=D.make(p,g),opt=I.illuminate(p,g,l,!!h?.fca),dc=d.dc(),samples=[];
 function calculate(shotSeed){
   const {report:r}=T.trace(p,g,l,{...t,detail:"summary",shotSeed},opt,d,dc,h);
   const v=r.ports.D,b=r.balance;
   const sign=complement?-1:1;
   return {seed:shotSeed,born:r.shot?.born??opt.report.born*t.cycles,peak_mA:sign*v.peak_mA,read_mA:sign*v.readPeak_mA,
     QD_fC:sign*v.Q_fC,QS_fC:sign*r.ports.S.Q_fC,holes:complement?r.finalN:r.finalH,work_fJ:r.work_fJ,kcl_mA:b.kcl_mA,
     deltaPairs:Math.max(Math.abs(b.nError),Math.abs(b.pError),Math.abs(b.trapError),Math.abs(b.generationError))};
 }
 const continuous=calculate(0);
 for(let i=0;i<shots;i++){
   samples.push(calculate(first+i));progress(i+1,shots);
 }
 const stats=Object.fromEntries(["born","peak_mA","read_mA","QD_fC","QS_fC","holes","work_fJ"]
   .map(key=>[key,moments(samples,key)]));
 const zeros=samples.filter(r=>!r.born).length;
 return {summary:{config:complement?P.physical(config):config,first,shots,continuous,stats,zeros,poissonZero:Math.exp(-opt.report.born*t.cycles),
   maxKcl_mA:Math.max(...samples.map(v=>v.kcl_mA)),maxPairError:Math.max(...samples.map(v=>v.deltaPairs))},samples};
}
module.exports={moments,ensemble};
