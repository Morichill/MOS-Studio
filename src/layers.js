"use strict";
// Partition the *generation*, not the wafer. The electric field, contacts
// and optical interference are those of the whole specimen for each solve.
const J=require("./junction.js"),D=require("./drift.js"),T=require("./transient.js");
const I=require("./illumination.js"),M=require("./mos2d.js"),P=require("./complementary.js");
const q=require("./physics.js").q*1e15;
function partition(raw={},progress=()=>{}){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid partition");
 const {axis="z",bins,...input}=raw;
 const parameters=M.settings(input),pChannel=parameters.device.channel==="p";
 const cfg=pChannel?M.settings(P.dual(input)):parameters;
 const {device:p,light:l,time:t,heat}=cfg;
 if(cfg.mode!=="pulse"||t.shotSeed)throw Error("Partition needs deterministic mode pulse");
 if(axis!=="z"&&axis!=="x")throw Error("Invalid partition axis");
 const g=J.makeGrid(p),x=axis==="x",faces=x?g.X:g.Z,count=faces.length-1;
 const size=bins??count;
 if(!Number.isInteger(size)||size<1||size>count)throw Error("Invalid partition bins");
 const opt=I.illuminate(p,g,l,!!heat?.fca),d=D.make(p,g),dc=d.dc(),sign=pChannel?-1:1;
 const trace={...t,detail:"trace"},rows=[];
 let kcl=0,gauss=0;
 function solve(source){
   const {report,rows}=T.trace(p,g,l,trace,source,d,dc,heat);
   const v=report.balance;
   kcl=Math.max(kcl,v.kcl_mA);gauss=Math.max(gauss,v.gauss_fC);
   const flags=M.diagnose(cfg,opt.report,report);
   if(flags.includes("CHECK_BALANCE")||flags.includes("CHECK_HEAT_BALANCE"))
     throw Error("Partition balance failed");
   return {report,rows,flags};
 }
 const all=solve(opt);
 const currents=all.rows.map(r=>({t_ps:r.t_ps,full_mA:sign*r.dID_mA,sum_mA:0,
   full_fC:sign*r.QD_fC,sum_fC:0}));
 for(let i=0;i<size;i++){
   const a=Math.floor(count*i/size),b=Math.floor(count*(i+1)/size);
   let born=0,moment=0;
   const density=opt.density.map(v=>v.map((d,k)=>{
     const j=x?Math.floor(k/g.nz):k%g.nz;
     if(j<a||j>=b)return 0;
     const n=d*g.area[k]*p.width_um*t.cycles;
     born+=n;moment+=n*(faces[j]+faces[j+1])*.5;
     return d;
   }));
   const fluence=opt.fluence?.map(v=>v.map((d,k)=>{
     const j=x?Math.floor(k/g.nz):k%g.nz;
     return j<a||j>=b?0:d;
   }));
   const part=size===1?all:solve({density,fluence,clock:opt.clock,report:{...opt.report,born:born/t.cycles}});
   const {ports}=part.report;
   for(const [j,r] of part.rows.entries()){
     const c=currents[j];
     if(c.t_ps!==r.t_ps)throw Error("Inconsistent sample times");
     c.sum_mA+=sign*r.dID_mA;c.sum_fC+=sign*r.QD_fC;
   }
   const Q=sign*ports.D.Q_fC;
   rows.push({bin:i,from_nm:faces[a],to_nm:faces[b],center_nm:born?moment/born:null,born,
     QD_fC:Q,per_um:1000*Q/(faces[b]-faces[a]),QS_fC:sign*ports.S.Q_fC,QG_fC:sign*ports.G.Q_fC,QB_fC:sign*ports.B.Q_fC,
     gain:born?Q/(born*q):null,peak_mA:sign*ports.D.peak_mA,peak_ps:ports.D.peak_ps,
     last_mA:sign*ports.D.last_mA,open:+part.flags.includes("TAIL_OPEN")});
   progress(i+1,size);
 }
 let maxDifference=0;
 for(const v of currents){
   v.error_mA=v.sum_mA-v.full_mA;v.error_fC=v.sum_fC-v.full_fC;
   maxDifference=Math.max(maxDifference,Math.abs(v.error_mA));
 }
 const end=currents.at(-1),pairs=rows.reduce((a,b)=>a+b.born,0);
 const expected=opt.report.born*t.cycles;
 if(Math.abs(pairs-expected)>1e-10*Math.max(1,pairs))throw Error("Partition generation error");
 const summary={parameters:{...parameters,time:trace,axis,bins:size},flags:all.flags,
   pairs,expected,full_fC:end.full_fC,sum_fC:end.sum_fC,difference_fC:end.error_fC,
   relative:end.full_fC?end.error_fC/end.full_fC:null,peak_mA:sign*all.report.ports.D.peak_mA,
   maxDifference_mA:maxDifference,kcl_mA:kcl,gauss_fC:gauss};
 return {summary,rows,currents};
}
module.exports={partition};
