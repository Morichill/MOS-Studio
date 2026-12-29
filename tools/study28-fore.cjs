"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser,C=globalThis.CausalPump,P=globalThis.Prefocus;
process.chdir(path.join(__dirname,".."));
const rows=[];
for(const span of [6,8,10,12]){
 const p={...L.preset("wangSurface"),pumpSpan:span};
 const b=L.beam(p),g=L.mesh(p,b),time=L.timeline(p,b),w=C.clock(p,b,g,time);
 const upstream=P.make(p,b,g);
 let start=0;
 for(const t of time.ts.slice(1)){
   const limit=Math.floor((t*1e-12-w.start)/w.dt+.5);
   if(limit<=start)continue;
   const batch=P.batch(w,start,limit);
   if(!batch)break;
   upstream.advance(...batch.averages,batch.count*w.dt);
   start=limit;
 }
 const s=upstream.stats;
 rows.push({span_um:span,peakDose_Jcm3:s.peakDose,doseZ_um:s.doseZ_um,
   onset_Jcm3:globalThis.SiFront.properties(p.T0).onset*1e-6,
   portA_nJ:s.port[0]*1e9,portB_nJ:s.port[1]*1e9});
}
fs.writeFileSync("data/surface-dose.csv",X.csv(rows)+"\r\n");
console.table(rows);
