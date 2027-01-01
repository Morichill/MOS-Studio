"use strict";
// Stress test for additional residual singly charged donors. Keep n,p and
// the chemical populations fixed. This is a threshold in the screened Born
// model, not an activation model or a self-consistent IGBT with donors.
const read=require("./study-table.cjs"),{write}=require("./study41.cjs");
const X=require("../src/compare.js"),transport=require("../src/transport41.js").create();
function run(){
 const ref=read("compare42-metrics")[0],{c}=X.setup({}),at=X.microscopic(c,ref),rows=[];
 const selection=read("selection42"),implant=read("implant42");
 const base=at({vo:ref.Nt_cm3}),dry=selection.find(r=>r.name==="noH");
 const micro=r=>at({vo:r.vo,voh:r.voh,vo2:r.vo2,voh2:r.voh2});
 function probe(name,r,b,density){
   const a=micro(r),limit=b.charged_cm3-a.charged_cm3;
   const args=[ref.electrons_cm3,ref.holes_cm3,1.2e13];
   const threshold=Math.max(0,limit)/density;
   for(const fraction of new Set([0,1e-7,1e-6,threshold,1e-5,1e-4,1e-3])){
     const eta=transport.excessInverse(...args,a.charged_cm3+density*fraction);
     const muN=1200/(1+1200*eta.invN),muP=420/(1+420*eta.invP);
     rows.push({name,reference_cm3:b.charged_cm3,residual_cm3:a.charged_cm3,reservoir_cm3:density,
       margin_cm3:limit,threshold,fraction,extra_cm3:density*fraction,
       ppmN:1e6*(muN-b.muN)/b.muN,ppmP:1e6*(muP-b.muP)/b.muP});
   }
 }
 const main=selection.find(r=>r.name==="ref");
 probe("bulk",main,base,main.H);
 for(const a of implant.filter(t=>t.vsLaser>0))probe(a.name,a,micro(dry),a.H);
 write("donors42",rows);return rows;
}
if(require.main===module)run();
module.exports={run};
