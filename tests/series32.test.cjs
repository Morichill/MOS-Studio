"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
const read=require("../tools/study-table.cjs");
const X=require("../src/experiment.js"),L=globalThis.Laser;
const R=require("../src/radiation.js");
const C=require("../tools/convergence32.cjs");
test("Precomputed comparison comes from matching experiments on both faces",()=>{
 const a=read("radiation32",22);
 for(const side of ["front","rear"]){
   const b=a.filter(v=>v.configuration===side);
   assert.equal(b.length,11);
   assert.ok(b.every(v=>v.energyError<1e-10&&v.laserFeed_fC===b[0].laserFeed_fC));
   const alpha=b.find(v=>v.species==="alpha"&&v.energy_MeV===5);
   if(side==="rear"){
     assert.equal(alpha.feed_fC,0);assert.equal(alpha.byFeed,null);
   }else assert.ok(alpha.feed_fC>.2);
 }
 const refs=read("linear32",28);
 assert.ok(refs.every(v=>v.overlap<=1+1e-10&&v.overlap>=0));
 assert.ok(refs.find(v=>v.caseName==="2-4-pade-2").overlap>.997);
});
test("Archived strong-field results preserve solver settings and quality gates",()=>{
 const {planned,completed,pending}=require("../data/strong32-status.json");
 const rows=read("strong32",completed.length);
 assert.deepEqual(planned,Object.keys(require("../tools/study32.cjs").cases));
 assert.deepEqual(rows.map(v=>v.name),completed);
 assert.deepEqual(pending,planned.filter(name=>!completed.includes(name)));
 assert.equal(new Set(completed).size,completed.length);
 assert.equal(completed.length+pending.length,16);
 for(const name of ["reference","radial","material2","material4","optical2"])assert.ok(completed.includes(name));
 for(const row of rows){
   const p={...L.preset("wangPupil"),gridZ:row.gridZ,gridR:row.gridR,gridT:row.gridT,
     pumpRadial4:true,pumpPade:Boolean(row.pade),pumpDiffraction:row.substeps,
     delayB:row.delay_ps,energyB:row.B_nJ,opticalTicks:row.opticalTicks,pumpSpan:row.name==="window"?19.2:9.6};
   L.validate(p);
   const g=L.mesh(p,L.beam(p));
   assert.equal(row.nr,g.nr);assert.equal(row.nz,g.pump.sizes.length);
   assert.ok(Math.abs(g.pump.right*1e6-row.right_um)<1e-8);
   assert.ok(Math.abs(row.step_fs-g.pump.tick*1e15)<1e-10);
   assert.ok(row.balance<C.limits.balance);
   assert.ok(row.heatQ10_um<=row.heatQ50_um&&row.heatQ50_um<=row.heatQ90_um);
   if(row.status===3)assert.equal(row.Vvalid_um3,null);
   if(row.Hratio<1)assert.equal(row.Vformal_um3,0);
 }
 assert.equal(C.differences(rows).length,pending.length?4+Number(completed.includes("pade"))+Number(completed.includes("window"))+
   Number(completed.includes("axial"))+Number(completed.includes("joint"))+Number(completed.includes("axial")&&completed.includes("joint")):9);
 assert.deepEqual(rows.filter(v=>v.B_nJ===700).map(v=>v.delay_ps),[-10,-4,-2,0,2,4,10]);
});
test("Packaged radiation examples reconstruct oxide and photon calculations",()=>{
 for(const example of ["oxide-1kGy","photon-5900eV"]){
   const {params,radiation}=JSON.parse(fs.readFileSync(path.join(__dirname,"../examples",example+".json"),"utf8"));
   const result=X.run(L.validate(params));
   const s=R.compare(result,radiation).summary;
   if(example==="oxide-1kGy"){
     assert.equal(s.trapped_cm2,params.deltaOx);
     assert.ok(Math.abs(s.oxideShift_mV-X.summary(result).dVT_mV)<1e-6);
   }else assert.ok(Math.abs(s.FWHM_eV-120.86168)<1e-4);
 }
});
