"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {sets,cases}=require("../tools/cases38.cjs");

const close=(a,b,tol=1e-9)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&
  Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),a+" vs "+b);
const sum=(list,key)=>list.reduce((v,r)=>v+r[key],0);
const match=(a,b)=>a.gate_V===b.gate_V&&a.drain_V===b.drain_V;
const mape=(rows,key)=>100*rows.reduce((s,r)=>s+Math.abs(r[key]/r.observed_mA-1),0)/rows.length;

test("The release contains each planned realization once, including diagnostics",()=>{
 const archive=read("cases38",532);
 assert.deepEqual(archive.map(r=>r.name).sort(),[...sets.release].sort());
 assert.equal(new Set(archive.map(r=>r.name)).size,532);
 for(const r of archive){
   const c=cases[r.name];
   assert.equal(r.seed,c.emc.seed);
   assert.equal(r.weight,c.emc.weight);
   assert.equal(r.dt_fs,c.emc.dt_fs);
   assert.ok(r.flights>0&&r.pairs>0&&r.max_eV>0);
   assert.equal(r.upper,0);
   assert.ok(r.kcl_mA<1e-6&&r.load_mA<1e-7&&r.errorParticles<1e-3&&r.errorKinetic_eV<1e-3);
 }
});
test("Teng controls keep measured amplitudes, two anchors and all three score definitions",()=>{
 const tg=read("teng38",24),ref=read("teng-bias37",24),scores=read("scores38");
 for(const r of ref){
   const points=tg.filter(q=>match(q,r));
   assert.equal(points.length,1);
   const item=points[0];
   assert.equal(item.observed_mA,r.peak_mA);
   assert.equal(item.selected,+([0,1].includes(r.gate_V)&&r.drain_V===.6));
 }
 const checks=tg.filter(r=>!r.selected);
 assert.equal(checks.length,22);
 for(const key of ["raw_mA","fit_mA","dd_mA"])
   close(mape(checks,key),scores.find(r=>r.key===key&&r.subset==="gateall").mape);
 close(mape(checks,"raw_mA"),40.78864352,1e-8);
});
test("Independent means of all 17472 readings reconstruct source currents and integrated charges",()=>{
 const seeds=read("seeds38",17472),traces=read("transients38",4368);
 for(const row of read("teng38",24)){
   const repeats=seeds.filter(r=>match(row,r)),mean=traces.filter(r=>match(row,r));
   assert.equal(mean.length,182);
   for(const p of mean){
     const slice=repeats.filter(r=>r.time_ps===p.time_ps);
     assert.equal(new Set(slice.map(r=>r.seed)).size,4);
     for(const key of ["read_mA","read_fC"])close(sum(slice,key)/4,p[key]);
     close(p.deltaS_mA+p.deltaD_mA+p.deltaG_mA+p.deltaB_mA,0,1e-7);
   }
   close(Math.max(...mean.map(r=>r.read_mA)),row.raw_mA);
   close(mean.at(-1).read_fC,row.read_fC);
 }
});
test("The 30 ps integral bound survives translating the window and stressing the input",()=>{
 const rows=read("bounds38",72).filter(r=>r.window_ps===30&&!r.selected);
 assert.equal(rows.length,22);
 assert.equal(rows.filter(r=>r.max_fC<r.lower_fC).length,17);
 assert.equal(rows.filter(r=>r.relax10<100).length,15);
 for(const r of rows){
   assert.ok(r.max_fC>=r.mc_fC-1e-8);
   close(r.maxPercent,100*r.max_fC/r.lower_fC);
 }
});
test("The time and spatial studies retain failed equivalence checks",()=>{
 for(const r of [...read("steps38",16).filter(r=>r.previous_fs),...read("convergence38",30)]){
   const b=Math.max(Math.abs(r.peakDelta)+r.peakHalfDelta,Math.abs(r.chargeDelta)+r.chargeHalfDelta);
   if(r.previous_fs)close(r.maxPct,b);
   assert.equal(r.equivalent5,+(b<5));
   if(r.dt_fs===.5)assert.equal(r.equivalent5,0);
 }
 assert.equal(read("free38",90).filter(r=>!r.valid).length,12);
 read("inventory38",180);
 read("partial38",24);
 read("geometry38",4);
});
test("Handoffs preserve particle and terminal balances for every transfer time",()=>{
 const rows=read("handoff38",16);
 for(const geom of ["base","pd"])for(const gate of [0,1]){
   const cuts=rows.filter(r=>r.geom===geom&&r.gate_V===gate);
   assert.deepEqual(cuts.map(r=>r.cut_ps),[12,25,45,90]);
   for(const r of cuts){
     assert.ok(r.kcl_mA<1e-6&&r.maxError<1e-3&&r.gauss_fC<1e-5);
     close(r.difference,100*(r.read_pC/r.observed_pC-1));
   }
 }
});
test("Band-resolved spectra integrate to the two spatial particle and kinetic energy maps",()=>{
 const field=read("map38",3696),spectrum=read("spectrum38",1944);
 for(const gate of [0,1])for(const time of [0,.1,.5,2,7,20]){
   const choose=r=>r.gate_V===gate&&r.time_ps===time&&r.group===0;
   const pixels=field.filter(choose),bands=spectrum.filter(choose);
   assert.equal(pixels.length,22*14);
   assert.equal(bands.length,81);
   for(const [a,b] of [["electrons","N"],["holes","H"],["energyN_eV","energyN_eV"],["energyH_eV","energyH_eV"]])
     close(sum(pixels,a),sum(bands,b));
 }
});
test("All components of the filtered current close at the same endpoint",()=>{
 const rows=read("mechanisms38",48),trace=read("partition38");
 for(const r of [...rows,...trace])
   close(r.electron_mA+r.hole_mA+r.displacement_mA+r.external_mA,r.endRead_mA);
 for(const row of rows){
   const data=trace.filter(r=>match(row,r)&&r.kind===row.kind);
   close(Math.max(...data.map(r=>r.endRead_mA)),row.endRead_mA);
   close(data.find(r=>r.end_ps===row.at_ps).endRead_mA,row.endRead_mA);
 }
});
test("Binary scattering has species-specific controls and preserves the 22-point split",()=>{
 const rows=read("binary38",36),mobile=rows.filter(r=>r.mode==="mobile"&&!r.selected);
 assert.equal(mobile.length,22);
 for(const r of rows){
   assert.ok(r.pairError<1e-7);
   if(r.mode==="packets")assert.equal(r.ee+r.eh+r.hh,0);
   else assert.ok(r.ee>0);
   if(r.mode==="electrons")assert.equal(r.eh+r.hh,0);
   if(r.mode==="mobile")assert.ok(r.eh>0&&r.hh>0);
 }
 for(const score of read("binary-score38",2))close(mape(mobile,score.key),score.mape);
});
test("Both ICMNE series use a common window and a fixed time, independent of noisy maxima",()=>{
 const targets=read("icmne37",6);
 for(const [name,trace,n,weight] of [["borzdov38","gate38",4,3],["weak38","weak-trace38",6,1]]){
   const data=read(trace);
   for(const r of read(name,6)){
     const same=t=>t.lambda_nm===r.lambda_nm&&t.drain_V===r.drain_V;
     const window=data.filter(t=>same(t)&&t.time_ps>=1&&t.time_ps<=3);
     assert.equal(r.n,n);
     assert.equal(r.weight,weight);
     assert.equal(r.observed,targets.find(same).fractional);
     close(r.emc,Math.max(...window.map(t=>t.fractional)));
     close(r.fixed,window.find(t=>Math.abs(t.time_ps-2)<1e-8).fractional);
   }
 }
});
