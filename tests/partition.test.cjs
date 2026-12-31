"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const {partition}=require("../src/layers.js");
const M=require("../src/mos2d.js");
const device={nx:6,access:2,nz:6},time={growth:1.55,tail_ps:400,samples:3};
const light={energy_pJ:17,quadrature:4,delay_ps:-.2,second:{energy_pJ:8,fwhm_ps:.25}};
const near=(x,y,tol=1e-10)=>assert.ok(Math.abs(x-y)<tol,x+" vs "+y);
for(const [axis,channel] of [["x","n"],["z","p"]]){
 test("optical partition conserves the mixed term, charge and waveform for "+axis+" "+channel,()=>{
   const cfg={device:{...device,channel},light,time:{...time,cycles:2,period_ps:500,terminal:"S",
     resistance_ohm:50,capacitance_fF:120},heat:{mobilityExponent:1.2}};
   const original=M.simulate(cfg),ref=original.report.transient;
   const {summary,rows,currents}=partition({...cfg,axis,bins:3});
   near(summary.full_fC,ref.ports.D.Q_fC);
   near(summary.pairs,original.report.optics.born*2);
   assert.ok(original.report.optics.mixed>0);
   near(summary.sum_fC,rows.reduce((s,v)=>s+v.QD_fC,0));
   near(summary.difference_fC,summary.sum_fC-summary.full_fC);
   assert.equal(Math.sign(summary.full_fC),channel==="p"?-1:1);
   for(const [j,z] of rows.entries()){
     if(j)near(z.from_nm,rows[j-1].to_nm);
     assert.ok(z.center_nm>=z.from_nm&&z.center_nm<=z.to_nm);
     near(z.QS_fC+z.QD_fC+z.QG_fC+z.QB_fC,0,1e-8);
   }
   for(const [j,v] of currents.entries()){
     near(v.full_mA,original.trace[j].dID_mA);near(v.t_ps,original.trace[j].t_ps);
   }
 });
}
test("a single generation region exactly recovers the full calculation",()=>{
 const r=partition({device,light,time,bins:1});
 assert.equal(r.summary.relative,0);
 assert.equal(r.summary.maxDifference_mA,0);
});
test("dark case does not invent a gain and invalid partitions fail",()=>{
 const r=partition({device,light:{energy_pJ:0},time,bins:2});
 assert.ok(r.rows.every(z=>z.center_nm===null&&z.gain===null));
 for(const bad of [{axis:"y"},{bins:0},{bins:1.1},{axis:"z",bins:7},{time:{shotSeed:1}},{aging:{}}])
   assert.throws(()=>partition({device,...bad}));
});
