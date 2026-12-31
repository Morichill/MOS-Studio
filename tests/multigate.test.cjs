"use strict";
const {test}=require("node:test");
const A=require("node:assert/strict");
const N=require("../src/multigate.js"),M=require("../src/mos2d.js");
const device={nx:6,access:2,nz:6};
const light={energy_pJ:35,quadrature:4,offset_um:.15};
const time={samples:4,growth:1.55,tail_ps:400,resistance_ohm:50,capacitance_fF:300};
const near=(x,y,tol=1e-10)=>A.ok(Math.abs(x-y)<tol,x+" vs "+y);
for(const [channel,terminal] of [["n","S"],["p","D"]]){
 test("one finger reduces to the individual "+channel+"MOS with the same "+terminal+" circuit",()=>{
   const cfg={device:{...device,channel},light,time:{...time,terminal}};
   const ref=M.simulate(cfg).report.transient,result=N.simulate(cfg);
   near(result.summary.device_fC,ref.ports[terminal].Q_fC);
   near(result.summary.supply_fC,ref.circuit.supply_fC);
   near(result.summary.peakNode_mV,ref.circuit.peak_mV);
   A.ok(result.summary.nodeError_mA<1e-10);
 });
}
test("two mirrored fingers share the same voltage and obey the exact scaled-load limit",()=>{
 const beam={...light,offset_um:0,second:{energy_pJ:29,fwhm_ps:.6},delay_ps:1};
 const config={device,light:beam,time:{...time,terminal:"S"}};
 const r=N.simulate({...config,fingers:2,pitch_um:1});
 const ref=M.simulate({...config,light:{...beam,offset_um:.5,second:{...beam.second,offset_um:.5}},
   time:{...config.time,resistance_ohm:100,capacitance_fF:150}});
 A.equal(r.summary.blocks,1);near(r.summary.pairs,2*ref.report.optics.born);
 near(r.summary.device_fC,2*ref.report.transient.ports.S.Q_fC);
 for(const [i,t] of r.rows.entries()){
   near(t.node_mV,ref.trace[i].load_mV);
   near(t.supply_mA,2*ref.trace[i].supply_mA);
   near(t.node_mV+time.resistance_ohm*t.supply_mA,0,1e-8);
   near(t.supply_fC-t.device_fC,time.capacitance_fF*.001*t.node_mV);
 }
});
test("unequal channels with a stiff voltage source reproduce the sum of separate waveforms",()=>{
 const drive={...time,resistance_ohm:0,capacitance_fF:0};
 const r=N.simulate({device,light,time:drive,fingers:3,pitch_um:1});
 A.equal(r.summary.blocks,3);
 const expected=[-1.15,.15,.85].map(offset_um=>
   M.simulate({device,light:{...light,offset_um},time:drive}).report.transient.ports.D.Q_fC);
 for(const [i,d] of r.details.entries())near(d.Q_fC,expected[i]);
 near(r.summary.device_fC,expected.reduce((a,b)=>a+b,0));
 near(r.summary.peakNode_mV,0);
});
test("different illumination on a single shared node conserves terminal and branch charges",()=>{
 const r=N.simulate({device,light,time,fingers:4});
 A.equal(r.summary.blocks,4);A.ok(r.summary.peakNode_mV!==0);
 near(r.details.reduce((s,v)=>s+v.Q_fC,0),r.summary.device_fC);
 near(r.summary.generated,r.summary.pairs);
 A.ok(r.summary.nodeError_mA<1e-9);
 A.ok(r.summary.kcl_mA<1e-9&&!r.summary.flags.includes("CHECK_BALANCE"));
});
test("invalid array geometries and unsupported modes are rejected",()=>{
 for(const bad of [{fingers:1.1},{pitch_um:.001},{reverse:1},{device:null},{time:{shotSeed:7}},
    {mode:"sweep"},{heat:{}}])A.throws(()=>N.simulate(bad));
});
