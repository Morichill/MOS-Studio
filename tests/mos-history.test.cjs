"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const M=require("../src/mos2d.js");
const device={nx:8,access:2,nz:6},light={quadrature:4},time={samples:4,growth:1.35,tail_ps:500};
const aging={testPulse:true,points:7,outputPoints:4};
function near(a,b,t=1e-10){A.ok(Math.abs(a-b)<t,a+" vs "+b)}
test("charge conjugation preserves the full contact/thermal solution, including an RC load",()=>{
 const config={light,time:{...time,terminal:"S",resistance_ohm:50,capacitance_fF:200},heat:{},aging};
 const n=M.simulate({...config,device});
 const p=M.simulate({...config,device:{...device,channel:"p",mobility_n:130,mobility_p:340,speed_n:8e6,speed_p:1e7,fixed_cm2:-1e10}});
 A.deepEqual(M.settings(p.config),p.config);
 for(const [j,row] of p.trace.entries()){
   const ref=n.trace[j];
   near(row.dID_mA,-ref.dID_mA);
   near(row.excess_h,ref.excess_e);near(row.excess_e,ref.excess_h);
   near(row.work_fJ,ref.work_fJ);near(row.dT_K,ref.dT_K);
   near(row.load_mV,-ref.load_mV);
 }
 for(const [j,row] of p.fields.entries()){
   const ref=n.fields[j];near(row.n_cm3,ref.p_cm3);near(row.doping_cm3,-ref.doping_cm3);
   near(row.peakPhi_mV,-ref.peakPhi_mV);
 }
 near(p.report.aging.before.threshold_V,-n.report.aging.before.threshold_V);
 near(p.report.aging.before.maxGm_mS,n.report.aging.before.maxGm_mS);
 A.ok(p.report.dc.current_mA[1]<0&&p.report.transient.ports.D.Q_fC<0);
});
test("p-channel input uses physical contacts and doping, with no silent sign fixes",()=>{
 const cfg=M.settings({device:{channel:"p",stack:"bulk"},aging:{}});
 A.ok(cfg.device.acceptors_cm3>cfg.device.donors_cm3);
 A.ok(cfg.device.drain_V<0&&cfg.aging.vg1_V<0);
 A.throws(()=>M.settings({device:{channel:"p",drain_V:.5}}));
 A.throws(()=>M.settings({device:{channel:"p",gate_V:"-1"}}));
 A.throws(()=>M.settings({device:{channel:"p"},aging:{vg1_V:1}}));
});
test("repeat after ageing is an independent DC preparation and pristine control",()=>{
 const a=M.simulate({device,light,time,aging});
 A.deepEqual(a.trace,a.post);
 const b=M.simulate({device,light,time,aging:{...aging,pulses:1e6,interfaceFraction:.001}});
 A.ok(b.report.aging.after_mA<b.report.aging.before_mA);
 near(b.post[0].dID_mA,0);near(b.post[0].excess_h,0);
 A.ok(Math.abs(b.report.transient.ports.D.Q_fC-b.report.post.ports.D.Q_fC)>1e-5);
 A.ok(!b.report.postFlags.includes("CHECK_BALANCE"));
});
test("pulse train preserves phase, carrier memory, heat and total charge between cycles",()=>{
 const single=M.simulate({device,light,time,heat:{}}),period_ps=time.tail_ps+6*.43;
 const seq=M.simulate({device,light,time:{...time,period_ps,cycles:3},heat:{}});
 const t=seq.report.transient,c=t.cycles;
 near(t.balance.generated,3*single.report.optics.born,1e-8);
 near(t.thermal.injected_fJ,3*single.report.transient.thermal.injected_fJ);
 near(c[0].QD_fC,single.report.transient.ports.D.Q_fC);
 near(c[1].beforeH,c[0].afterH);A.ok(c[2].afterH>2*c[0].afterH);
 near(c[2].end_ps-c[0].end_ps,2*period_ps);
 near(c.reduce((a,b)=>a+b.QD_fC,0),t.ports.D.Q_fC);
});
test("train rejects overlapping blocks and conserves both pulses for negative delay",()=>{
 const l={...light,delay_ps:-20,second:{fwhm_ps:.2}};
 A.throws(()=>M.simulate({device,light:l,time:{...time,cycles:2,period_ps:20}}),/Period/);
 const r=M.simulate({device,light:l,time:{...time,cycles:2,period_ps:100}});
 for(const item of r.report.transient.cycles)near(item.born,r.report.optics.born,1e-9);
 A.ok(r.trace.every((v,i)=>!i||v.t_ps>r.trace[i-1].t_ps));
});
