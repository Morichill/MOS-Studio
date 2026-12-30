"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const I=require("../src/incubation.js");
const S=require("../src/nanoseed.js");
const C=require("../tools/collect34.cjs");
const M=require("../src/march.js");
function near(a,b,t=5e-12){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),a+" vs "+b);
}
test("Critical densities and silicon atom count have distinct normalizations",()=>{
 near(I.atoms,4.994e22,5e-5);near(I.nHigh/I.atoms,.36);
 near(S.free,4.6404e20,1e-5);near(S.zero,1.07054e21,1e-5);
 assert.ok(S.free<S.zero&&S.zero<I.nLow&&I.nLow<I.nHigh);
 near(I.hM,2980.78417,1e-8);near(I.hL,7144.07879,1e-8);
});
test("The passive branch rejects negative, nonfinite and unidentifiable inputs",()=>{
 for(const bad of [{pulses:0},{pulses:3.1},{eta:.011},{Hz:0},{Hz:10001},{threshold_cm3:0},
  {barrier_eV:Infinity},{cost_eV:0},{grain_nm:null},{retention:-1},{volume_nm3:-1},{doWrite:1}]){
   assert.throws(()=>I.settings(bad));
 }
 assert.throws(()=>I.train(-1,1,1));assert.throws(()=>I.point(-1,I.defaults));
 assert.throws(()=>I.exponent(1,-1,.1));
});
test("Exact recurrence agrees with direct iteration including the first pulse and complete anneal",()=>{
 for(const g of [0,1e-13,1e-4,.03,.7])for(const loss of [0,1e-6,.2,9,500]){
   let x=0;
   for(let j=1;j<=123;j++){
     x*=Math.exp(-loss);x+=(1-x)*(-Math.expm1(-g));near(x,I.train(g,loss,j));
   }
   near(I.train(g,loss,1),-Math.expm1(-g));
 }
 near(I.train(1e-14,0,1e6),-Math.expm1(-1e-8),1e-20);
 near(I.train(2,1,0),0);
});
test("Repeated exposures cannot store more than the assigned energy or create more than one centre per site",()=>{
 for(const eta of [0,1e-8,.0001,.01])for(const pulses of [1,100,1e6])for(const dose of [0,1e-4,500,7000]){
   const p=I.point(dose,I.settings({eta,pulses}));
   assert.ok(p.stored_J_cm3<=dose*eta*pulses*(1+1e-12));
   assert.ok(p.point_cm3>=0&&p.point_cm3<=I.atoms&&p.beforeNext_cm3<=p.point_cm3);
 }
 assert.ok(I.residualHeat(300,1000)<.001);near(I.residualHeat(300,4000)/I.residualHeat(300,1000),8);
});
test("Instability is cell-local and additive in time, not the integral of a wandering maximum",()=>{
 const low=I.nLow*1e6,tracker=I.tracker();
 const step={heat:[0,0],absorbed:[1e11,1e11],volume:[1e-18,2e-18],dt:.01e-12,time:.01};
 tracker.observe({...step,n:[low,low]});assert.equal(tracker.result().growth,0);
 tracker.observe({...step,n:[low*2,0]});tracker.observe({...step,n:[0,low*2]});
 const r=tracker.result();near(r.growth,I.omega*step.dt);
 near(r.maximum,1-Math.exp(-r.growth));near(r.volume_um3,3*r.maximum);
 tracker.observe({...step,n:[0,0],heat:[1400,0]});
 assert.equal(tracker.result().excludedCells,1);near(tracker.result().volume_um3,2*r.maximum);
 const capped=I.tracker({retention:.5});
 capped.observe({...step,n:[low*3,0],absorbed:[1,0]});
 near(capped.result().volume_um3,.5*(1-I.defaults.eta)/(I.atoms*1e6*I.eV*.1),1e-16);
});
test("A fixed subcritical plasma cannot give a positive nonthermal response even over long exposure",()=>{
 const p=I.settings(),a=I.envelope([{nPeak_cm3:I.nLow*.99,dt_ps:1e4,Hmax_J_cm3:0}],p);
 near(a.growthBound,0);near(a.timeAbove_ps,0);near(a.hotLoss,I.memoryLoss(300,.001,.9));
 const z=I.fluctuation(1e20,I.nLow,1000);
 near(z.mean,100);assert.equal(z.need,2600);assert.ok(z.log10< -2000);
 assert.equal(I.fluctuation(0,I.nLow,1000).log10,null);
});
test("Quasistatic sphere has the dilute Drude limit and the analytic heat kernel",()=>{
 near(S.drude(0).enhancement,1);near(S.drude(0).work_cm,0);
 near(S.drude(1e12).work_cm/S.drude(1e12).alpha_cm,1,1e-8);
 near(S.ball(1),.4275932955291202,2e-7);
 near(S.ball(.01),7.522076445e-7,1e-14);
 near(S.kernel(1,1e5,.01),-Math.expm1(-2));
 for(const t of [.1,.5,1,10,20]){
   const a=S.kernel(t,30,0),b=S.kernel(t,30,.01);
   assert.ok(a>=b&&b>0&&a<1);
   near(S.kernel(t,30,.01,.5,96),S.kernel(t,30,.01,.5,192),.001);
 }
});
test("Constant sphere drive integrates fluence exactly without using a missing-mark label",()=>{
 const a=[{time_ps:0,values:[1e20]},{time_ps:40,values:[1e20]}];
 const b=[{time_ps:20,dt_ps:20,values:[.3]},{time_ps:40,dt_ps:20,values:[.5]}];
 const v=S.probe(a,b,[10],20);
 near(v.local,S.drude(1e20).work_cm*.5);
 assert.ok(v.local>v.stationary&&v.stationary>v.mobile);
 near(S.probe(a,b,[10],-10,{frozen:[1e20]}).local,.1*S.drude(1e20).work_cm);
 assert.throws(()=>S.probe(a,b,[10],0,{radius:-1}));
 assert.throws(()=>S.probe(a,[b[0],{...b[1],values:[0]}],[10],0));
});
test("Observer and integrated fluence do not change iteration, time ordering or balances",()=>{
 const settings={A:0,B:1,ps:10,end:310,delay:20,nt:6,tail:0,dr:.4,dz:2,
   outer:85,vector:false,bidirectional:true,selfConsistent:true};
 const base=M.solve(settings),live=I.tracker();
 live.trackFluence=true;
 const study=M.solve(settings,null,live);
 assert.deepEqual(study,base);assert.equal(live.result().growth,0);
 assert.ok(live.integrated.some(x=>x>0)&&live.integrated.every(x=>x>=0&&Number.isFinite(x)));
});
test("Observation scale fitted through the origin is independent of units",()=>{
 const f=C.fit([1,2,3],[2,4,6]);near(f.factor,.5);near(f.rmse,0);near(f.r2,1);
});
