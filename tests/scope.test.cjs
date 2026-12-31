"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const M=require("../src/scope.js"),H=require("../src/relax.js"),E=require("../src/emc.js");
const near=(x,y,tol=1e-8)=>A.ok(Number.isFinite(x)&&Math.abs(x-y)<=tol,x+" vs "+y);
function shape(center,rise,fall,fast,slow){
 return Array.from({length:501},(_,i)=>{
   const t=i*.25-60,dt=t-center,x=M.basis(dt,rise,fall);
   return {time_ps:t,read_mA:x*fast+slow*(dt<0?x:1)};
 });
}
test("Reduced Teng functional recovers known nonnegative coefficients",()=>{
 const points=shape(8,2,15,2,.75);
 const fixed=M.project(points,8,2,15);
 near(fixed.peak_mA,2.75);near(fixed.slow_mA,.75);
 const fit=M.fit(points,{after_ps:60,leading_ps:50,spacing_ps:.5});
 near(fit.peak_mA,2.75,.02);near(fit.fall_ps,15,.5);
 A.ok(fit.rms_mA<.015);
 const boundary=M.project(shape(3,1,25,2,-1),3,1,25);
 near(boundary.slow_mA,0);A.ok(boundary.fast_mA<2);
});
test("Oscilloscope phase does not increase a piecewise linear peak",()=>{
 const points=shape(4,1,17,3,.1);
 const r=M.observation(points);
 A.ok(r.sampleMean_mA<r.raw_mA);A.ok(r.sampleMax_mA<=r.raw_mA);
 A.equal(M.acquisition(points).length,32);
 near(M.sample(points,-61),0);A.equal(M.sample(points,68),null);
 A.throws(()=>M.acquisition(points,0));
 A.throws(()=>M.fit([{time_ps:1,read_mA:0},{time_ps:1,read_mA:0}]));
 A.equal(M.fit(shape(1,1,5,0,0)).status,"NO_POSITIVE_PULSE");
 A.equal(M.fit(shape(44,1,10,1,1)).status,"SHORT_WINDOW");
});
const small={device:{...require("../examples/smoke38.json").device,nx:6,nz:6,access:3},
   light:{fwhm_ps:.12,energy_pJ:16},emc:{relax_ps:.1,end_ps:1,weight:14,dt_fs:2,seed:42}};
test("Ensemble to drift-diffusion handoff conserves N, P, potential and accumulated charge",()=>{
 const r=H.run({...small,continuation:{end_ps:2}});
 const c=r.continuation.summary;
 near(c.transferN,r.summary.deltaN);near(c.transferH,r.summary.deltaH);
 near(c.initialSource_fC,r.summary.source_fC);near(c.end_ps,2);
 A.ok(c.errorParticles<1e-5&&c.kcl_mA<1e-7&&c.gauss_fC<1e-6);
 A.throws(()=>H.run({...small,emc:{...small.emc,resistance_ohm:5}}));
 A.throws(()=>H.branches(small,[.5,.5]));
 A.throws(()=>H.branches(small,[.501]));
 A.throws(()=>H.branches(small,[.1]));
 A.throws(()=>H.branches(small,[1.1]));
});
test("Branching does not disturb an ongoing stochastic realization",()=>{
 const r=H.branches(small,[.5,1],{end_ps:2});
 const expected=E.simulate(small);
 A.deepEqual(expected.trace,r.trace);
 A.deepEqual(expected.summary,r.summary);
 A.deepEqual(r.branches.map(b=>b.summary.handoff_ps),[.5,1]);
 const off=H.run({...small,light:{...small.light,energy_pJ:0},continuation:{end_ps:2}});
 near(off.continuation.summary.finalRead_fC,0,1e-12);
});
