"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,P=globalThis.PulsePair;
const p=(opts={})=>({...L.preset("mosPair"),quality:1,tail:250,...opts});
function close(a,b,tol=1e-8){
 assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol*Math.max(Math.abs(a),Math.abs(b),1e-26),a+" ≠ "+b);
}
test("Each time envelope integrates to its own energy, including reversed order and dissimilar widths",()=>{
 for(const [width,widthB,delayB] of [[.19,1e4,-100000],[.2,.2,0],[1e4,.19,1e5],[2,1,-1]]){
   const a=p({width,widthB,delayB}),b=L.beam(a),t=L.timeline(a,b);
   const area=f=>f.reduce((s,v,i)=>!i?s:s+v*(t.ts[i]-t.ts[i-1])*1e-3,0);
   close(area(t.A),a.energy);close(area(t.B),a.energyB);
   assert.ok(t.ts.includes(0)&&t.ts.includes(delayB));close(b.energy*1e9,a.energy+a.energyB);
   close(P.at(a,.5*width).a,.5*b.pair.A.peak);
   close(P.at(a,delayB+.5*widthB).b,.5*b.pair.B.peak);
 }
});
test("Quadratic dark decay and exact constant source update",()=>{
 const n=3e24,g=1.7e-15,dt=20e-12;
 close(P.decay(n,0,dt,g),n/1.102);
 close(P.decay(n,1e23,dt,0),n+1e23);
 close(P.decay(n,g*n*n*dt,dt,g),n);
 close(P.decay(P.decay(n,0,dt,g),0,dt,g),P.decay(n,0,2*dt,g));
});
test("Drude correction starts at zero and attenuates a pre-ionized medium",()=>{
 const a=p(),f=P.drude(a,L.beam(a));
 close(f(0).index,0);close(f(0).alpha,0);assert.ok(f(1e25).index<0&&f(1e25).alpha>0);
 close(f(1e20).alpha*2,f(2e20).alpha,1e-5);
});
test("Two unequal annular grids conserve separate energies, dose and carrier totals",()=>{
 const r=X.run(p({waistB:1.04,delayB:-3,ionShare:.25}));
 const a=r.pair;
 for(const v of Object.values(r.check))assert.ok(v<1e-7,String(v));
 assert.ok(a.impactPairs>0&&a.crossTPA>0);
 close(a.A.absorbed+a.B.absorbed,r.absorbed);
 close(L.sumVolume(r.g,a.energyB)*1e6,a.B.absorbed);
 close(L.sumVolume(r.g,a.fromA)*1e6,a.writeOnSeed);
 close(r.generated,a.impactPairs+(r.one+.5*r.two)/r.b.photon);
 for(const t of r.signal)close(t.pairsA+t.pairsB,t.Ntotal);
 for(let i=0;i<r.g.k;i++)close(a.energyA[i]+a.energyB[i],r.field.absorbed[i]);
});
test("Simultaneous identical envelopes give N ∝ (EA+EB)^2 in the weak limit",()=>{
 const a=p({energy:.0004,energyB:.0004,width:.43,widthB:.43,delayB:0,focusB:17.2,pairLaw:"abc",fca:0,propagation:"rays"});
 const x=L.simulate(a),half=L.simulate({...a,energyB:0});
 close(x.generated,4*half.generated,.001);
 close(x.pair.crossTPA,.5*x.two);
 close(x.pair.B.absorbed,x.pair.A.absorbed);
 assert.equal(half.pair.B.absorbed,0);assert.equal(half.pair.zB,null);
 close(x.generated,L.simulate({...a,pulse:"gauss",energy:.0008}).generated,.008);
});
test("Dark arms and transparent sample leave the pre-pulse nMOS unchanged",()=>{
 for(const settings of [{energy:0,energyB:0},{beta:0,alpha:0,parasitic:0}]){
   const r=X.run(p({...settings,propagation:"rays"}));
   assert.equal(r.generated,0);assert.equal(r.peaks.Nt.z,null);
   assert.equal(r.mos.pre.Vt,r.mos.post.Vt);close(r.electrical.before,r.electrical.after);
   assert.ok(r.signal.every(t=>Number.isFinite(t.power)));
 }
});
test("A and B exchange with a change of time origin preserves the solution",()=>{
 const v=p({delayB:20,waistB:.5,delay:0,propagation:"rays"});
 const x=L.simulate(v),y=L.simulate({...v,delayB:-20,delay:-20,energy:v.energyB,energyB:v.energy,
  width:v.widthB,widthB:v.width,focus:v.focusB,focusB:v.focus,waist:v.waistB,waistB:v.waist});
 close(x.generated,y.generated,1e-6);close(x.pair.A.absorbed,y.pair.B.absorbed,1e-6);
 close(x.pair.writeOnSeed,y.pair.seedOnWrite,1e-6);
 close(x.peaks.Nt.z,y.peaks.Nt.z,1e-6);
});
test("FCA history is directional; independent foci change defect peak and electrical response",()=>{
 const a=p({propagation:"rays",delayB:40});
 const x=X.run(a),y=X.run({...a,delayB:-40}),z=X.run({...a,focusB:14});
 assert.ok(x.pair.writeOnSeed>0&&y.pair.seedOnWrite>0);
 // Gaussian tails survive the numerical time window. Compare to the forward contribution.
 assert.ok(x.pair.seedOnWrite < 1e-12*x.pair.writeOnSeed);
 assert.ok(y.pair.writeOnSeed < 1e-12*y.pair.seedOnWrite);
 assert.ok(Math.abs(x.peaks.Nt.z-z.peaks.Nt.z)>3);
 assert.ok(Math.abs(x.electrical.delta-z.electrical.delta)>2);
 const s=X.summary(x);close(s.zNt_um+s.xNt_um,a.depth);
 assert.ok(x.mos.post.mu<x.mos.pre.mu);
});
test("Shared absorption reduces to independent pulses without memory",()=>{
 const v=p({delayB:40,pairLaw:"abc",propagation:"rays",fca:0});
 const both=L.simulate(v),a=L.simulate({...v,energyB:0}),b=L.simulate({...v,energy:0});
 close(both.generated,a.generated+b.generated);close(both.absorbed,a.absorbed+b.absorbed);
 assert.equal(both.pair.crossTPA,0);assert.equal(both.pair.plasmaAbs,0);
});
test("Two-focus geometry, model domains and scan axes are validated",()=>{
 for(const opts of [{widthB:.18},{energyB:-1},{waistB:0},{input:"peak"},{gammaPair:-1},{ionShare:2},{focusB:NaN},{type:"gan"},{pairLaw:"x"}])assert.throws(()=>L.validate(p(opts)));
 const v=p(),a=X.matrixPlan(v,"focusDelta",[0,5,3],"delayB",[-20,20,3]);
 assert.equal(a.length,9);close(a.at(-1).p.focusB,v.focus-5);
 assert.equal(a.at(-1).p.delayB,20);
 assert.throws(()=>X.matrixPlan(v,"focusB",[1,2,2],"focusDelta",[1,2,2]));
 assert.throws(()=>X.plan(v,"peakPower",1,2,3));
 assert.throws(()=>X.mcCheck({...v,propagation:"rays"},500,1));
});
test("Published-energy case is rejected for quantitative interpretation",()=>{
 const r=X.run(L.preset("wangPair"));
 assert.equal(r.status,3);assert.ok(r.issues.some(v=>v.code==="critical"));
 assert.ok(r.issues.some(v=>v.code==="wave-grid"));assert.equal(r.peaks.Nt.z,null);
 assert.equal(X.best([X.summary(r)],300,0),null);
});
