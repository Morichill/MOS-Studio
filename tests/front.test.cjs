"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,F=globalThis.SiFront;
const p=(opts={})=>({...L.preset("wangFront"),...opts});
const close=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),a+" != "+b);
function stack(n,k,d,parts=1,n0=3.48){
 const a=Array(parts).fill(d/parts),loss=new Float64Array(parts);
 const R=F.column(0,parts-1,1,0,a,n0,2*Math.PI/1.55,Array(parts).fill(n),Array(parts).fill(k),loss);
 const T=(1-R)*Math.exp(-a.reduce((s,v,i)=>s+v*loss[i],0));
 return {R,T,A:1-R-T};
}
test("Transparent, half-wave and quarter-wave slab at normal incidence",()=>{
 close(stack(3.48,0,1.3).T,1);
 close(stack(2,0,1.55/4).R,0);
 const r=(3.48-2)/(3.48+2);
 close(stack(2,0,1.55/8).R,4*r*r/(1+r*r)**2);
 close(stack(2,0,1.55/8).A,0);
});
test("A lossy slab has the Airy transmission, independent of subdivision",()=>{
 const n=2.1,d=.45,k=.8,z=3.48,w=2*Math.PI/1.55;
 const a=stack(n,k,d),b=stack(n,k,d,40);
 close(a.R,b.R);close(a.T,b.T);assert.ok(a.A>0);
 const re=(z*z-n*n-k*k)/((z+n)**2+k*k),im=-2*z*k/((z+n)**2+k*k);
 const u=re*re-im*im,v=2*re*im,g=Math.exp(-2*w*d*k),c=Math.cos(2*w*n*d),s=Math.sin(2*w*n*d);
 close(a.T,g*((1-u)**2+v*v)/((1-g*(u*c-v*s))**2+(g*(u*s+v*c))**2));
});
test("Opaque melt tends to the Si/liquid Fresnel limit without overflow",()=>{
 const a=stack(7.1,7.2,1000,9);
 close(a.R,((3.48-7.1)**2+7.2**2)/((3.48+7.1)**2+7.2**2));close(a.T,0);close(a.A+a.R,1);
});
test("Molar enthalpy is referenced to 300 K and temperature stays at Tm during fusion",()=>{
 const m=F.properties(300);
 close(m.onset/1e6,2980.78417,1e-7);close(m.latent/1e6,4163.29462,1e-7);
 for(const x of [0,.2,.9,1]){
  const h=m.onset+x*m.latent;
  close(m.rise(h)+300,1685);close(m.fraction(h),x);
 }
 close(m.rise(m.full+100*m.liquidC),1485);
 assert.ok(F.properties(400).onset<m.onset);
});
test("Implicit enthalpy transport conserves total heat and resolidifies an isolated cell",()=>{
 const a=L.preset("meltCycle"),g=L.mesh(a,L.beam(a)),op=L.operator(g,true,a);
 const h=F.thermal(a,g,op),heat=L.vec(g.k),j=Math.floor(g.nz/2)*g.nr;
 h.H[j]=h.mat.full*1.1;
 const E0=L.sumVolume(g,h.H);
 h.advance(1e-17,heat,0);assert.equal(h.liquid[j],1);
 for(let i=1;i<=16;i++)h.advance(i*3e-12,heat,i);
 close(L.sumVolume(g,h.H)/E0,1,1e-8);
 assert.equal(h.liquid[j],0);assert.equal(h.finish().fields.resolid[j],1);
 assert.ok(h.H.every(x=>x>=-1e-6));
});
test("Thermal coupling, reflected power and liquid absorption obey separate budgets",()=>{
 const a=L.preset("meltCycle"),r=X.run({...a,heatSink:2}),d=r.pair;
 assert.ok(r.fusion.maxVolume>0&&d.reflected>0&&d.liquidAbs>0);
 assert.equal(r.peaks.liquid.peak,0);
 close((r.absorbed+r.transmitted+d.reflected)/(r.b.energy*r.b.eff),1,1e-8);
 const power=r.signal.reduce((e,t,i,s)=>i?e+(t.returnA+t.returnB)*(t.t-s[i-1].t)*1e-12:e,0);
 close(power/d.reflected,1);
 for(const x of Object.values(r.check))assert.ok(x<1e-7);
 assert.ok(r.outHeat>0);
});
test("Switches isolate reflection and phase change, including the zero-energy case",()=>{
 const a=L.preset("meltCycle");
 const heat=X.run({...a,frontModel:"heat"}),opt=X.run({...a,frontModel:"reflect"});
 assert.equal(heat.pair.reflected,0);assert.ok(heat.fusion.maxVolume>0);
 assert.equal(opt.fusion,undefined);assert.ok(opt.pair.reflected>0);
 const dark=X.run({...a,energyB:0});
 assert.equal(dark.fusion.maxTime,null);assert.equal(dark.peaks.melt.z,null);assert.equal(dark.pair.reflected,0);
});
test("Window is derived from Gaussian fractions and independently set thresholds",()=>{
 const a=p(),w=F.windowOf(a);assert.ok(w.hi<0&&w.lo<w.hi);
 for(const dt of [w.lo,w.hi])close(F.split(a,dt).score,1,1e-7);
 const hits=[];
 for(let dt=-10;dt<=10;dt+=2){
  const x=F.split(a,dt);if(x.below)hits.push(dt);
  close(x.seeded+F.split(a,-dt).seeded,1);
  close(x.pre_nJ+x.post_nJ,a.energyB);
 }
 assert.deepEqual(hits,[-4,-2]);assert.equal(F.split(a,0).seeded,.5);
 close(F.windowOf(p({width:.4,widthB:20})).hi,2*w.hi);
 assert.equal(F.windowOf(p({energy:0})),null);assert.equal(F.windowOf(p({energyB:400})),null);
 assert.equal(F.windowOf(p({siteMix:1})),null);assert.equal(F.windowOf(p({energyB:1000})),null);
 assert.equal(F.split(p({energy:0})).seeded,0);
});
test("Advanced modes reject unsupported material domains and nonphysical thresholds",()=>{
 for(const bad of [{stack:"soi"},{pairLaw:"abc"},{lambda:1650},{T0:280},{thSeed:0},{siteMix:2}])assert.throws(()=>L.validate(p(bad)));
 assert.equal(L.preset("wangPair").frontModel,"off");
});
test("Strong case explicitly flags loss of validity before the second pulse",()=>{
 const a=X.run(p());assert.equal(a.status,3);
 assert.ok(a.fusion.limitTime<0&&a.issues.some(v=>v.code==="hot-limit"));
 assert.ok(a.fusion.meltStart<a.fusion.limitTime);
});
test("Inverse constraints on E_B distinguish the two readings of figure 3e",()=>{
 const a=p(),v=F.bounds(a,[-4,-2]);
 close(v.lower,690);assert.ok(v.possible&&v.upper>750&&v.upper<760);
 assert.equal(F.bounds(a,[2,4]).possible,false);
 assert.equal(F.bounds(a,[0,2,4]).possible,false);
 for(const energyB of [v.lower-.01,v.lower+.01,v.upper-.01,v.upper+.01]){
  const missing=[];
  for(let t=-10;t<=10;t+=2)if(F.split({...a,energyB},t).below)missing.push(t);
  assert.equal(missing.join(",")==="-4,-2",energyB>=v.lower&&energyB<v.upper);
 }
});
