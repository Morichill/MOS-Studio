"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const X=require("../src/experiment.js"),S=require("../src/evidence.js");
const {Laser:L,MosPhysics:M,Device:D}=globalThis;
const params=(name,o={})=>({...L.preset(name),quality:1,...o});
const rel=(x,y,e=1e-8)=>A.ok(Math.abs(x/y-1)<e,x+" vs "+y);
function mos(o={}){
 const p=params("mosInterface",{manualN:0,deltaOx:0,deltaDit:0,...o});
 return D.prepare(L.simulate(p));
}
test("Poisson: homogeneous flat bands, zero excess charge",()=>{
 const d=mos({dit0:0,qox:0,work:0,vg:0});
 A.ok(Math.abs(d.initial.point.psi)<1e-9);A.ok(d.initial.point.ns<.01);
 A.ok(d.initial.point.residual_Cm2<1e-10);
});
test("Threshold at prescribed surface potential and neutral Gauss cell",()=>{
 const d=mos({manualN:2e17,deltaDit:4e11});
 for(const s of [d.initial,d.final]){
   const v=s.mos.solve(s.Vt,0);
   rel(v.psi,2*s.mos.phi,1e-7);A.ok(v.residual_Cm2<1e-9);
 }
 A.ok(d.shift>0);A.ok(d.final.mu<d.initial.mu);
});
test("Oxide charge first moment and sign",()=>{
 const d=mos({deltaOx:1.5e11,oxidePos:.15});
 rel(d.shift,-L.q*1.5e15*.85/d.base.C);
 A.equal(mos({deltaOx:1.5e11,oxidePos:1}).shift,0);
 A.ok(mos({deltaOx:-1.5e11}).shift>0);
});
test("Back gate couples through BOX and VSB raises bulk threshold",()=>{
 const at=x=>mos({stack:"soi",film:50,backBias:x}).initial;
 A.ok(at(1).Vt<at(0).Vt);
 A.ok(mos({vsb:.4}).initial.Vt>mos().initial.Vt);
 A.ok(at(-.5).point.residual_Cm2<1e-9);
});
test("Current integrates positive conductivity and scales with width",()=>{
 const a=mos().initial.mos;
 A.equal(a.current(.7,0),0);
 A.ok(a.current(.7,.5)>a.current(.7,.05));
 rel(mos({W:10}).initial.mos.current(.7,.5),2*a.current(.7,.5));
 A.ok(mos({contact:1}).initial.mos.current(.7,.05)<a.current(.7,.05));
});
test("Neutral scattering centres change transport at fixed electrostatic threshold",()=>{
 const near=mos({charge:0,manualN:2e17}),deep=mos({charge:0,manualN:2e17,manualZ:.25});
 A.equal(near.shift,0);A.ok(near.final.mu<deep.final.mu*.95);
});
test("Analytical rectangle-disk overlap and weights",()=>{
 const p={L:2,W:2,offset:0},g={radius:[0,1e-6],R:[0,1e-6,2e-6]};
 const w=M.rectWeights(p,g);rel(w[0],Math.PI/4);rel(w[0]+w[1],1);
 A.equal(M.rectWeights({...p,offset:6},g)[1],0);
});
test("SOI: BOX and handle cannot feed active film reservoir",()=>{
 const p=params("mos1550"),g=L.mesh(p,L.beam(p)),w=M.collectionWeights(p,g);
 A.ok(w.some(x=>x>0));
 for(let k=0;k<w.length;k++){
  A.ok(w[k]>=0&&w[k]<=p.collection+1e-12);
  if(g.x[Math.floor(k/g.nr)]>=g.back)A.equal(w[k],0);
 }
});
test("Analytical box generation and relaxation conserve separate populations",()=>{
 const p=params("mos1550"),signal=[{t:0,injected:0},{t:18,injected:123},{t:200,injected:0}];
 const a=M.kinetics(p,signal);
 const z=1+18/(p.tau*1e3);
 rel(signal[1].fastPairs,123*(-Math.expm1(-z))/z);
 rel(a.feed,a.out+a.dead+a.fast);rel(a.feed,a.bodyOut+a.holes);A.ok(a.err<1e-13);
 A.equal(M.kinetics({...p,bodyMode:"tied"},signal).bodyOut,0);
});
test("Photocurrent integral uses charge outflow even on sparse tail grid",()=>{
 const r=X.run(params("mos1550",{tmob:0,trapSheet:0}));
 rel(r.electrical.integral,r.mos.charge_fC+r.mos.bipolar_fC,1e-6);
 A.ok(r.mos.bipolar_fC>r.mos.charge_fC);
 rel(r.mos.charge_fC,L.q*1e15*r.collection.out*(-Math.expm1(-r.p.vd/r.p.collectionBias)));
 A.equal(r.electrical.before,r.electrical.after);
});
test("Weak Gaussian TPA finite thickness and E squared",()=>{
 const p=params("mos1550",{stack:"bulk",focus:20,energy:.001,alpha:0,bodyMode:"tied"});
 const b=L.beam(p),r=L.simulate(p),l=2*b.zr*Math.atan(20e-6/b.zr);
 const N=b.beta*(b.energy*b.eff)**2*Math.sqrt(2*Math.log(2)/Math.PI)*l/(2*b.photon*Math.PI*b.waist**2*p.width*1e-12);
 rel(r.generated,N,.014);rel(L.simulate({...p,energy:.002}).generated,4*r.generated,.001);
 A.ok(r.check.optical<1e-10&&r.phase.wave.edgeFraction<.0001);
});
test("Diffraction without absorption conserves energy",()=>{
 const r=L.simulate(params("mos1550",{alpha:0,beta:0,fca:0}));
 rel(r.transmitted,r.b.energy*r.b.eff);A.equal(r.generated,0);
});
test("Satellite conserves total energy, including coincident pulses",()=>{
 rel(S.fraction(.01,.19,11),.11/.30);
 const p=params("mosVolume",{satDelay:0}),b=L.beam(p);
 rel(b.duration,Math.sqrt(Math.PI/(4*Math.LN2))*(p.width+p.satContrast*p.satWidth)*1e-12/(1+p.satContrast));
 for(const satDelay of [-20,0,20]){
   const r=L.simulate({...p,satDelay});A.ok(r.check.optical<1e-9);A.ok(r.check.carriers<1e-9);
 }
});
test("Yield uses accumulated generated pairs, zero ceiling and zero Y are finite",()=>{
 const p=params("mosVolume",{stableYield:.001,pulses:10});
 const r=L.simulate(p),a=r.peaks.pairs.peak;
 rel(r.peaks.Nt.peak,-p.ceiling*Math.expm1(-p.pulses*p.stableYield*a/p.ceiling));
 for(const change of [{stableYield:0},{ceiling:0}])A.ok(L.simulate({...p,...change}).field.Nt.every(n=>n===0));
});
test("Structural outcomes, censored observations and fitted electrical yield stay distinct",()=>{
 const [lo,hi]=S.wilson(4,10);rel(lo,.16818,.001);rel(hi,.6873,.001);
 A.throws(()=>S.wilson(2,1));A.equal(S.contrast[0].post_uJ,null);
 const ns=1e18,points=[1e19,2e19,4e19].map(g=>[g,-ns*Math.expm1(-.003*g/ns)]);
 rel(S.fit(points,ns).y,.003);
 A.throws(()=>S.fit([[1,ns],[2,1]],ns));A.throws(()=>S.fit([[1,10],[2,20]],ns));
});
test("Enforce model domain and constrained scan inputs",()=>{
 const p=params("mosVolume");
 for(const bad of [{shape:"inverse"},{lambda:1150},{m2:1.4},{vd:12},{stableYield:-.1},{satWidth:0}])A.throws(()=>L.validate({...p,...bad}));
 A.equal(X.plan(p,"deltaOx",-1e10,1e10,3)[1].p.deltaOx,0);
 A.equal(X.plan(p,"satDelay",-20,20,3)[0].p.satDelay,-20);
});
test("Archived projects load with backward-compatible model defaults",()=>{
 const fs=require("node:fs"),path=require("node:path"),dir=path.join(__dirname,"../examples");
 for(const f of fs.readdirSync(dir).filter(f=>f.endsWith(".json"))){
   if(Object.hasOwn(require("./examples40.cjs"),f))continue;
   if(Object.hasOwn(require("./examples41.cjs"),f))continue;
   if(/^oxygen4[34](?:-[a-z]+)?\.json$/.test(f))continue;
   if(["compare42.json","compare42-dry.json","compare42-implant.json"].includes(f))continue;
   if(Object.hasOwn(require("./examples37.cjs"),f)||Object.hasOwn(require("./examples38.cjs"),f))continue;
   if(["field33.json","record33.json","train34.json","dense35.json","plasma35.json","bands36.json","field36.json"].includes(f))continue;
   const file=JSON.parse(fs.readFileSync(path.join(dir,f),"utf8"));
   A.ok(file.params,f);
   const p=L.validate({...L.defaults,...file.params});
   if(!["2.2","2.3","2.4","2.5","2.6","2.7","2.8","2.9","2.10","2.11","2.12","2.13","2.14","2.15","2.16","2.17","2.18","2.19","2.20","2.21","2.22","2.23","2.24"].includes(file.version))A.equal(p.mosModel,"compact");
 }
});
test("Gaussian analytical control excludes the buried oxide",()=>{
 const r=X.run(params("mos1550")),a=X.weakTPA(r),z=r.b.zr,t=x=>Math.atan((x-r.p.focus)*1e-6/z);
 rel(a.effective_um,1e6*z*(t(40)-t(39.88)+t(39.735)-t(0)));
 A.ok(Math.abs(a.relative)<.015);
 A.equal(X.weakTPA({...r,p:{...r.p,pulse:"satellite"}}),null);
});
