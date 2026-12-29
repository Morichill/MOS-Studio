"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,D=globalThis.Device;
const p=(k="mos",v={})=>({...L.preset(k),quality:1,...v});
const run=(k,v)=>X.run(p(k,v));
const eq=(a,b,tol=1e-10)=>A.ok(Math.abs(a-b)<=tol,a+" != "+b+" ± "+tol);
const rel=(a,b,eps=1e-8)=>eq(a/b,1,eps);
test("Input domain and profile validation",()=>{
 for(let v of [{width:.199},{width:10001},{focusMode:"x"},{NA:0},{profile:[[1,2],[0,2]]},{damage:"measured"},{alpha:-.01},{quality:2.5},{rep:0},{emit:0},{film:5000},{pulse:"?"},{delay:NaN}])A.throws(()=>L.validate(p("mos",v)));
 for(let k in L.presetChanges)L.validate(L.preset(k));
});
test("Gaussian normalization, finite 1/e² radius and temporal FWHM",()=>{
 let v=p(),a=L.beam(v);
 rel(a.area,Math.PI/2,3e-6);rel(a.duration,v.width*1e-12*Math.sqrt(Math.PI/(4*Math.LN2)),2e-8);
 rel(a.radius(a.zr),Math.SQRT2*a.waist);eq(L.temporal(v,.5),.5);eq(L.spatial(v,1),Math.exp(-2));
});
test("Sech² and top hat, annulus and anti-Gaussian normalization",()=>{
 rel(L.beam(p("mos",{pulse:"sech"})).duration,2e-12/Math.acosh(Math.SQRT2),1e-6);
 rel(L.beam(p("mos",{shape:"flat"})).area,Math.PI);
 let v=p("ring");rel(L.beam(v).area,Math.PI*Math.E/2,1e-6);eq(L.spatial(v,0),0);eq(L.spatial(v,Math.SQRT1_2),1);
 let u=p("mos",{shape:"inverse"});eq(L.spatial(u,0),0);eq(L.spatial(u,1),1);eq(L.spatial(u,1+1e-8),0);
});
test("Energy, average power, peak power and fluence inputs are equivalent",()=>{
 let v=p(),a=L.beam(v);
 for(let [input,values] of [["average",{avgPower:a.avg*1e3}],["fluence",{fluence:a.F/1e4}],["peak",{peakPower:a.peak}]]){
   rel(L.beam({...v,...values,input}).energy,a.energy);
 }
});
test("Focal volume geometry and NA",()=>{
 const a=L.beam(p("igbt")),b=L.beam(p("igbt",{na:a.na,focusMode:"na"}));
 rel(a.waist,b.waist);rel(a.zr,b.zr);rel(a.radius(55e-6),a.waist);
});
test("Closed forms for linear, two-photon and simultaneous absorption",()=>{
 const I=3.1e13,alpha=3e5,beta=1.2e-10,d=1e-6;
 rel(L.attenuation(I,alpha,0,d)[0],I*Math.exp(-alpha*d));
 rel(L.attenuation(I,0,beta,d)[0],I/(1+I*beta*d));
 const [out,a,b]=L.attenuation(I,alpha,beta,d);
 rel(a,alpha/beta*Math.log((alpha+beta*I)/(alpha+beta*out)),1e-10);
 rel(out+a+b,I);
});
test("Energy and pair balance, heating and nonnegative states in every example",()=>{
 for(let key in L.presetChanges){
   const smoke=["wangFull","wangPupil"].includes(key)?{chirpB:0,energy:.01,energyB:.02,widthB:.4,delayB:.1,tail:3,
     focus:6,focusB:6,probeZ:6,depth:13,pumpSpan:3}:{};
   const r=run(key,{heatSink:2.5,radEscape:.4,...smoke});
   A.ok(Object.values(r.check).every(e=>e<1e-7),key+" "+JSON.stringify(r.check));
   for(const a of Object.values(r.field))A.ok(a.every(x=>Number.isFinite(x)&&x>=0));
   A.ok(r.signal.every(a=>a.N>=0&&a.Tmax>=r.p.T0&&a.current>=0));
   A.ok(r.signal.every(a=>a.filled>=0&&a.filled<=1.000000001));
 }
});
test("Beer–Lambert law independent of waist and focus in a homogeneous stack",()=>{
 for(let [shape,focus] of [["gauss",0],["ring",2],["inverse",4]]){
   const a=run("mos",{stack:"bulk",depth:5,alpha:4000,beta:0,shape,focus});
   rel(a.absorbed,a.b.energy*a.b.eff*(1-Math.exp(-2)));
   rel(a.generated,a.absorbed/a.b.photon);
 }
});
test("Only active Si attenuates in SOI, reversal does not change integrated linear absorption",()=>{
 const a=run("mos"),b=run("mos",{source:"back"});
 rel(a.absorbed,b.absorbed);
 rel(a.absorbed,a.b.energy*a.b.eff*(-Math.expm1(-a.b.alpha*(a.p.depth-a.p.box/1000)*1e-6)));
});
test("Weak two-photon law is quadratic in energy and inverse in width",()=>{
 const a=run("igbt",{energy:.0001,width:.2}),b=run("igbt",{energy:.0002,width:.2}),c=run("igbt",{energy:.0001,width:.4});
 rel(b.generated,4*a.generated,5e-5);rel(a.generated,2*c.generated,5e-5);rel(a.two,2*a.generated*a.b.photon);
});
test("Sub-bandgap photons in GaN at 1064 nm do not generate pairs in the one/two-photon model",()=>{
 let a=run("gan",{lambda:1064,beta:3});eq(a.generated,0);eq(a.electrical.peak.delta,0);A.ok(a.issues.some(v=>v.code==="gap"));
});
test("Free-carrier and parasitic absorption are not assigned to pair creation",()=>{
 let a=run("gan",{lambda:1064,parasitic:1e4});A.ok(a.absorbed>0);eq(a.generated,0);
 const b=run("mos",{fca:1e-14});A.ok(b.passive>0);rel(b.generated,b.one/b.b.photon);
});
test("Axisymmetric projection and two directional diffusion operators conserve integrals",()=>{
 const v=p("ring"),b=L.beam(v),g=L.mesh(v,b),m=L.rayGeometry(g,b,v);
 for(let l of m.layers)for(let k=0;k<g.rays;k++){let s=0;for(let i=l.starts[k];i<l.starts[k+1];i+=2)s+=l.links[i+1];eq(s,1)}
 for(let heat of [false,true]){
   const u=Float64Array.from(g.volume,(_,j)=>j%23),sum=L.sumVolume(g,u,heat);
   L.transport(u,g,L.operator(g,heat,v),1e-10,L.vec(g.k));rel(L.sumVolume(g,u,heat),sum,1e-10);
 }
});
test("Recombination and recovery limiting cases",()=>{
 rel(L.recombine(1e22,1,0,0),.5e22);
 const x=L.recombine(1e24,0,1e-24,1e-48);rel(x+x*x*1e-24+x*x*x*1e-48,1e24);
 eq(L.exposed(.02,{pulses:40,retention:1}),1-Math.exp(-.8));
 eq(L.exposed(.02,{pulses:40,retention:0}),1-Math.exp(-.02));
});
test("No pulse and complete reflection leave the electrical state unchanged",()=>{
 for(const v of [{energy:0},{reflect:1},{trans:0}]){
   const a=run("ring",v);eq(a.dev.shift,0);eq(a.electrical.before,a.electrical.after);eq(a.electrical.peak.delta,0);
 }
});
test("Dark threshold response to sheet charge and oxide thickness",()=>{
 const v=p(),a=D.gate(v),b=D.gate({...v,qox:v.qox+1e11});eq(b.Vt-a.Vt,-L.q*1e15/a.C);
 rel(D.gate({...v,tox:2*v.tox}).C,a.C/2);
});
test("HEMT charge control at zero bias and monotone IV",()=>{
 for(let k of ["gan","gaas"]){
   const r=run(k);rel(D.nsheet(r.p,r.dev.initial,0),r.p.ns,1e-6);
   const v=D.iv(r);eq(v.out[0].before,0);
   for(let c of [v.transfer,v.out])A.ok(c.every((a,j)=>!j||a.before>=c[j-1].before-1e-12));
 }
});
test("Manual defect sheet changes charge and mobility independently of laser energy",()=>{
 const a=run("sheet"),b=run("sheet",{energy:.01,charge:0});
 A.ok(a.electrical.post.mu<a.p.mu&&a.dev.shift>0);
 eq(b.dev.shift,0);rel(a.dev.def,b.dev.def);rel(b.electrical.post.mu,a.electrical.post.mu);
});
test("IGBT plasma balance, voltage inversion and turn-off",()=>{
 const a=run("buried"),e=a.electrical;
 for(const v of [a.dev.initial,a.dev.final]){
   A.ok(v.bulk.check<1e-7);A.ok(v.bulk.turnOff().err<1e-7);
   rel(D.channel(a.p,v,a.p.vg,D.voltage(a.p,v,a.p.vg,a.p.jTest)),a.p.jTest);
 }
 A.ok(e.pre.tail.t10>e.post.tail.t10&&e.post.Vce>e.pre.Vce);
});
test("Uniform drift layer, zero extraction and analytical storage J × η × τ",()=>{
 const r=run("igbt",{extract:0,offExtract:0,energy:0});
 rel(r.dev.initial.bulk.stored,r.p.inj*r.p.tau*1e-9);
 rel(r.electrical.pre.tail.t10,r.p.tau*Math.log(10),.07);
});
test("Depth and pulse-duration endpoints, back side coordinate convention",()=>{
 let r=run("igbt",{width:10000,pulse:"rect",source:"back",damage:"manual",manualZ:15,manualSigma:2});
 eq(r.b.duration,1e-8,1e-18);eq(r.peaks.Nt.z,r.p.depth-15,.4);
 const v=run("tpa");rel(v.p.width,.2);
});
test("Statistical optical control of TPA",()=>{
 let a=X.mcCheck(p("buried"),30000,421);
 A.ok(Math.abs(a.reference-a.energy)<5*a.stderr);A.equal(a.hit,a.two);A.equal(a.one,0);
});
test("Fit recovers input parameters and rejects inconsistent data",()=>{
 const data=[5,20,45,75,90].map(U=>[U,1e17*(-Math.expm1(-((U/60)**2.1)))]);
 let o=X.fitDose(data,1e17);eq(o.Us,60);eq(o.exponent,2.1);
 A.throws(()=>X.fitDose(data,1e15));A.deepEqual(X.parsePairs("z;Nt\n1,2;3e14\n2,1;5e14"),[[1.2,3e14],[2.1,5e14]]);
});
test("Sweep bounds and impossible target",()=>{
 const v=p();eq(X.plan(v,"width",.2,10000,11,true)[10].value,10000);
 A.throws(()=>X.plan(v,"width",.1,10000,11,true));
 A.equal(X.best([{status:1,zNt_um:12,NtMax_cm3:25}],20,100),null);
});


test("Two sub-gap photons store the full band gap in a newly created pair",()=>{
 const r=run("buried",{energy:.01,D:0,tau:1e6,B:0,auger:0});
 const point=r.signal[r.electrical.index];A.ok(point.Ntotal>0);
 rel(point.stored*1e-9/point.Ntotal/L.q,1.12);
});
test("Piecewise linear external sheet is integrated over finite-volume cells",()=>{
 for(let source of ["front","back"]){
  const r=run("igbt",{source,energy:0,damage:"measured",profile:[[10,0],[10.001,1e16],[10.002,0]]});
  rel(r.depth.reduce((v,n,i)=>v+n*r.g.dz[i]*100,0),1e9,1e-6);
 }
});
test("Terminal injection split conserves ambipolar current for both limiting cases",()=>{
 for(let splitInj of [0,.5,1]){
  const r=run("igbt",{energy:0,splitInj});A.ok(r.dev.initial.bulk.check<1e-7);
 }
});
test("Thick drift region with weak injection is flagged",()=>{
 const r=run("igbt",{depth:316,tau:300,jTest:100,energy:0});
 A.ok(r.issues.some(v=>v.code==="injection")&&r.issues.some(v=>v.code==="thick"));
});


test("Cartesian matrix preserves both independent controls and rejects alias axes",()=>{
 const v=p("buried"),a=X.matrixPlan(v,"focus",[10,70,4,false,1],"energy",[1,2,3,false,1]);
 eq(a.length,12);eq(a[8].p.energy,2);eq(a[9].p.focus,30);eq(a[0].p.quality,1);
 A.throws(()=>X.matrixPlan(v,"na",[.2,.3,3],"waist",[1,2,3]));
 A.throws(()=>X.matrixPlan(v,"avgPower",[1,50,5],"energy",[1,2,3]));
});

