"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const X=require("../src/experiment.js"),A=require("../src/research.js"),P=Plasma,L=Laser,D=Device;
const power=(v={})=>({...L.preset("power"),...v});
function profile(v={},after=false){
 const p=L.validate(power(v)),g=L.mesh(p,L.beam(p));
 return P.build(p,g,L.vec(g.nz),after);
}
function near(x,y,eps=1e-8){assert.ok(Math.abs(x-y)<=eps, x+" vs "+y)}
test("Ma values at 100 A/cm², endpoints only, middle points retained",()=>{
 const a=A.compare(),b=a.rows;
 near(a.fit.srhRatio,9.19912536,1e-7);near(a.fit.vJ,.68493113,1e-7);
 near(b[0].current_V,8.25);near(b.at(-1).current_V,2.50);
 near(a.scores.v20_V,30.49346,1e-5);near(a.scores.current_V,.22139,.00001);
 assert.ok(a.scores.reduced_V<a.scores.current_V);
 assert.ok(a.scores.oldGeometry_V>a.scores.v20_V);
 for(let v of b)near(v.drift_V+v.FS_V+v.other_V,v.current_V);
});
test("Digitized cross-sections not used to optimize b or Vj",()=>{
 const a=A.crossCheck();
 for(let [J,r] of [[200,.413],[300,.798]])near(A.rms(a.filter(v=>v.J_Acm2===J).map(v=>v.delta_V)),r,.001);
});
test("Boundary flux, integral recombination, face currents and quasi-Fermi drop",()=>{
 const v=profile(),t=v.test,w=v.profileAt;
 near(t.inj,t.loss+t.front);near(t.inj,35);assert.ok(t.err<1e-8);
 near(w.filter(r=>r.region==="N-").reduce((s,v)=>s+v.dx_um,0),315);
 near(w.filter(r=>r.region==="FS").reduce((s,v)=>s+v.dx_um,0),35);
 near(w.reduce((s,r)=>s+r.dV,0),t.v);
 near(w.reduce((s,r)=>s+r.holes_cm3*r.dx_um*1e-4*L.q,0),t.Q,1e-14);
 for(let [i,r] of w.entries()){
   near(r.electron_Acm2+r.hole_Acm2,100);
   near(t.flux[i+1]-t.flux[i],r.recomb_Acm2,1e-8);
   assert.ok(r.holes_cm3>0&&r.muN>0&&r.tauEffective_ns>0);
 }
 near(v.tau,1e9*t.Q/35);
});
test("Exact stationary limit at constant lifetime and zero emitter extraction",()=>{
 const v=profile({extract:0,srhRatio:0,fsTau:0});
 near(v.test.Q,1e-6*v.test.inj,1e-13);
 near(v.test.front,0);near(v.tau,1000,1e-6);
});
test("Time integration conserves Q for SRH and excess B/C",()=>{
 for(let recombBase of ["srh","abc"]){
   const b=profile({recombBase}),tail=b.turnOff();
   assert.ok(tail.err<1e-8&&tail.maxResidual<1e-7&&tail.t10>0);
   near(tail.collected+tail.rec+tail.data.at(-1).fraction,1,1e-9);
   assert.ok(tail.data.every((r,i,t)=>r.Q>=0&&(!i||r.Q<t[i-1].Q)));
 }
 assert.ok(profile({recombBase:"abc"}).test.Q<profile().test.Q);
});
test("Three meshes independent of fitting at level 2",()=>{
 const a=[1,2,3].map(quality=>profile({quality}));
 assert.ok(a[0].indices.length<a[1].indices.length&&a[1].indices.length<a[2].indices.length);
 near(a[1].test.v,a[2].test.v,.002);near(a[1].turnOff().t10/a[2].turnOff().t10,1,.02);
});
test("Additional recombination is confined to the specified layer for either incidence",()=>{
 for(const source of ["front","back"]){
  const p=A.layer(power({source}),"direct",200,.18,1e9);
  const a=profile(p),b=profile(p,true);
  near(b.profileAt.filter(v=>v.extra_rate_s).reduce((s,r)=>s+r.dx_um,0),.18);
  near(a.profileAt.reduce((s,r)=>s+r.extra_rate_s,0),0);
  assert.ok(b.test.v>a.test.v&&b.test.Q<a.test.Q);
  assert.ok(b.profileAt.every((r,i)=>r.muN===a.profileAt[i].muN&&r.Nt===0));
  near(b.test.v,7.41435,.003);
 }
});
test("Recombination profile, layer voltage and inverse I–V agree",()=>{
 const p=A.layer(power(),"direct",200,.18,1e9),r=X.run(p);
 near(r.electrical.post.Vce,9.266655,.00001);
 near(D.channel(p,r.dev.final,p.vg,r.electrical.post.Vce),100,1e-6);
 near(r.electrical.pre.mu,r.electrical.post.mu);near(r.dev.shift,0);
 assert.ok(!r.issues.some(v=>v.severity>1));near(X.summary(r).layer_rate_s,1e9);
});
test("Independent validation of layer and series bounds",()=>{
 const p=A.layer(power(),"direct",1,.18,1e9);
 for(let v of [{solver:"classic"},{type:"mos"},{layerStart:.5},{layerStart:350.9},{layerRate:-1},{layerRate:NaN},{fsWidth:200,depth:200}])assert.throws(()=>L.validate({...p,...v}));
 const plan=X.matrixPlan(p,"layerStart",[1,300,3],"layerRate",[1e5,1e9,2,true]);assert.equal(plan.length,6);
 assert.throws(()=>X.plan(power(),"layerRate",1e5,1e9,2));
});
test("Drift and buffer lifetime assumptions are experimentally distinguishable",()=>{
 const p=power({fsTau:0});near(A.runAt(p,300).V,18.409,.002);near(A.fitMa(p).srhRatio,16.1784,.001);
});
test("Dang WLS, conditional electrical activity and no extrapolation",()=>{
 const a=A.fitPits();near(a.b,.962455,.00001);near(a.predict(.72),6807268.4,1);near(a.cv,1.96466,.00001);
 assert.throws(()=>a.predict(.47));assert.throws(()=>a.predict(1.44));
 assert.throws(()=>A.layer(power(),"pits",1,.18,.72));
 const p=A.layer(power(),"pits",1,.18,.72,100);
 near(p.layerRate*1.8e-5,p.sigma*p.thvel*100*a.predict(.72));
});
test("QSSPC maxima and fixed-density section. Respect distinct surface factors",()=>{
 const l=A.fitLife(),f=A.fitFluence();near(l.cv,44.109,.001);near(f.cv,39.1616,.001);
 near(A.layer(power(),"life",50,.18,4).layerRate*1.8e-5,.015*l.rate(4));
 near(A.layer(power(),"fluence",50,.18,1.5).layerRate*1.8e-5,.03*f.rate(1.5));
 assert.throws(()=>A.layer(power(),"life",50,.18,2.4));
 assert.throws(()=>f.rate(2.8));assert.throws(()=>l.rate(21));
 assert.equal(f.table.at(-1).fit_us,null);assert.equal(A.etch[2].lower_nm,null);
});
test("Nonlinear voltage table interpolates independent current samples",()=>{
 const b=profile();
 for(let j of [24.5,50.35,155.21,201.1,360.32])near(b.drop(j),b.at(j).v,.003);
});

test("Custom fluence series round-trip, controls, counts and units",()=>{
 const rows=A.fluence.slice(0,-1).reverse(),fit=A.ownSeries(rows);
 near(fit.A,A.fitFluence().A);near(fit.b,A.fitFluence().b);
 const p=A.layer(power({calibData:rows,calibW:300,calibSides:2}),"custom",200,.18,1.5);
 near(p.layerRate,A.layer(power(),"fluence",200,.18,1.5).layerRate/2);
 assert.equal(p.calibData[0][0],0);
 assert.throws(()=>fit.rate(2.5));assert.throws(()=>A.ownSeries(rows.slice(0,4)));
 assert.throws(()=>A.ownSeries([[0,900],[1,650],[1,648],[3,100]]));
 assert.throws(()=>A.ownSeries([[0,900],[1,650],[2,945],[3,100]]));
 assert.throws(()=>L.validate({...p,calibSides:1.5}));
});
