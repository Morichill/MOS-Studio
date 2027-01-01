"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const C=require("../src/centres42.js"),T=require("../src/traps41.js");
const L=require("../src/transport41.js").create();
const S=require("../tools/centres42.cjs"),read=require("../tools/study-table.cjs");
const {kB,q}=require("../src/physics.js");
function near(a,b,tol=1e-10,base=0){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(base,Math.abs(b)),a+" vs "+b);
}
function replay(rows,archive){
 assert.equal(rows.length,archive.length);
 for(const [i,row] of rows.entries()){
   assert.deepEqual(Object.keys(row),Object.keys(archive[i]));
   for(const [key,val] of Object.entries(row)){
     if(typeof val==="number")near(val,archive[i][key],2e-8,key.endsWith("_ppm")?1:1e-3);
     else assert.equal(val,archive[i][key]);
   }
 }
}

test("VO and amphoteric VOH share the same populations as the device SRH operator",()=>{
 const vo=2e14,voh=1e13;
 for(const n of [1e13,1e15,3e17])for(const p of [1e20/n,1e14,1e16]){
   for(const vohP_cm2 of [1e-17,1e-15,1e-13]){
     const c={...C.defaults,n_cm3:n,p_cm3:p,vohP_cm2};
     const r=C.create(c)({vo,voh});
     const defs=T.species({species:"VO",sigmaN_cm2:c.voN_cm2,sigmaP_cm2:c.voP_cm2,
       vohN_cm2:c.vohN_cm2,vohP_cm2});
     const ref=T.site(defs,vo,voh,c.nd_cm3/T.scale).evaluate(n/T.scale,p/T.scale);
     near(r.positive_cm3-r.negative_cm3,T.scale*ref.charge,1e-9,1);
     near(r.charged_cm3,T.scale*ref.z2);
     const z=.5*(n+p+Math.hypot(n-p,2e10));
     near(r.voLoss_s1+r.vohLoss_s1,ref.loss*z/T.scale);
     near(r.neutral_cm3+r.charged_cm3,vo+voh);
   }
 }
});

test("A common capture scale changes lifetimes but leaves steady transport unchanged",()=>{
 const ref=C.create(),centres={voh:2e14},a=ref(centres);
 for(const g of [.01,100]){
   const alt=C.create({vohN_cm2:g*1e-15,vohP_cm2:g*1e-15}),b=alt(centres);
   for(const k of ["muN","muP","waveN","waveP","positive_cm3","negative_cm3"])near(b[k],a[k]);
   near(b.vohLoss_s1,g*a.vohLoss_s1);
   for(const k of ["vohPlus","vohMinus"])near(alt.step(10/g)[k],ref.step(10)[k]);
 }
});

test("Detailed balance at np=ni² makes equilibrium occupancy independent of capture coefficients",()=>{
 const a=C.create({n_cm3:1e13,p_cm3:1e7}),b=C.create({
   n_cm3:1e13,p_cm3:1e7,vohN_cm2:1e-18,vohP_cm2:1e-12,vohDonorN_cm2:1e-11,vohDonorP_cm2:1e-15
 });
 const input={voh:1e14};
 for(const k of ["positive_cm3","negative_cm3","charged_cm3","muN","muP"])near(a(input)[k],b(input)[k]);
 assert.notEqual(a(input).vohLoss_s1,b(input).vohLoss_s1);
});

test("The sum of squared charges survives near compensation and inverse-mobility contributions add",()=>{
 const r=C.create()({vo:8e13,voh:1.2e14});
 assert.ok(Math.abs(r.positive_cm3-r.negative_cm3)<.1*r.charged_cm3);
 near(r.positive_cm3+r.negative_cm3,r.charged_cm3);
 const c=C.defaults,d=L.excessInverse(c.n_cm3,c.p_cm3,c.nd_cm3,r.charged_cm3);
 near(r.voInvN+r.vohInvN,d.invN);near(r.voInvP+r.vohInvP,d.invP);
 near(r.muN,1/(1/c.muN+d.invN));near(r.muP,1/(1/c.muP+d.invP));
 assert.ok(r.voInvN>0&&r.vohInvN>0&&r.voInvP>0&&r.vohInvP>0);
});

test("Electrically inactive products can retain elastic scattering",()=>{
 const f=C.create(),clean=f({}),a=f({vo2:1e14}),b=f({voh2:1e14});
 assert.deepEqual(a,b);
 assert.equal(a.voLoss_s1+a.vohLoss_s1+a.charged_cm3,0);
 assert.equal(a.productNeutral_cm3,1e14);
 for(const s of ["N","P"]){
   const ref=clean["mu"+s];
   assert.equal(a["mu"+s],ref);
   assert.equal(a["active"+s],ref);
   assert.equal(a["wave"+s],ref);
   assert.ok(a["unitary"+s]<a["contact"+s]&&a["contact"+s]<ref);
 }
});

test("The exact three-state step has correct initial derivatives and a normalized stationary limit",()=>{
 const f=C.create(),start=f.step(0),last=f.step(1e6),steady=f({vo:1,voh:1});
 assert.equal(start.voMinus+start.vohMinus+start.vohPlus,0);
 near(last.voMinus,steady.voCharged_cm3);
 near(last.vohMinus,steady.negative_cm3-steady.voCharged_cm3);
 near(last.vohPlus,steady.positive_cm3);
 const c=C.defaults,theta=kB*300/q,t=1e-6,d=f.step(t);
 const p1d=1.04e19*Math.exp(-.28/theta),n1d=1e20/p1d,n1a=2.8e19*Math.exp(-.32/theta);
 near(d.vohPlus/(t*1e-9),1e-8*(n1d+c.p_cm3),1e-6);
 near(d.vohMinus/(t*1e-9),1e-8*(c.n_cm3+1e20/n1a),1e-6);
 for(const r of S.steps()){
   assert.ok(r.vohPlus>=0&&r.vohMinus>=0&&r.vohPlus+r.vohMinus<=1);
   assert.ok(r.voMinus>=0&&r.voMinus<=1&&r.vohSlow_ns>=r.vohFast_ns);
 }
});

test("Independent time integration confirms the donor and acceptor kinetics",()=>{
 const config={vohDonorN_cm2:4e-15,vohDonorP_cm2:7e-16,vohN_cm2:5e-16,vohP_cm2:2e-15};
 const f=C.create(config),theta=kB*300/q,n=C.defaults.n_cm3,p=C.defaults.p_cm3;
 const pd=1.04e19*Math.exp(-.28/theta),na=2.8e19*Math.exp(-.32/theta);
 const a=1e7*(config.vohDonorN_cm2*n+config.vohDonorP_cm2*pd);
 const b=1e7*(config.vohDonorN_cm2*1e20/pd+config.vohDonorP_cm2*p);
 const c=1e7*(config.vohN_cm2*n+config.vohP_cm2*1e20/na);
 const d=1e7*(config.vohN_cm2*na+config.vohP_cm2*p);
 let plus=0,minus=0;
 const dt=1e-12;
 for(let j=0;j<80000;j++){
   const empty=1-plus-minus;
   const midP=plus+.5*dt*(b*empty-a*plus),midM=minus+.5*dt*(c*empty-d*minus);
   plus+=dt*(b*(1-midP-midM)-a*midP);
   minus+=dt*(c*(1-midP-midM)-d*midM);
 }
 near(plus,f.step(80).vohPlus,1e-8);near(minus,f.step(80).vohMinus,1e-8);
});

test("Compact wave factors match all archived quadratures and expose extrapolation",()=>{
 const {gridS,lookup}=S.waves(),gridD=[1.2e13,1e14,1e15,3e15,1e16,3e16];
 let j=0;
 for(const nd of gridD)for(const s of gridS)for(const key of ["factorN","factorP"])for(const sign of [-1,1]){
   const expected=lookup[j++];
   for(const [i,N] of [1e10,1e12,1e13,1e14,1e15,1e16].entries()){
     const r=C.correction(s,nd,sign<0?N:0,sign<0?0:N);
     near(r[key],expected[i],2e-9);assert.equal(r.waveExtrapolated,false);
   }
 }
 assert.equal(C.create({n_cm3:1e13,p_cm3:1e9})({vo:1e14}).waveExtrapolated,true);
 assert.equal(C.create({n_cm3:1e18,p_cm3:1e18})({vo:1e14}).waveExtrapolated,true);
});

test("Off-grid mixtures and direct carrier-specific wave controls remain reproducible",()=>{
 const rows=S.validation(),local=S.local();
 replay(rows,read("centreWave42",1680));
 replay(local,read("centreLocal42",16));
 for(const r of rows){
   assert.ok(Math.abs(r.error_pct)<3.1);
   assert.ok(Math.abs(r.coarse_pct)<.12);
 }
 assert.ok(local.every(r=>Math.abs(r.error_ppm)<5));
});

test("Archived fixed-injection controls include opposite signs of changes in SRH and mobility",()=>{
 const rows=S.cases();
 replay(rows,read("centres42",9));
 replay(S.steps(),read("centreStep42",14));
 replay(S.spectra(),read("centreLevels42",6));
 replay(S.sensitivity(),read("centreSensitivity42",243));
 const ref=rows.find(r=>r.name==="VO"),mixed=rows.find(r=>r.name==="mixed");
 assert.ok(mixed.voLoss_s1+mixed.vohLoss_s1<ref.voLoss_s1);
 assert.ok(mixed.muN<ref.muN&&mixed.muP<ref.muP);
 const s=S.spectra()[0];
 assert.ok(s.maxVOHForCharge<s.maxVOHForLoss);
});

test("Independent screening midpoints bound the wave interpolation error",()=>{
 const rows=S.validation(true);
 replay(rows,read("centreMidpoint42",1260));
 assert.ok(rows.every(r=>Math.abs(r.error_pct)<4.0));
});

test("Direct radial integration checks the IGBT screen just outside the table",()=>{
 const rows=S.deviceControl();
 replay(rows,read("centreCheck42",14));
 for(const r of rows){
   assert.ok(r.screen_cm3<r.used_cm3);
   assert.ok(Math.abs(r.deltaError_ppm)<.016);
   assert.ok(Math.abs(r.error_ppm)<.018);
   if(r.state==="laser")assert.ok(r.delta_ppm>16);
 }
});

test("BPW34 inverse lifetime and the VOH-only counterfactual have different scales",()=>{
 const rows=S.lifetimes();
 replay(rows,read("centreLifetime42",4));
 const r=S.bpw34(),increment=rows.at(-1).deltaRate_s1;
 near(r.inverseSlope_s_cm2,2.74e7,.02);
 near(r.requiredEffective_cm2*5.07e9*1e7,increment);
 near(1/r.oneLevelHypotheticalP_cm2+1/8.11e-13,1/r.requiredEffective_cm2);
 assert.ok(r.reference_s1<r.apparent_s1&&r.apparent_s1<increment*.01);
});

test("Invalid densities, units and model controls cannot silently change the reference",()=>{
 for(const bad of [{n_cm3:NaN},{vohP_cm2:0},{vohDonor_eV:-.3},{muN:-1},{typo:1},null,[]])
   assert.throws(()=>C.create(bad));
 const f=C.create();
 for(const bad of [{vo:-1},{VO:1e15},{vo2:"1e14"},{voh:Infinity},null,[]])assert.throws(()=>f(bad));
 assert.throws(()=>f.step(-1));assert.throws(()=>f.step(NaN));
 const a=f({vo:1e15});
 f({voh:3e16});
 assert.deepEqual(f({vo:1e15}),a);
});
