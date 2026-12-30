"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser;
const R=require("../src/radiation.js"),Scan=require("../src/charge-scan.js");
const tables=require("../source/si-radiation.json");
const {localize}=require("../src/localization.js");
function near(a,b,tolerance=1e-10){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tolerance*Math.max(1e-20,Math.abs(b)),a+" vs "+b);
}
test("NIST reference knots, below and above the K edge",()=>{
 near(R.source("proton",10).range,.1665/.000233);
 near(R.source("alpha",5).LET,.6174);
 near(R.source("electron",1).range,.5386/.000233);
 near(R.source("photon",.01).muEn,32.89*.000233);
 near(R.source("photon",.0018389).mu,3192*.000233);
 near(R.source("photon",.0018389-1e-14).mu,309.2*.000233,1e-8);
});
test("Mass ranges invert and deposits telescope for all STAR rows",()=>{
 for(const species of ["electron","proton","alpha"]){
   const table=tables[species];
   for(let i=0;i<table.length;i++){
     const energy=table[i][0],beam=R.source(species,energy);
     if(i)near(beam.remaining(beam.range-table[i-1][4]/.000233),table[i-1][0]);
     const full=beam.deposit(0,2*beam.range);
     let ion=0,other=0;
     for(let j=0;j<20;j++){
       const part=beam.deposit(j*beam.range/16,beam.range/16);
       assert.ok(part.ion>=0&&part.other>=0);
       ion+=part.ion;other+=part.other;
     }
     near(ion,full.ion);near(other+ion,energy);
     assert.deepEqual(beam.deposit(beam.range,1),{ion:0,other:0});
   }
 }
});
test("Primary photons obey exponential attenuation and conserve removed energy",()=>{
 for(const [energy] of tables.photon){
   const beam=R.source("photon",energy);
   const length=beam.attenuationLength;
   const deposit=beam.deposit(0,length);
   near(beam.remaining(length),energy/Math.E);
   near(deposit.ion+deposit.other+beam.remaining(length),energy);
   assert.ok(deposit.ion>0&&deposit.other>=0);
 }
});
test("Unknown, nonfinite and out-of-table input rejected",()=>{
 for(const options of [{species:"ion"},{energy:0},{energy:Infinity},{energy:10001},{spread:0},
  {species:"photon",energy:30},{velocityE:NaN},{species:"__proto__"}]){
   assert.throws(()=>R.validate({...R.defaults,...options}));
 }
});
test("Ramo impulse response integrates to q per pair for arbitrary binning",()=>{
 const layers=[{x:0,laser:3,particle:0},{x:1.75,laser:0,particle:2},{x:2,laser:1,particle:0}];
 for(const bins of [3,20,161]){
   const a=R.ramo(layers,2,R.defaults,Infinity,bins);
   near(a.laser,4*L.q*1e15);near(a.particle,2*L.q*1e15);
   const b=R.ramo(layers,2,R.defaults,7,bins);
   assert.ok(b.laser<a.laser&&b.particle<a.particle);
   near(b.particle,b.trace.reduce((s,v)=>s+v.particle_mA*b.dt,0));
 }
});
test("Front and rear laser projection match transient MOS collection exactly",()=>{
 for(const source of ["front","back"]){
   const r=X.run({...L.preset("mos1550"),quality:1,source});
   const {summary:s,profile}=R.compare(r);
   near(s.laserFeed_fC,r.collection.feed*L.q*1e15,1e-8);
   near(s.linearPairs+s.twoPairs,r.generated,1e-8);
   near(s.silicon_um,r.p.depth-r.p.box*.001);
   assert.ok(s.energyError<1e-11);
   assert.equal(s.vacuumOrder,6);assert.equal(s.bandOrder,2);
   assert.equal(s.oxideOrder,6);
   near(profile.reduce((a,v)=>a+v.particle_pairs_um*v.dz_um,0),s.pairs);
   near(profile.reduce((a,v)=>a+v.laser_pairs_um*v.dz_um,0),r.generated,1e-8);
 }
});
test("An alpha stopping in the rear substrate has no SOI collection",()=>{
 const r=X.run({...L.preset("mos1550"),quality:1});
 const s=R.compare(r,{...R.defaults,species:"alpha",energy:5}).summary;
 assert.ok(s.generated_fC>200);
 assert.equal(s.byFeed,null);assert.equal(s.ramo_fC,0);assert.equal(s.exit_MeV,0);
});
test("Zero energy and reverse bias control remain finite",()=>{
 const r=X.run({...L.preset("mosVolume"),energy:0,vd:0,quality:1});
 const s=R.compare(r).summary;
 assert.equal(s.byGeneration,0);assert.equal(s.responsivity,null);
 assert.equal(s.terminal_fC,0);assert.equal(s.quantumYield,null);
});
test("Dose quantiles integrate partial rings and nonuniform z cells",()=>{
 const g={nr:2,nz:2,k:4,rmax:2e-6,R:[0,.5e-6,2e-6],Z:[0,1e-6,5e-6],dz:[1e-6,4e-6],z:[.5e-6,3e-6]};
 const s=localize(g,[3,1,3,1]);
 near(s.integral,Math.PI*7.5e-18);near(s.q10_um,.5);near(s.q90_um,4.5);near(s.center_um,2.5);
 assert.equal(localize(g,[0,0,0,0]).q50_um,null);
 assert.throws(()=>localize(g,[0,0,0,0],5));
});
test("CPU interval method matches direct aperture counting, including edges",async()=>{
 const r=X.run({...L.preset("mos1550"),quality:1,D:0});
 const input=Scan.sample(r,R.compare(r),R.defaults,2048);
 input.points.set([input.halfLength,input.halfWidth,-input.halfLength,-input.halfWidth]);
 const hits=Scan.cpuScan(input);
 const {offsets,halfWidth,halfLength,points}=input;
 for(let i=0;i<offsets.length;i++){
   for(let arm=0;arm<2;arm++){
     let expected=0;
     for(let j=2*arm;j<points.length;j+=4){
       if(Math.abs(Math.fround(points[j]+offsets[i]))<=halfLength&&Math.abs(points[j+1])<=halfWidth)expected++;
     }
     assert.equal(hits[2*i+arm],expected);
   }
 }
 const output=await Scan.scan(input,false);
 assert.equal(output.backend,"CPU");assert.equal(output.rows.length,257);
 near(output.rows[128].particle_fC,R.compare(r).summary.feed_fC,.002);
});
test("SiO2 dose is independent of Si fluence and agrees with Poisson flat-band shift",()=>{
 const p={...L.preset("mos1550"),oxidePos:.5,energy:0,damage:"off",quality:1,tail:20};
 const settings={...R.defaults,oxideDose:1000,retained:.05};
 const v=R.oxide(p,settings);
 near(v.oxidePairs_cm2,4.846e11,.001);
 near(v.trapped_cm2,v.oxidePairs_cm2*.05);
 assert.ok(v.oxideShift_mV<0);
 near(R.oxide({...p,oxidePos:1},settings).oxideShift_mV,0);
 const r=X.run({...p,deltaOx:v.trapped_cm2});
 near(X.summary(r).dVT_mV,v.oxideShift_mV,1e-5);
 const a=R.compare(r,settings).summary,b=R.compare(r,{...settings,fluence:1e10}).summary;
 near(a.trapped_cm2,b.trapped_cm2);near(a.meanIonDose_Gy*1e4,b.meanIonDose_Gy);
 assert.throws(()=>R.validate({...settings,retained:-.1}));
});
test("Equivalent laser LET reproduces the selected slab charge",()=>{
 const r=X.run({...L.preset("mos1550"),quality:1});
 const s=R.compare(r).summary;
 near(s.laserLET_MeV_cm2_mg*.233*s.depth_um*1e6/s.pairCost_eV*L.q*1e15,s.laserSlab_fC);
});
test("Free Gaussian photocathode needs calibration and respects the m-th power law",()=>{
 const p={...L.preset("mos1550"),quality:1};
 const r={p,b:L.beam(p)};
 const c={...R.defaults,referenceI:r.b.energy/(Math.PI/2*Math.sqrt(Math.PI/(4*Math.LN2))*
   (1.63e-6)**2*p.width*1e-12)*1e-13};
 const missing=R.emission(r,c,6,4.5);
 assert.equal(missing.emittedElectrons,null);near(missing.emissionMoment,1);
 c.referenceQE=1e-10;
 const single=R.emission(r,c,6,4.5);
 near(single.externalQE,c.referenceQE);
 function pair(t){
   const q={...p,pulse:"pair",energyB:p.energy,widthB:p.width,delayB:t};
   return R.emission({p:q,b:L.beam(q)},c,6,4.5);
 }
 near(pair(0).emitted_fC,single.emitted_fC*64);
 near(pair(5).emitted_fC,single.emitted_fC*2);
 near(pair(-.3).emitted_fC,pair(.3).emitted_fC);
 assert.equal(R.emission(r,{...c,referenceQE:.8},6,4.5).emissionLimit,"saturation");
 assert.equal(R.emission({...r,p:{...p,pulse:"rect"}},c,6,4.5).emissionLimit,"shape");
});
test("Conditional X-ray peak width is independent of slab thickness and includes read noise",()=>{
 const c={...R.defaults,species:"photon",energy:.0059,pairCost:3.752,fano:.119};
 const source=R.source("photon",c.energy);
 const a=R.photopeak(c,source,1),b=R.photopeak(c,source,40);
 assert.ok(a.interaction<b.interaction);
 near(a.FWHM_eV,b.FWHM_eV);near(a.FWHM_eV,120.86,.001);
 near(a.photopeakPairs*c.pairCost,5900);
 near(R.photopeak({...c,readNoise:5},source,40).sigma_e**2-b.sigma_e**2,25);
 assert.throws(()=>R.validate({...c,species:["photon"]}));
});
