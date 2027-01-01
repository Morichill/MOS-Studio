"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const {create,arora,neutralLimit}=require("../src/transport41.js");
const {q,kB,e0,h}=require("../src/physics.js");
const V=require("../src/valleys.js");
const {linear,transportFactor}=require("../tools/bulk40.cjs");
const study=require("../tools/transport41.cjs");
const read=require("../tools/study-table.cjs");
const tab=create();

function near(a,b,tol=1e-10,floor=0){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(floor,Math.abs(b)),a+" vs "+b);
}
function replay(rows,archive){
 assert.equal(rows.length,archive.length);
 for(const [i,row] of rows.entries()){
   assert.deepEqual(Object.keys(row),Object.keys(archive[i]));
   for(const [key,value] of Object.entries(row)){
     if(typeof value==="number")near(value,archive[i][key],key.endsWith("_ppm")?2e-8:2e-10,1e-4);
     else assert.equal(value,archive[i][key]);
   }
 }
}

test("Unscaled first harmonic reproduces the previous independent midpoint integration",()=>{
 const raw=create({lattice:"raw",screenBins:0});
 for(const [screen_cm3,ion_cm3] of [[2.0012e16,1.0012e16],[1e18,3e17],[1e18,1e18]]){
   const r=raw.mobility(screen_cm3,0,ion_cm3);
   for(const hole of [0,1]){
     const reference=linear({hole,temperature:300,screen_cm3,ion_cm3,holeRate:1},16384);
     near(hole?r.muP:r.muN,reference.mu0,2e-5);
     near(hole?raw.muRawP:raw.muRawN,reference.muPhonon,2e-5);
   }
 }
});

test("Arora fixes only the lattice limit, independently of Debye screening",()=>{
 near(arora(300,1.26e17).muN,88+1252/2);
 near(arora(300,2.35e17).muP,54.3+407/2);
 for(const temperature_K of [250,300,400,500]){
   const kernel=create({temperature_K}),pure=arora(temperature_K,0);
   for(const n of [0,1e12,1e17,1e22]){
     const a=kernel.mobility(n,n,0);
     near(a.muN,pure.muN);near(a.muP,pure.muP);
     near(kernel.muRawN/a.muN,kernel.phononScaleN);
     near(kernel.muRawP/a.muP,kernel.phononScaleP);
   }
   assert.notEqual(kernel.mobility(1e17,0,1e17).muN,arora(temperature_K,1e17).muN);
 }
});

test("Defect scattering, background and mobile screening are independent arguments",()=>{
 const n=1.0012e16,p=1e16,background=1.2e13,addition=1e16;
 const a=tab.mobility(n,p,background+addition),b=tab.mobility(n,p,background);
 const c=tab.mobility(n+p,0,background),d=tab.mobility(n+p,2*p,background);
 assert.deepEqual(c,b);
 for(const key of ["muN","muP"])assert.ok(a[key]<b[key]&&b[key]<d[key]);
 const gain=tab.ratios(n,p,background+addition,background);
 const loss=tab.ratios(n,p,background,background+addition);
 near(gain.ratioN*loss.ratioN,1);near(gain.ratioP*loss.ratioP,1);
 assert.deepEqual(tab.ratios(n,p,background,background),{ratioN:1,ratioP:1});
 assert.deepEqual(tab.excessInverse(n,p,background,0),{invN:0,invP:0});
 const extra=tab.excessInverse(n,p,background,addition);
 near(extra.invN,1/a.muN-1/b.muN);
 near(extra.invP,1/a.muP-1/b.muP);
 // 1 cm^-3 is below numerical resolution when added to 1e18.
 const tiny=tab.excessInverse(n,p,1e18,1),more=tab.excessInverse(n,p,1e18,2);
 for(const name of ["invN","invP"]){
   assert.ok(tiny[name]>0);
   near(more[name],2*tiny[name]);
 }
});

test("Screening floor, MB validity and Born diagnostics remain visible",()=>{
 const a=tab.mobility(0,0,1e14),b=tab.mobility(1e12,0,1e14);
 assert.equal(a.screenClamped,true);assert.equal(b.screenClamped,false);
 assert.equal(a.muN,b.muN);assert.equal(a.muP,b.muP);
 assert.equal(tab.diagnostics(0,0).debyePopulation,0);
 const d=tab.diagnostics(1.2e13,1e16),f=tab.diagnostics(1.2e15,1e18);
 near(d.debye_nm/f.debye_nm,10);near(d.debyePopulation/f.debyePopulation,10);
 near(d.bornHH/d.bornLH,.49/.16);
 assert.ok(d.bornN>1&&d.debyePopulation>1&&f.debyePopulation<1);
 assert.ok(tab.Nc_cm3>2.8e19&&tab.Nc_cm3<2.9e19&&tab.Nv_cm3>1e19&&tab.Nv_cm3<1.1e19);
 assert.equal(d.degenerate,false);
 assert.equal(tab.mobility(3e18,0,1e18).degenerate,true);
 assert.equal(tab.mobility(0,2e18,1e18).degenerate,true);
});

test("Two-body drag equals a direct SI integral of the screened cross section",()=>{
 const n=1.004e16,p=1e16,T=300,eps=11.7*e0,hbar=h/(2*Math.PI);
 const a=tab.dragSum(n,p,4e13);
 const mn=3/(1/.916+2/.19),mp=(.49**1.5+.16**1.5)/(.49**.5+.16**.5);
 const mr=9.1093837015e-31*mn*mp/(mn+mp);
 const ks2=q*q*(n+p)*1e6/(eps*kB*T);
 let sum=0;
 const du=.0005;
 for(let i=0;i<14000;i++){
   const u=du*(i+.5),g=u*Math.sqrt(2*kB*T/mr);
   const b=4*(mr*g/hbar)**2/ks2;
   const cross=q**4*(Math.log1p(b)-b/(1+b))/(8*Math.PI*eps**2*mr**2*g**4);
   sum+=4/Math.sqrt(Math.PI)*u*u*Math.exp(-u*u)*du*g**3*cross;
 }
 near(a.friction_kg_m3_s,mr*mr*sum/(3*kB*T),1e-8);
 assert.ok(a.withDragSum>0&&a.withDragSum<a.muN+a.muP);
 near(a.factor,1/(1+a.friction_kg_m3_s*(a.muN*p+a.muP*n)*100/q));
 const none=tab.dragSum(0,0,4e13);
 assert.equal(none.factor,1);
});

test("Invalid transport data are rejected before tabulation",()=>{
 for(const bad of [null,[],{temperature:300},{temperature_K:NaN},{temperature_K:501},
   {temperature_K:249},{order:5.5},{order:50},{screenBins:2},{lattice:"unknown"}])
   assert.throws(()=>create(bad));
 for(const bad of [-1,1e23,"0",NaN,Infinity]){
   assert.throws(()=>tab.mobility(bad,0,0));
   assert.throws(()=>tab.mobility(0,bad,0));
   assert.throws(()=>tab.mobility(0,0,bad));
   assert.throws(()=>tab.excessInverse(0,0,0,bad));
   assert.throws(()=>tab.ratios(0,0,0,bad));
   assert.throws(()=>arora(300,bad));
 }
});

test("Empirical controls retain the original majority densities and independent mobility sums",()=>{
 const measurements=read("transportNIST41",34);
 replay(study.nist(),measurements);
 assert.equal(measurements.filter(r=>r.table===1).length,20);
 for(const r of measurements){
   assert.ok(r.dopant_cm3>=r.carrier_cm3);
   // Product of three separately averaged quantities is not exactly one.
   near(q*r.rhoOhmCm*r.carrier_cm3*r.measured,1,.02);
 }
 replay(study.temperatures(),read("transportTemperature41",12));
 const injection=read("transportInjection41",24);
 replay(study.injection(),injection);
 for(const r of injection){
   assert.equal(r.screen_cm3,r.donor_cm3+2*r.excess_cm3);
   assert.ok(r.withDrag<r.kinetic);
   assert.equal(r.fitRange,+([3e15,1e16,2e16].includes(r.excess_cm3)));
 }
});

test("Archived examples separate passivation at fixed n,p from increased screening",()=>{
 const data=read("transport41",160);
 replay(study.scenarios(),data);
 for(const r of data){
   assert.equal(r.n_cm3-r.p_cm3,r.background_cm3);
   for(const s of ["N","P"]){
     const gain=r["gain"+s+"_pct"],more=r["screenOnly"+s+"_pct"];
     assert.ok(gain>0&&more>=0);
     if(!r.p_cm3)assert.equal(more,0);
     near((1+gain/100)*(1+more/100),1+r["mixed"+s+"_pct"]/100);
   }
 }
});

test("Tabulation and energy quadrature agree with unbinned order-48 controls",()=>{
 const rows=study.convergence(),archive=read("transportConvergence41",24);
 for(const [i,row] of rows.entries()){
   const a=archive[i];
   for(const key of ["temperature","order","screenBins","cases"])assert.equal(row[key],a[key]);
   assert.equal(row.cases,582);
   for(const name of ["muN","muP","invN","invP"])near(row[name],a[name],1e-11,1);
   if(row.order===12&&row.screenBins===24){
     assert.ok(Math.max(row.muN,row.muP)<1e-7);
     assert.ok(Math.max(row.invN,row.invP)<2e-6);
   }
 }
});

test("Paired finite-field rerun is deterministic and samples the transport kernel",()=>{
 const spec={...study.designs()[0],particles:128,pre_ps:.1,window_ps:.4,bin_meV:1};
 const a=study.simulate(spec,2027,1);
 assert.deepEqual(a,study.simulate(spec,2027,1));
 const empty=study.simulate({...spec,ion_cm3:0},2027,-1);
 assert.ok(a.impurity>0&&a.acoustic>0&&a.intervalley>0);
 assert.equal(empty.impurity,0);
 assert.throws(()=>study.simulate(spec,2027,0));
});

test("All independent ensemble members reproduce the paired finite-field comparison",()=>{
 const data=read("transportMembers41",288);
 const rows=study.collect([...data].reverse());
 replay(rows,read("transportMC41",8));
 for(const row of rows){
   assert.equal(row.n,12);
   assert.ok(row.mcBefore>0&&row.mcAfter>0&&row.kineticGain_pct>0);
   assert.ok(row.gainLow_pct<=row.gain_pct&&row.gain_pct<=row.gainHigh_pct);
   assert.equal(row.extrapolated,+!row.field_kV_cm);
 }
 assert.throws(()=>study.collect(data.slice(1)));
 for(const patch of [{upper:1},{imbalance_eV:1e-5},{polarity:1},{phononScale:0},{seed:-1}]){
   const broken=[{...data[0],...patch},...data.slice(1)];
   assert.throws(()=>study.collect(broken));
 }
});

test("Numerov gives zero for free motion and the Born limit at weak coupling",()=>{
 for(const range of [.4,1,2.5,10]){
   const run=c=>study.phaseIntegral(range,c,{step:.025});
   assert.ok(run(0)<1e-13);
   const small=.005,x=4*range*range;
   const born=small*small/8*(Math.log1p(x)-x/(1+x));
   near((run(small)+run(-small))/2,born,4e-6);
 }
 assert.throws(()=>study.phaseIntegral(0,1));
 assert.throws(()=>study.phaseIntegral(2,1,{step:0}));
});

test("All partial-wave energies match the independent Born cross section",()=>{
 const members=read("transportWaves41",3456);
 for(const row of members){
   const b=V.bands[row.band],E=kB*300/q*row.energy_kT;
   const ion=V.impurity(b,E,300,row.screen_cm3);
   near(row.speed_m_s*row.born_nm2*1e-6,ion.perUnit*transportFactor(ion.ratio),1e-11);
 }
 const {rows,local}=study.waveMobility([...members].reverse());
 replay(rows,read("transportNonBorn41",108));
 replay(local,read("transportDevice41",8));
 for(const r of rows.filter(r=>r.steps===192)){
   const coarse=rows.find(a=>a.steps===96&&a.hole===r.hole&&a.screen_cm3===r.screen_cm3&&
     a.added_cm3===r.added_cm3&&a.positive===r.positive);
   assert.ok(Math.abs(coarse.waveGain_pct-r.waveGain_pct)<.004);
   near(r.bornGain_pct,r.analyticGain_pct,.002);
   assert.ok(r.waveGain_pct>0);
 }
 for(const r of local.filter(r=>r.steps===192)){
   const coarse=local.find(a=>a.steps===96&&a.hole===r.hole&&a.born===r.born);
   assert.ok(Math.abs(coarse.gain_ppm-r.gain_ppm)<.005);
   if(r.born)near(r.gain_ppm,r.analyticGain_ppm,.001);
   else assert.ok(r.gain_ppm<r.analyticGain_ppm);
 }
 assert.throws(()=>study.waveMobility(members.slice(1)));
});

test("Independent radial, angular and cutoff refinements preserve physical cross sections",()=>{
 const archive=read("transportAngular41",144);
 for(let i=0;i<archive.length;i+=4){
   const [base,half,far,tail]=archive.slice(i,i+4);
   for(const k of ["repel_nm2","attract_nm2"]){
     near(base[k],half[k],3e-6);near(half[k],far[k],1e-7);near(far[k],tail[k],5e-8);
   }
   if(base.energy_kT===1&&base.screen_cm3===2.0012e16){
     const r=study.crossSection(base.band,1,base.screen_cm3);
     near(r.attract_nm2,base.attract_nm2,2e-9);
     near(r.repel_nm2,base.repel_nm2,2e-9);
   }
 }
});

test("Neutral mobilities obey inverse density and the elastic s-wave limit",()=>{
 const models=[{model:"erginsoy"},{model:"unitary"},{model:"contact",length_nm:.25}];
 for(const options of models){
   const a=neutralLimit(100,1e14,options),b=neutralLimit(100,2e14,options);
   near(a.muN,2*b.muN);near(a.muP,2*b.muP);
   assert.deepEqual(tab.neutralInverse(1e14,1e14,1e12,0,options),{invN:0,invP:0});
 }
 const evaluate=o=>tab.neutralInverse(1e15,1e15,1.2e13,1e14,o);
 const unitary=evaluate(models[1]),contact=evaluate(models[2]);
 const resolved=evaluate({model:"contact",lengthN_nm:.25,lengthP_nm:.25});
 assert.deepEqual(resolved,contact);
 for(const k of ["invN","invP"]){
   assert.ok(unitary[k]>contact[k]&&contact[k]>0);
   near(evaluate({model:"contact",length_nm:1e5})[k],unitary[k],2e-7);
 }
 for(const invalid of [{},{model:"contact"},{model:"erginsoy",length_nm:.2},
   {model:"contact",length_nm:0},{model:"contact",lengthN_nm:.2},{model:"other"}])
   assert.throws(()=>evaluate(invalid));
 assert.throws(()=>neutralLimit(10,1e14,models[0]));
 assert.throws(()=>neutralLimit(300,0,models[1]));
});

test("Vacancy proxy is anchored once at 100 K and used independently at 300 K",()=>{
 const {rows,contact}=study.referenceVacancy();
 replay(rows,read("transportLu41",11));
 const anchor=rows.find(r=>r.temperature===100);
 near(anchor.contactN,anchor.luN);near(anchor.contactP,anchor.luP);
 assert.ok(anchor.luN>200*anchor.erginsoyN&&anchor.luP>40*anchor.erginsoyP);
 assert.ok(rows.every(r=>Math.abs(r.contactErrorN_pct)<2.5&&Math.abs(r.contactErrorP_pct)<4.2));
 const data=study.neutralDevice(contact);
 replay(data,read("transportNeutral41",6));
 const ceiling=data.find(d=>d.name==="unitary");
 for(const row of data){
   for(const s of ["N","P"]){
     const gain=row["gain"+s+"_ppm"],bound=row["bound"+s+"_ppm"];
     assert.ok(gain>0&&gain<=bound);
     if(row.name!=="erginsoy")assert.ok(bound<=ceiling["bound"+s+"_ppm"]);
   }
 }
});
