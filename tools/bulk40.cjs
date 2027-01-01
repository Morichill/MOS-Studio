"use strict";
// Weak-field Si. Reuse the production flight operator without a MOS gate,
// contact injection, carrier heating source, or a spatial field solver.
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
const {Worker,isMainThread,parentPort,workerData}=require("node:worker_threads");
const {uniform}=require("./free38.cjs");
const V=require("../src/valleys.js"),{controls}=require("../src/emc.js");
const {seeds,critical}=require("../src/replicas.js");
const {kB,q}=require("../src/physics.js"),{csv}=require("../src/experiment.js");
const read=require("./study-table.cjs");
const keys=seeds.slice(0,8),lowDensity=3e17,highDensity=1e18;
const setup={temperature:300,screen_cm3:1e18,particles:1536,pre_ps:2,window_ps:6};
function design(){
 const list=[];
 for(const variant of ["base","time","energy","hole4"]){
   for(const hole of variant==="hole4"?[1]:[0,1]){
     for(const field_kV_cm of variant==="base"?[.5,1,2]:[1]){
       for(const ion_cm3 of [lowDensity,highDensity]){
         list.push({variant,hole,ion_cm3,field_kV_cm,...setup,dt_fs:variant==="time"?1:2,
           bin_meV:variant==="energy"?.125:.25,holeRate:variant==="hole4"?4:1});
       }
     }
   }
 }
 return list;
}
function member(spec,seed,polarity){
 const {hole,field_kV_cm,ion_cm3,temperature,particles,pre_ps,window_ps,dt_fs,screen_cm3,bin_meV,holeRate}=spec;
 assert.ok(polarity===1||polarity===-1);
 const r=uniform({hole:!!hole,field_kV_cm:polarity*field_kV_cm,ion_cm3,temperature,
   particles,pre_ps,window_ps,dt_fs,seed,override:{screen_cm3,bin_meV,holeRate}});
 assert.ok(r.valid&&Math.abs(r.imbalance_eV)<1e-7,"Invalid homogeneous flight");
 const {vx_nm_ps,vz_nm_ps,energy_meV,acoustic,intervalley,optical,impurity,
   heat_eV,imbalance_eV,max_eV,upper}=r;
 return {...spec,seed,polarity,vx_nm_ps,vz_nm_ps,energy_meV,acoustic,intervalley,optical,impurity,
   heat_eV,imbalance_eV,max_eV,upper};
}

// Average of 1-cos(chi) for the actual screened scattering law in
// flight.js, in the coordinates of the scaled constant-energy surface.
function transportFactor(b){
 if(!(Number.isFinite(b)&&b>=0))throw Error("Invalid screening ratio");
 if(b<1e-3)return 1+b*(-1/3+b*(1/6-b/10));
 return 2*((1+b)*Math.log1p(b)-b)/(b*b);
}

// Linearised Boltzmann equation projected onto its first angular harmonic.
// Phonon events erase the incoming direction. Elastic ionised scatterers
// leave a forward component. Use continuous rates, without table rounding.
function linear(spec,steps=8192){
 const {hole,temperature:T,screen_cm3,ion_cm3,holeRate}=spec;
 assert.ok(Number.isInteger(steps)&&steps>0&&T>0&&screen_cm3>0&&ion_cm3>=0);
 const theta=kB*T/q,du=Math.sqrt(40)/steps;
 let weight=0,thermal=0,events=0,drift=0,total=0,phonon=0;
 for(const b of V.bands.filter(b=>b.hole===!!hole)){
   const channels=V.mechanisms(b.id,T,{...controls,holeRate});
   for(let j=0;j<steps;j++){
     // E = theta*u² removes the low-energy square-root singularity.
     const u=(j+.5)*du,e=theta*u*u;
     const w=2*theta*du*u*V.dos(b,e)*Math.exp(-u*u);
     const vx2=b.vx**2*V.gamma(e,b.alpha)/(3*(1+2*b.alpha*e)**2);
     let ph=0;
     for(const c of channels)ph+=c.perDOS*V.dos(V.bands[c.target],e+c.delta);
     const ion=V.impurity(b,e,T,screen_cm3);
     const ni=ion.perUnit*ion_cm3*1e-18*controls.impurities;
     weight+=w;thermal+=w*e;events+=w*ni;
     drift+=w*vx2/(ph+ni*transportFactor(ion.ratio));
     total+=w*vx2/(ph+ni);
     phonon+=w*vx2/ph;
   }
 }
 // 1 nm²/ps = 0.01 cm².
 const scale=.01/(weight*theta);
 return {mu0:drift*scale,muIsotropic:total*scale,muPhonon:phonon*scale,
   equilibrium_meV:1e3*thermal/weight,equilibriumIon_ps:events/weight};
}

const mean=v=>v.reduce((sum,x)=>sum+x,0)/v.length;
function stats(values){
 const n=values.length,avg=mean(values);
 const sd=Math.sqrt(values.reduce((sum,x)=>sum+(x-avg)**2,0)/(n-1));
 return {avg,sd,half:critical[n]*sd/Math.sqrt(n)};
}

// Fieller interval for the percentage change mean(delta)/mean(base).
// Use the paired covariance, not an apparently exact reference value.
function relative(delta,base){
 const n=base.length,d=mean(delta),b=mean(base);
 assert.ok(delta.length===n&&critical[n]>0&&b>0);
 const scale=critical[n]**2/(n*(n-1));
 let A=b*b,B=b*d,C=d*d;
 for(let i=0;i<n;i++){
   const x=base[i]-b,y=delta[i]-d;
   A-=scale*x*x;B-=scale*x*y;C-=scale*y*y;
 }
 assert.ok(A>0,"Reference is not separated from zero");
 const root=Math.sqrt(Math.max(0,B*B-A*C));
 return {pct:100*d/b,low:100*(B-root)/A,high:100*(B+root)/A};
}

// Both polarities start with exactly the same random ensemble. Subsequent
// collision times may differ. The independent sampling unit is the seed.
function pair(negative,positive){
 const {field_kV_cm:E,hole}=positive;
 assert.ok(E>0&&positive.polarity===1&&negative.polarity===-1);
 assert.equal(positive.seed,negative.seed);
 assert.equal(positive.field_kV_cm,negative.field_kV_cm);
 assert.equal(positive.hole,negative.hole);
 assert.equal(positive.ion_cm3,negative.ion_cm3);
 const sign=hole?1:-1; // 1 nm/ps = 10^5 cm/s
 return {mu:sign*50*(positive.vx_nm_ps-negative.vx_nm_ps)/E,
   even:.5*(positive.vx_nm_ps+negative.vx_nm_ps),
   transverse:.5*(positive.vz_nm_ps-negative.vz_nm_ps)};
}

function collect(members){
 const cases=design(),cache=new Map();
 assert.equal(members.length,cases.length*keys.length*2);
 for(const r of members){
   for(const k of ["vx_nm_ps","vz_nm_ps","energy_meV","heat_eV","imbalance_eV","max_eV"])
     assert.ok(Number.isFinite(r[k]),"Invalid field member: "+k);
   for(const k of ["acoustic","intervalley","optical","impurity"])
     assert.ok(Number.isSafeInteger(r[k])&&r[k]>=0,"Invalid collision count: "+k);
   assert.ok(r.max_eV<=4&&r.max_eV>=0&&r.energy_meV>=0&&r.upper===0&&
     Math.abs(r.imbalance_eV)<1e-7,"Invalid homogeneous flight");
 }
 const groups=cases.map(spec=>{
   const rows=members.filter(r=>Object.keys(spec).every(k=>r[k]===spec[k]));
   assert.equal(rows.length,2*keys.length);
   const samples=keys.map(seed=>{
     const both=rows.filter(r=>r.seed===seed).sort((a,b)=>a.polarity-b.polarity);
     assert.equal(both.length,2,"Missing polarity pair");
     return pair(...both);
   });
   return {spec,rows,samples,values:samples.map(r=>r.mu)};
 });
 return groups.map(({spec,rows,samples,values})=>{
   const {hole,ion_cm3,field_kV_cm,variant,particles,pre_ps,window_ps}=spec;
   const id=[hole,ion_cm3,spec.temperature,spec.screen_cm3,spec.holeRate].join("/");
   if(!cache.has(id)){
     const ref=linear(spec),coarse=linear(spec,4096);
     // Counterfactual only: tie the screening density to the number
     // of ionised centres. The actual MC always keeps it fixed.
     const matched=spec.screen_cm3===ion_cm3?ref:linear({...spec,screen_cm3:ion_cm3});
     cache.set(id,{...ref,quadPct:100*(coarse.mu0/ref.mu0-1),muScreenNi:matched.mu0});
   }
   const ref=cache.get(id),mu=stats(values);
   function contrast(name,density,field){
     const base=groups.find(({spec:s})=>s.hole===hole&&s.ion_cm3===density&&
       s.field_kV_cm===field&&s.variant===name).values;
     const delta=values.map((v,i)=>v-base[i]);
     return {...stats(delta),...relative(delta,base)};
   }
   const density=contrast(variant,lowDensity,field_kV_cm);
   const shift=contrast("base",ion_cm3,1);
   const even=stats(samples.map(r=>r.even)),z=stats(samples.map(r=>r.transverse));
   return {...spec,n:keys.length,mu:mu.avg,muSD:mu.sd,muHalf:mu.half,...ref,
     linearErrorPct:100*(mu.avg/ref.mu0-1),densityDelta:density.avg,densityHalf:density.half,
     shift:shift.avg,shiftHalf:shift.half,even_nm_ps:even.avg,evenHalf_nm_ps:even.half,
     oddZ_nm_ps:z.avg,oddZHalf_nm_ps:z.half,energy_meV:mean(rows.map(r=>r.energy_meV)),
     ionRate_ps:mean(rows.map(r=>r.impurity))/(particles*(pre_ps+window_ps)),
     max_eV:Math.max(...rows.map(r=>r.max_eV)),maxBalance_eV:Math.max(...rows.map(r=>Math.abs(r.imbalance_eV))),
     upper:rows.reduce((s,r)=>s+r.upper,0),
     densityPct:density.pct,densityLowPct:density.low,densityHighPct:density.high,
     shiftPct:shift.pct,shiftLowPct:shift.low,shiftHighPct:shift.high};
 });
}
function write(name,rows){
 for(const r of rows)for(const v of Object.values(r)){
   assert.ok(typeof v==="string"||Number.isFinite(v),"Invalid value in "+name);
 }
 fs.writeFileSync(path.resolve(__dirname,"../data/"+name+".csv"),csv(rows)+"\r\n");
}
// Alternate consecutive seed pairs between two workers. Ordering of
// results is controlled by the seed index, never by wall-clock time.
function runMembers(){
 const cases=design();
 const jobs=[0,1].map(parity=>new Promise((resolve,reject)=>{
   const w=new Worker(__filename,{workerData:{parity}});
   const rows=[];
   w.on("message",batch=>{
     rows.push(batch);
     if(!parity)console.log("Processed even-indexed seeds",rows.length,"/",cases.length);
   });
   w.once("error",reject);
   w.once("exit",status=>{
     if(status||rows.length!==cases.length)reject(Error("Incomplete bulk study"));
     else resolve(rows);
   });
 }));
 return Promise.all(jobs).then(parts=>cases.flatMap((_,i)=>
   keys.flatMap((seed,j)=>parts[j%2][i].filter(r=>r.seed===seed))));
}

if(!isMainThread&&require.main===module){
 for(const spec of design()){
   const batch=[];
   for(let j=workerData.parity;j<keys.length;j+=2){
     for(const sign of [-1,1])batch.push(member(spec,keys[j],sign));
   }
   parentPort.postMessage(batch);
 }
}else if(require.main===module){
 async function main(){
   if(process.argv.length>3||process.argv.length===3&&process.argv[2]!=="--members")
     throw Error("Use node tools/bulk40.cjs [--members]");
   const solve=process.argv[2]==="--members";
   const members=solve?await runMembers():read("bulkMembers40");
   const rows=collect(members);
   if(solve)write("bulkMembers40",members);
   write("bulk40",rows);
   console.log("Collected",members.length,"field branches in",rows.length,"cases");
 }
 main().catch(error=>{console.error(error);process.exitCode=1});
}
module.exports={setup,design,member,transportFactor,linear,pair,relative,collect};
