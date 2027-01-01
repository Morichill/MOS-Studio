"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {design,member,linear,pair,transportFactor,relative,collect}=require("../tools/bulk40.cjs");
const {q,kB}=require("../src/physics.js");
function near(a,b,tol=1e-10){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),a+" vs "+b);
}

test("Momentum loss agrees with the inverse angular law in the Si flight operator",()=>{
 for(const b of [0,1e-10,.0009,.001,1,10,100]){
   const n=40000;
   let area=0;
   for(let j=0;j<n;j++){
     const u=(j+.5)/n;
     area+=2*u/(1+b*(1-u));
   }
   near(transportFactor(b),area/n,1e-8);
 }
 assert.equal(transportFactor(0),1);
 assert.throws(()=>transportFactor(-1));
});

test("The continuum mobility has the parabolic thermal limit and a phonon-only control",()=>{
 for(const hole of [0,1]){
   const spec={...design()[0],hole};
   const pure=linear({...spec,ion_cm3:0});
   near(pure.mu0,pure.muPhonon);
   near(pure.muIsotropic,pure.muPhonon);
   assert.equal(pure.equilibriumIon_ps,0);
   if(hole)near(pure.equilibrium_meV,1500*kB*spec.temperature/q,1e-9);
   const dilute=linear(spec),dense=linear({...spec,ion_cm3:1e18});
   assert.ok(pure.mu0>dilute.mu0&&dilute.mu0>dense.mu0&&dense.mu0>dense.muIsotropic);
   near(pure.equilibrium_meV,dense.equilibrium_meV);
   near(dense.equilibriumIon_ps/dilute.equilibriumIon_ps,10/3);
 }
});

test("Opposite fields cancel a constant offset and preserve the two charge signs",()=>{
 for(const hole of [0,1]){
   const spec={seed:7,field_kV_cm:2,hole,ion_cm3:1e18};
   const branch=sign=>({...spec,polarity:sign,vx_nm_ps:3+(hole?1:-1)*16*sign,vz_nm_ps:-7});
   assert.deepEqual(pair(branch(-1),branch(1)),{mu:800,even:3,transverse:0});
   assert.throws(()=>pair(branch(1),branch(-1)));
   assert.throws(()=>pair(branch(-1),{...branch(1),seed:8}));
   assert.throws(()=>pair(branch(-1),{...branch(1),field_kV_cm:1}));
 }
});

test("Paired homogeneous Monte Carlo recovers the exact zero-field background",()=>{
 const spec={...design()[0],field_kV_cm:0,particles:128,bin_meV:1,pre_ps:.1,window_ps:.4};
 const a=member(spec,2027,-1),b=member(spec,2027,1);
 assert.equal(a.vx_nm_ps,b.vx_nm_ps);
 assert.equal(a.vz_nm_ps,b.vz_nm_ps);
 assert.equal(a.energy_meV,b.energy_meV);
 assert.ok(a.impurity>0&&a.acoustic>0&&a.intervalley>0);
 assert.equal(member({...spec,ion_cm3:0},2027,1).impurity,0);
 assert.throws(()=>pair(a,b));
});

test("Both half-step studies preserve the design and reproduce all archived estimates",()=>{
 const raw=read("bulkMembers40",352),archive=read("bulk40",22);
 const recomputed=collect([...raw].reverse());
 assert.equal(recomputed.length,archive.length);
 for(const [j,row] of archive.entries()){
   assert.deepEqual(Object.keys(row),Object.keys(recomputed[j]));
   for(const [key,value] of Object.entries(row)){
     if(typeof value==="number")near(recomputed[j][key],value);
     else assert.equal(recomputed[j][key],value);
   }
   assert.equal(row.n,8);
   assert.ok(row.mu>0&&row.muHalf>0);
   assert.equal(row.upper,0);
   assert.ok(row.max_eV<4&&row.maxBalance_eV<1e-7);
   assert.ok(Math.abs(row.quadPct)<.1);
   if(row.ion_cm3===1e18)assert.ok(row.densityDelta+row.densityHalf<0);
   else near(row.densityHalf,0);
 }
 const data=raw.map(r=>({...r}));
 data[0].polarity=data[1].polarity;
 assert.throws(()=>collect(data));
 assert.throws(()=>collect(raw.slice(1)));
 for(const invalid of [{vx_nm_ps:null},{impurity:-1},{max_eV:4.1},{imbalance_eV:1}]){
   assert.throws(()=>collect([{...raw[0],...invalid},...raw.slice(1)]));
 }
});

test("Fieller bounds cannot be finite when the reference is indistinguishable from zero",()=>{
 assert.throws(()=>relative([1,2,3,4],[-1,1,-1,2]),/Reference/);
 assert.deepEqual(relative([0,0,0,0],[1,1,1,1]),{pct:0,low:0,high:0});
});

test("The field and concentration contrasts use the same eight independent seeds",()=>{
 const raw=read("bulkMembers40",352),table=read("bulk40",22);
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const half=a=>2.3646243*Math.sqrt(a.reduce((s,x)=>s+(x-mean(a))**2,0)/56);
 for(const hole of [0,1]){
   const select=r=>r.variant==="base"&&r.hole===hole;
   const bySeed=(ni,field)=>[...new Set(raw.map(r=>r.seed))].map(seed=>{
     const branches=raw.filter(r=>select(r)&&r.seed===seed&&r.ion_cm3===ni&&r.field_kV_cm===field);
     assert.equal(branches.length,2);
     return mean(branches.map(b=>(hole?1:-1)*100*b.vx_nm_ps/(b.polarity*field)));
   });
   const row=table.find(r=>select(r)&&r.ion_cm3===1e18&&r.field_kV_cm===.5);
   const x=bySeed(1e18,.5),a=bySeed(3e17,.5),b=bySeed(1e18,1);
   near(row.mu,mean(x));near(row.muHalf,half(x));
   near(row.densityDelta,mean(x)-mean(a));
   near(row.densityHalf,half(x.map((v,i)=>v-a[i])));
   near(row.shift,mean(x)-mean(b));
   near(row.shiftHalf,half(x.map((v,i)=>v-b[i])));
   for(const [name,base] of [["density",a],["shift",b]]){
     near(row[name+"Pct"],100*(mean(x)/mean(base)-1));
     for(const side of ["Low","High"]){
       const ratio=1+row[name+side+"Pct"]/100;
       const residual=x.map((v,i)=>v-ratio*base[i]);
       near(Math.abs(mean(residual)),half(residual));
     }
   }
 }
});
