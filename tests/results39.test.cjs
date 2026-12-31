"use strict";
const A=require("node:assert/strict");
const test=require("node:test");
const read=require("../tools/study-table.cjs");
const {limits,compare}=require("../tools/estimate39.cjs");
const {calculate}=require("../tools/tail39.cjs");
const {cases,sets,seeds}=require("../tools/cases38.cjs");
const near=(x,y,tol=1e-8)=>A.ok(Math.abs(x-y)<tol,x+" differs from "+y);
function checked(t){
 const seen=new Set();
 for(const r of t){
   const cfg=cases[r.name];
   A.ok(cfg);A.equal(cfg.emc.seed,r.seed);A.equal(r.seed,seeds[r.index]);
   A.ok(!seen.has(r.name));seen.add(r.name);
   A.equal(r.upper,0);
   A.ok(r.flights>0&&r.kinetic_eV<1e-3&&r.particles<1e-3&&r.kcl_mA<1e-6);
   if(r.kind==="tip")A.equal(cfg.emc.contactDonors_cm3,9e18);
   if(r.nx){
     const {device:p,emc:c}=cfg;
     A.equal(r.nx,p.nx+2*p.access);A.equal(r.nz,p.nz);
     A.equal(r.dt_fs,c.dt_fs);A.equal(r.weight,c.weight);
     A.equal(r.end_ps,19.8);A.ok(r.peak_ps<r.end_ps);
   }
 }
}
test("12 matched EMC seeds reproduce 90 interval decisions without raw checkpoints",()=>{
 const rows=read("members39",72),summary=read("precision39",90);
 checked(rows);
 A.deepEqual(limits(rows),summary);
 A.equal(rows.filter(r=>sets.precision.includes(r.name)).length,48);
 const two=summary.filter(r=>r.kind==="s1"&&r.base==="s2"&&r.n===12);
 A.equal(two.length,5);A.ok(two.every(r=>r.passes));
 const joint=summary.find(r=>r.kind==="joint"&&r.n===12&&r.metric==="peak_mA");
 A.equal(joint.passes,0);A.ok(joint.lowPct< -5&&joint.lowPct> -5.1);
 const mismatch=rows.map((r,i)=>i===0?{...r,seed:0}:r);
 A.throws(()=>limits(mismatch));
});
test("joint split refinement compares only matching seeds and full charge bins",()=>{
 const extra=read("jointMembers39",4),rows=read("members39",72).concat(extra);
 checked(rows);
 A.deepEqual(extra.map(x=>x.name),sets.splitMesh);
 A.deepEqual(["s1","s2","joint"].flatMap(k=>compare(rows,"splitMesh",k,4)),read("joint39",15));
});
test("contact experiment retains the same light and incoming flux at both high doping boundaries",()=>{
 const members=read("incidence39",36),rows=read("contacts39",18),ratios=read("slopes39",6);
 checked(members);
 const sample=(kind,g,d)=>rows.find(r=>r.gate_V===g&&r.drain_V===d&&r.kind===kind);
 for(const r of rows){
   const run=members.filter(t=>r.gate_V===t.gate_V&&r.drain_V===t.drain_V&&r.kind===t.kind);
   A.equal(run.length,2);
   near(r.dc_mA,(run[0].dc_mA+run[1].dc_mA)/2);
   A.ok(r.peak_mA<=.5*(run[0].peak_mA+run[1].peak_mA)+1e-8);
   near(r.read_fC,(run[0].read_fC+run[1].read_fC)/2);
   const v=sample("direct",r.gate_V,r.drain_V);
   near(r.pairs,v.pairs,1e-6);near(r.observed_mA,v.observed_mA);
   if(r.kind==="tip"){
     near(r.limit_mA,sample("nplus",r.gate_V,r.drain_V).limit_mA);
     A.ok(r.limit_mA>3*v.limit_mA);A.equal(r.outer_nm,25);
   }
 }
 for(const r of ratios){
   const get=d=>sample(r.kind,r.gate_V,d);
   near(r.model,get(1).peak_mA/get(.6).peak_mA);
   near(r.lab,get(1).observed_mA/get(.6).observed_mA);
   near(r.modelSlope,(get(1).peak_mA-get(.6).peak_mA)/.4);
 }
});
test("both charge axes, time offsets and pre-trigger baseline lead to the archived diagnostics",()=>{
 const {windows,diagnostics,offsets}=calculate();
 A.deepEqual(windows,read("decayTest39",14));A.deepEqual(diagnostics,read("late39",6));
 A.deepEqual(offsets,read("offset39",6));
 const gate=windows.filter(v=>v.gate_V===1);
 const find=(a,b)=>gate.find(r=>r.from_ps===a&&r.to_ps===b);
 A.ok(find(500,1000).min>find(1000,3000).max);
 A.ok(find(1000,3000).min>find(8000,10000).max);
 for(const r of diagnostics.filter(r=>r.gate_V===1)){
   A.ok(r.tauEffective_ns>34&&r.tauEffective_ns<36);
   A.ok(r.expectedRatio>.98&&r.observedRatio<.83);
 }
});
test("Fermi and classical contact tables use area-weighted incident flux at all surface elements",()=>{
 const supply=read("supply39",45),faces=read("faces39",216);
 for(const r of supply){
   near(r.deltaPct,100*(r.fd_mA/r.mb_mA-1));
   A.ok(r.fd_mA>r.mb_mA);
   if(r.temperature_K!==300)continue;
   for(const port of ["S","D"]){
     const t=faces.filter(v=>v.donors_cm3===r.donors_cm3&&v.port===port&&v.carrier==="n");
     for(const k of ["mb_mA","fd_mA"])near(t.reduce((sum,v)=>sum+v[k],0),r[k]);
     near(t.reduce((sum,v)=>sum+v.area_um2,0),.48);
   }
 }
});

test("paired factorial design separates mesh and packet weight without changing the field step",()=>{
 const axes=read("axesMembers39",8),joint=read("jointMembers39",4);
 const base=read("members39",72).filter(r=>r.kind==="s1"&&r.index<4);
 const all=[...base,...joint,...axes];
 checked(all);
 A.equal(all.length,16);
 for(const seed of seeds.slice(0,4)){
   const block=all.filter(r=>r.seed===seed);
   A.equal(block.length,4);
   A.ok(block.every(r=>r.dt_fs===1&&r.integrator==="split"&&r.groups===3));
   A.deepEqual(block.map(r=>[r.nx,r.nz,r.weight].join("/")).sort(),
     ["22/14/3","22/14/6","35/20/3","35/20/6"]);
 }
 const {factorial}=require("../tools/paper39.cjs");
 const {contrasts,interaction}=factorial(all);
 A.deepEqual(contrasts,read("axes39",20));
 A.deepEqual(interaction,read("interaction39",5));
 for(const item of interaction){
    near(item.mesh+item.weight,item.net);
    const get=kind=>all.filter(t=>t.kind===kind).reduce((s,t)=>s+t[item.metric]/4,0);
    near(item.interaction,get("splitMesh")-get("spatial")-get("weight")+get("s1"));
 }
 A.throws(()=>factorial(all.slice(1)));
});
