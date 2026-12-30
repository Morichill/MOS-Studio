"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {series,validate}=require("../tools/march.cjs");
const {compare,pairs,records,norm,norms,linearError}=require("../tools/wang-analysis.cjs");
const {energyDependent,spatial}=require("../tools/memory33.cjs");
const rows=read("march33",Object.keys(series).length);
const runs=Object.fromEntries(rows.map(r=>[r.name,r]));
function close(a,b,t=1e-8){
 assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<t,`${a} vs ${b}`);
}
test("All completed runs have matching metadata, peak, axis and optical budget",()=>{
 const profiles=read("march33-axis",rows.reduce((s,v)=>s+v.nz,0));
 assert.deepEqual(Object.keys(runs),Object.keys(series));
 for(const {name,...v} of rows){
   const profile=profiles.filter(r=>r.name===name);
   for(const k of ["wide","vector","bidirectional","selfConsistent"])v[k]=Boolean(v[k]);
   validate({name,summary:v,profile},name);
   const exit=v.transmitted_nJ+v.radial_nJ+v.absorbed_nJ+.001*((v.reflected_pJ||0)+(v.stored_pJ||0));
   close(exit/v.entered_nJ,1,1e-6);
   close(profile.reduce((s,r)=>s+r.dz_um,0),v.end);
   assert.ok(profile.every(r=>r.onAxis_K<=r.T_K+1e-8));
   if(!v.bidirectional)assert.deepEqual([v.reflected_pJ,v.stored_pJ],[null,null]);
 }
});
test("Separate spatial, temporal, window and simultaneous checks for the closed solution",()=>{
 const comparisons=read("march33-errors",pairs.length);
 for(const [i,[a,b]] of pairs.entries())assert.deepEqual(compare(runs[a],runs[b]),comparisons[i]);
 const joint=comparisons.find(v=>v.fine==="closedJoint");
 assert.equal(joint.pass,1);assert.equal(joint.finePass,1);
 for(const r of comparisons.filter(r=>r.coarse==="closed"))assert.equal(r.pass,1);
 assert.ok(runs.short.edgeRatio>.99&&runs.base.edgeRatio<.01);
 assert.equal(comparisons.find(v=>v.fine==="impactFine").finePass,0);
 assert.ok(runs.closedJoint.Hratio<1&&runs.closedJoint.Vmax_um3===0);
});
test("Profile norms use actual cell lengths and stop at the nearer port",()=>{
 const a=[{z_um:1,dz_um:2,x:303}],b=[{z_um:.5,dz_um:1,x:302},{z_um:2,dz_um:2,x:304}];
 const v=norm(a,b,"x",300);
 close(v.length_um,2);close(v.L1,1/3);close(v.L2,Math.sqrt(.1));close(v.Linf,.25);
 const linear=z_um=>({z_um,x:300+2*z_um});
 const u=[.3,1.3,2.3].map(linear),w=[.2,.7,1.2,1.7,2.2].map(linear);
 close(linearError(u,w,"x",300).linearInf,0);
 w[2].x+=1;
 close(linearError(u,w,"x",300).linearInf,1/4.4);
 close(linearError(u,w,"x",300).zLinearWorst_um,1.2);
 const profiles=read("march33-axis"),axis=name=>profiles.filter(r=>r.name===name);
 const data=pairs.flatMap(([a,b])=>norms(a,b,axis(a),axis(b)));
 assert.deepEqual(data,read("march33-norms",pairs.length*3));
 for(const r of data)close(r.length_um,Math.min(runs[r.coarse].end,runs[r.fine].end));
});
test("Observation model is anchored without a label-dependent term; opposite delay reading is checked",()=>{
 assert.deepEqual(records(),read("record33"));
 for(const grid of ["base","joint"]){
   const low=read("overlap33-"+grid),high=read("overlap33-"+grid+"-700");
   for(const h of [low,high]){
     close(h.reduce((s,v)=>s+v.weight,0),1);
     close(h.reduce((s,v)=>s+v.density_cm3*v.weight,0)/h[0].mean_cm3,1);
     assert.ok(h.every(v=>v.bare_balance<1e-6&&v.weight>=0));
   }
   for(const shape of [400,700]){
     const archived=read("sites33").filter(r=>r.grid===grid&&r.shape===shape);
     const fine=shape===400?spatial(low,10,8192):energyDependent(low,high,8192);
     assert.equal(archived.length,12);
     assert.deepEqual(archived.filter(v=>!v.record).map(v=>v.delay_ps),[-4,-2]);
     close(archived[0].score,400/345);
     for(const [i,v] of fine.entries())close(archived[i].score,v.score,3e-6);
   }
 }
 const scan=read("memory33-range",201*21);
 assert.equal(scan.reduce((s,r)=>s+r.crosses,0),360831);
 assert.equal(scan.reduce((s,r)=>s+r.text,0),0);
 const shifts=scan.filter(v=>!v.mix&&v.crosses===289).map(v=>v.shift_ps);
 assert.deepEqual([Math.min(...shifts),Math.max(...shifts)],[-.01,.15]);
});
test("Every classical control is present before evaluating suppression",()=>{
 const status=require("../data/strong32-status.json");
 assert.deepEqual(status.pending,[]);
 assert.equal(status.completed.length,16);
 const all=read("strong32",16);
 assert.equal(require("../tools/convergence32.cjs").suppression(all),null);
 assert.ok(all.every(v=>v.balance<1e-6));
 const curve=rows.filter(v=>v.name.startsWith("site"));
 assert.equal(curve.length,11);
 assert.ok(curve.every(v=>v.A===140&&v.B===700&&v.ps===10&&v.selfConsistent&&v.Hratio<1));
});
