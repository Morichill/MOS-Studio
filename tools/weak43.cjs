"use strict";
// Weak VO2 binding. Keep the optical closure, new defect yield, reaction
// prefactors and scattering model fixed. Only best() varies survival.
const X=require("../src/oxygen.js"),A=require("../src/oxide43.js"),C=require("../src/compare.js");
const {setup}=require("./grid43.cjs"),{write}=require("./study41.cjs");
const freq_Hz=10000;
function settings(bind_eV,energy_nJ,quality=1,pulses=1e6,oxygen_cm3=1e18){
 return {bind_eV,energy_nJ,quality,pulses,seconds:pulses/freq_Hz,oxygen_cm3};
}
function pass(r){
 return +(r.selective===1&&r.removed_pct>50&&r.share_pct>50&&r.corePpmN>0&&r.corePpmP>0&&r.delta_mV<0);
}
// The waveform for a single pulse is independent of oxygen and the
// number of shots. Rebuild the projection and all chemistry for every
// trial. Recompute the heat observer if binding changes (reverse rate).
function search(){
 const out=[];
 for(const bind_eV of [1,1.1]){
   for(const energy_nJ of [46,48,49,50,50.125,50.25,50.5,50.75,51,51.5,52,53,54,55]){
     const {c}=X.setup(settings(bind_eV,energy_nJ)),h=A.heat(c);
     for(const oxygen_cm3 of [2e17,8e17,1e18]){
       for(const pulses of [2e5,4e5,6e5,8e5,9e5,1e6]){
         const inputs=settings(bind_eV,energy_nJ,1,pulses,oxygen_cm3);
         const {c:p,g}=X.setup(inputs),u=A.prepare(p,g,h),{s,check}=A.integrate(p,g,u);
         out.push({...inputs,peak_K:h.peak,surface_K:Math.max(...h.thermal.map(x=>x.surface_K)),
           ...C.locality(p,g,s),...X.population(s,g.index),Verror:check.V,Oerror:check.O});
       }
     }
   }
   const rows=out.filter(r=>r.bind_eV===bind_eV),best=rows.reduce((a,b)=>a.removed_pct>b.removed_pct?a:b);
   console.log("Search",bind_eV,rows.length,best.energy_nJ,best.pulses,best.oxygen_cm3,best.removed_pct);
 }
 write("weakSearch43",out);
 return out;
}
// Deliberately test the narrow intersection of the coarse and fine
// thresholds. A numerical crossing is not an interval of safe operation.
const candidate_nJ=50.07;
function validate(bind_eV){
 const out=[];
 for(const quality of [1,2,3]){
   const raw=settings(bind_eV,candidate_nJ,quality);
   const {run}=setup(raw);
   const result=run(.001,undefined,true);
   const fine=run(.001,2*result.steps,false);
   const row={...raw,...result,pass:pass(result),fine_removed_pct:fine.removed_pct,
     fine_share_pct:fine.share_pct,fine_peak_um:fine.peak_um,fine_corePpmN:fine.corePpmN,fine_corePpmP:fine.corePpmP};
   if(!(row.Verror<1e-6&&row.Oerror<1e-6&&row.nu<1e-4&&row.lookupError<1e-4))
     throw Error("Failed closure on grid "+quality);
   out.push(row);
   console.log("Check",bind_eV,quality,row.pass,row.removed_pct,row.share_pct,row.peak_um,
     row.corePpmN,row.corePpmP,row.delta_mV,row.fine_removed_pct);
 }
 write(bind_eV===1?"weakLow43":"weakHigh43",out);
 return out;
}
// Small, one-at-a-time departures from the boundary. The last trial
// refines the optical cuts, radii and time, keeping chemical grid 2.
function stress(){
 const out=[];
 for(const [variant,inputs,factor] of [
   ["fewer",settings(1.1,candidate_nJ,1,990000),1],
   ["oxygen",settings(1.1,candidate_nJ,1,1000000,9.9e17),1],
   ["lower",settings(1.1,candidate_nJ-.1,1),1],
   ["higher",settings(1.1,candidate_nJ+.1,3),1],
   ["refine",settings(1.1,candidate_nJ,2),2]
 ]){
   const {run}=setup(inputs,{axial:factor,radial:factor,temporal:factor});
   const r=run(.001,undefined,true);
   out.push({variant,factor,...inputs,...r,pass:pass(r)});
   console.log("Stress",variant,pass(r),r.removed_pct,r.share_pct,r.peak_um,r.delta_mV);
 }
 write("weakStress43",out);
 return out;
}
// Evaluate the best coarse chemistry point of the 1.0 eV search on all
// grids at the same bias. Reuse a single optical history and the pristine
// electrical state for each mesh, then repeat device transport for each dose.
function best(){
 const out=[];
 for(const quality of [1,2,3]){
   const inputs=settings(1,50.75,quality);
   const {run}=setup(inputs);
   for(const survival of [0,.001,.01]){
     const r=run(survival,undefined,true,survival?"both":"ideal");
     if(!(r.Verror<1e-6&&r.Oerror<1e-6&&r.nu<1e-4&&r.lookupError<1e-4))
       throw Error("Failed closure on grid "+quality);
     out.push({...inputs,...r,pass:pass(r)});
     console.log("Best",quality,survival,r.removed_pct,r.share_pct,r.peak_um,r.corePpmN,r.corePpmP,r.delta_mV);
   }
 }
 write("weakBest43",out);
 return out;
}
// Check the saved tables independently of the tolerance classification.
// In particular, changing the search grid must not silently invalidate
// the selected 1 eV example.
function audit(){
 const read=require("./study-table.cjs"),assert=require("node:assert/strict");
 const s=read("weakSearch43",504),h=read("weakHigh43",3),l=read("weakLow43",3);
 const t=read("weakStress43",5),b=read("weakBest43",9);
 for(const r of [...s,...h,...l,...t,...b]){
   for(const v of Object.values(r))assert.ok(v!==null);
   assert.ok(r.Verror<1e-6&&r.Oerror<1e-6);
   assert.ok(r.peak_K<1685&&r.oxygen_cm3<=1e18);
   assert.equal(r.pulses,freq_Hz*r.seconds);
   if(Object.hasOwn(r,"pass")){
     assert.equal(r.pass,pass(r));
     assert.ok(r.nu<1e-4&&r.lookupError<1e-4);
     assert.ok(Math.abs((r.Vce_V-r.before_V)*1000-r.delta_mV)<1e-9);
   }
 }
 const top=s.filter(x=>x.bind_eV===1).reduce((a,b)=>a.removed_pct>b.removed_pct?a:b);
 for(const q of [1,2,3]){
   const group=b.filter(r=>r.q===q).sort((a,b)=>a.survival-b.survival);
   assert.deepEqual(group.map(r=>r.survival),[0,.001,.01]);
   for(const r of group){
     for(const key of ["bind_eV","energy_nJ","oxygen_cm3","pulses"])assert.equal(r[key],top[key]);
     assert.equal(r.before_V,group[0].before_V);
     assert.equal(r.peak_K,group[0].peak_K);
   }
   if(q===1)assert.ok(Math.abs(group[1].removed_pct-top.removed_pct)<1e-7);
 }
 console.log("weak43: 524 archived cases checked");
}
if(require.main===module){
 const jobs={search,high:()=>validate(1.1),low:()=>validate(1),stress,best,audit};
 const name=process.argv[2];
 if(!name)for(const job of Object.values(jobs))job();
 else if(Object.hasOwn(jobs,name))jobs[name]();
 else throw Error("Usage: node tools/weak43.cjs [search|high|low|stress|best|audit]");
}
module.exports={settings,pass,search,validate,stress,best,audit};
