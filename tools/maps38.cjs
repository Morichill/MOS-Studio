"use strict";
// Replay with read-only kinetic probes. This is intentionally separate
// from caching the transport run. Equality with the archive is required.
const E=require("../src/emc.js"),{cases}=require("./cases38.cjs");
const assert=require("node:assert/strict");
const {get,save}=require("./stat38.cjs");
const times=[0,.1,.5,2,7,20];
function run(vg){
 const views=[];
 for(const seed of [0,1]){
   const key="a_mobile_rf"+vg*10+"d6_s"+seed;
   const reference=get(key);
   const bucket=[];
   const probe={steps:new Set(times.map(t=>Math.round(t*1000/reference.config.emc.dt_fs))),capture(state){
     bucket.push(E.snapshot({...state,worlds:[state.worlds[0]]}));
   }};
   const fresh=E.simulate(cases[key],undefined,null,probe);
   for(const k of ["trace","summary","background","blocks"])assert.deepEqual(fresh[k],reference[k]);
   assert.equal(bucket.length,times.length);
   views.push(bucket);
   console.log("Exact replay including kinetic snapshots",key);
 }
 // Average local extensive moments first. Do not average a local energy
 // per electron in cells which may be empty in one of the two repeats.
 const avg={};
 for(const k of ["fields","spectrum"]){
    const data=views.map(b=>b.flatMap(v=>v[k]));
    avg[k]=data[0].map((r,i)=>{
      const other=data[1][i];
      const out={gate_V:vg,drain_V:.6};
      for(const field of Object.keys(r))out[field]=r[field]===other[field]?r[field]:(r[field]+other[field])/2;
      return out;
    });
 }
 return avg;
}
function main(){
 const results=[run(0),run(1)];
 save("map",results.flatMap(b=>b.fields));
 save("spectrum",results.flatMap(b=>b.spectrum));
}
if(require.main===module)main();
module.exports={times,run};
