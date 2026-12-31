"use strict";
const D=require("../src/decay.js"),read=require("./study-table.cjs");
const {publish}=require("./publish39.cjs");
const {csv}=require("../src/experiment.js");
const fs=require("node:fs"),path=require("node:path");
function generate(){
 const moments=read("teng-charge37",1101),obs=read("teng-bias37",24);
 const results=[],traces=[],profile=[];
 for(const gate_V of [0,1]){
   const {peak_mA,fast_ps,slow_ns}=obs.find(v=>v.gate_V===gate_V&&v.drain_V===.6);
   const measurements=moments.map(r=>({time_ps:r.time_ps,charge_pC:r["vg"+gate_V+"_pC"]}));
   if(gate_V===1)fs.writeFileSync(path.resolve(__dirname,"../examples/decay39.csv"),csv(measurements)+"\n");
   const q=t=>measurements.find(r=>r.time_ps===t).charge_pC;
   const baseline_uA=1e6*(q(-100)-q(-1000))/900;
   const variants={primary:{},early:{origin_ps:-20},late:{origin_ps:20},baseline:{baseline_uA},
                   finer:{grid:801},wide:{bin_ps:200,begin_ps:200},short:{split_ps:2000}};
   for(const [variant,options] of Object.entries(variants)){
     const r=D.evaluate({peak_mA,fast_ps,slow_ns,...options},measurements);
     const id={gate_V,variant};
     for(const z of r.metrics)results.push({...id,...r.parameters,...z});
     if(variant==="primary"){
       for(const z of r.trace)traces.push({gate_V,...z});
       for(const z of r.profile)profile.push({gate_V,...z});
     }
   }
 }
 publish("decayFit",results,28);
 publish("decaySeries",traces,396);
 publish("decayProfile",profile,402);
 return results;
}
if(require.main===module)for(const r of generate()){
 if(r.model==="extended"||r.variant==="primary")console.log(r.gate_V,r.variant,r.model,
    ...["fast_mA","slow_mA","extra_mA","extra_ps","trainRMSE_mA","testRMSE_mA","observed_pC","predicted_pC"].map(k=>r[k]?.toFixed(5)));
}
module.exports={generate};
