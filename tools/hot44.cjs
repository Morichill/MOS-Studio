"use strict";
const path=require("node:path"),fs=require("node:fs");
const {setup}=require("./grid43.cjs"),{write}=require("./study41.cjs");
const ref=require("../examples/oxygen44.json");
const input={...ref,beta_cmGW:.8*Math.exp(200/328),energy_nJ:345,pulses:600000,seconds:60};
const folder=path.resolve(__dirname,"../.build/mesh44");
function hot(i){
 const p={...(i===0?{...ref,beta_cmGW:input.beta_cmGW}:input),refinement:i||2};
 const {h,run}=setup(p);
 const r={...p,...run(p.survival,undefined,true),rays:h.g.rays,beam_nJ:h.check.absorbed_nJ,
   cellR_nm:h.g.R[1]*1e9,cellZ_nm:h.g.dz[h.peakZ]*1e9,pairs_cm3:h.check.peakPairs_cm3,
   phaseStep:h.check.maxPhaseStep,drude:h.check.drude_rad,tail_K:h.check.residualTemperature_K};
 fs.mkdirSync(folder,{recursive:true});
 fs.writeFileSync(path.join(folder,"hot"+i+".json"),JSON.stringify(r));
 console.log(i,r.peak_K,r.removed_pct,r.share_pct,r.peak_um,r.delta_mV);
}
function collect(){
 const {augment}=require("./mesh44.cjs");
 write("hot44",[0,1,2,3,4].map(i=>augment(JSON.parse(fs.readFileSync(path.join(folder,"hot"+i+".json"))))));
}
if(require.main===module){
 for(const i of process.argv.length>2?process.argv.slice(2):[0,1,2,3,4,"collect"])
   if(i==="collect")collect();else hot(Number(i));
}
module.exports={input,hot,collect};
