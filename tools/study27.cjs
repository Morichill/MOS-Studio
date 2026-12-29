"use strict";
const path = require("node:path");
const fs = require("node:fs");
const X = require("../src/experiment.js");
const L = globalThis.Laser;
process.chdir(path.join(__dirname, ".."));
const base = L.preset("wangCausal");
const groups = {
 base: [[{}, [-10,-8,-6,-4,-2,0,2,4,6,8,10]]],
 fine: [[{gridZ:2,pumpAdapt:true}, [-4,-2,2]]],
 control: [[{gridR:2}, [-2]], [{gridT:2}, [-2]], [{vectorPump:false}, [-2]], [{pumpSpan:10}, [-2]]],
 moderate: [1,2,3].map(gridZ=>[{gridZ,pumpAdapt:true,adaptPhase:.05,pumpSpan:4,pumpRadius:5,energy:0,energyB:3,widthB:.4,tail:150}, [0]]),
 weak: [1,2,3,4].map(gridZ=>[{gridZ,pumpAdapt:true,pumpSpan:4,pumpRadius:5,energy:0,energyB:.02,widthB:.4,tail:3}, [0]])
};
const key=process.argv[2]||"base";
if(!groups[key])throw Error("Choose base, fine, control or weak.");
const subset=process.argv.find(arg=>arg.startsWith("--delays="));
const chosen=subset?subset.slice(9).split(",").map(Number):null;
const output=process.argv.find(arg=>arg.startsWith("--output="));
const file=output?output.slice(9):"data/causal-"+key+".csv",rows=[];
for(const [params,delays] of groups[key]){
 for(const delayB of delays){
   if(chosen&&!chosen.includes(delayB))continue;
   const t=Date.now(),p={...base,...params,delayB},r=X.run(p),s=X.summary(r),v=r.pair.causal;
   const a={
     delayB_ps:delayB,gridZ:p.gridZ,gridR:p.gridR,gridT:p.gridT,vector:+p.vectorPump,
     adapt:+p.pumpAdapt,marked:v.marked,span_um:p.pumpSpan,radius_um:p.pumpRadius,EA_nJ:p.energy,EB_nJ:p.energyB,
     zCells:v.nz,rCells:v.nr,minDz_nm:v.minDz_nm,maxDz_nm:v.maxDz_nm,dt_fs:v.dt_fs,
     volumeFormal_um3:s.aFormal_um3,volumeResidual_um3:s.aResidual_um3,liquid_um3:s.volume_um3,
     absorbed_nJ:s.absorbed_nJ,two_nJ:s.TPA_nJ,reflected_pJ:s.reflected_pJ,
     radial_nJ:v.radial*1e9,stored_nJ:v.stored*1e9,longitudinal:v.A[1],
     phase:r.phase.wave.maxPhaseStep,edge:r.phase.wave.edgeFraction,iteration:v.iteration,
     Tmax_K:s.Tmax_K,nMax_cm3:s.nMax_cm3,status:r.status,flags:s.flags,
     balance:Math.max(...Object.values(r.check))
   };
   if(!(a.balance<1e-6))throw Error("Balance: "+JSON.stringify(a));
   rows.push(a);
   console.log(JSON.stringify({sec:(Date.now()-t)/1000,...a}));
   fs.writeFileSync(file+".tmp",X.csv(rows)+"\r\n");
 }
}
if(!rows.length)throw Error("No matching scenarios.");
fs.renameSync(file+".tmp",file);
