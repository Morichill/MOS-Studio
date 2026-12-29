"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const preset=L.preset("wangSurface");
const groups={
 base:Array.from({length:11},(_,i)=>[`base`,{delayB:2*i-10}]),
 window:[[6],[10],[12],[8,8]].map(([pumpSpan,pumpRadius=6])=>[`window`,{pumpSpan,pumpRadius}]),
 mesh:[["inlet",{inletMesh:2}],["axial",{gridZ:2,pumpAdapt:true}],["radial",{gridR:2}],["temporal",{gridT:2}]],
 reference: [["reference",{delayB:20,energyB:400}]],
 weak: [[3,1],[4,1],[5,1],[4,2],[6,1],[7,1],[8,1],[8,1,8]].map(([pumpSpan,gridZ,pumpRadius=6])=>[`weak`,{
   energy:0,energyB:.02,widthB:.4,delayB:0,pumpSpan,gridZ,pumpRadius,tail:3,
   focus:10,focusB:10,probeZ:10,depth:20
 }])
};
const [group="base",first="0",last]=process.argv.slice(2);
if(!groups[group])throw Error("Choose base, window, mesh, reference or weak.");
const selected=groups[group].slice(+first,last==null?undefined:+last);
if(!selected.length)throw Error("No matching cases.");
const file=last==null&&first==="0"?`data/surface-${group}.csv`:`../.work/v28/${group}-${first}-${last}.csv`;
const rows=[];
for(const [caseName,change] of selected){
 const p={...preset,...change},r=X.run(p),s=X.summary(r),u=r.pair.upstream,v=r.pair.causal;
 const row={caseName,delay_ps:p.delayB,span_um:p.pumpSpan,radius_um:p.pumpRadius,gridZ:p.gridZ,gridR:p.gridR,gridT:p.gridT,inletMesh:p.inletMesh,
   upstreamCells:u?.planes??0,localCells:v.nz,upstreamAbs_nJ:s.foreAbs_nJ??0,portA_nJ:s.inletA_nJ??0,portB_nJ:s.inletB_nJ??0,
   reflectLocal_nJ:r.pair.reflected*1e9,localAbs_nJ:s.absorbed_nJ,localTPA_nJ:s.TPA_nJ,
   formal_um3:s.aFormal_um3,residual_um3:s.aResidual_um3,Tmax_K:s.Tmax_K,nMax_cm3:s.nMax_cm3,
   upstreamMax_cm3:s.foreDensity_cm3??0,upstreamPhase:u?.phase??0,upstreamEdge:u?.edge??0,localPhase:r.phase.wave.maxPhaseStep,
   edge:r.phase.wave.edgeFraction,status:r.status,flags:s.flags,balance:Math.max(...Object.values(r.check))};
 if(!(row.balance<1e-6))throw Error("Balance: "+JSON.stringify(row));
 rows.push(row);
 console.log(JSON.stringify(row));
 fs.writeFileSync(file+".tmp",X.csv(rows)+"\r\n");
}
fs.renameSync(file+".tmp",file);
