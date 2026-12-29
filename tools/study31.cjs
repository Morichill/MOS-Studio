"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const preset=L.preset("wangPupil");
const grids=[
 ["z1-r1",{gridZ:1,gridR:1}],["z1-r2",{gridZ:1,gridR:2}],
 ["z2-r1",{gridZ:2,gridR:1}],["z2-r2",{gridZ:2,gridR:2}]
];
const groups={
 positive:grids,
 corrected:[
  ["z1-r2-c4",{gridR:2,pumpRadial4:true}],
  ["z2-r2-c4",{gridZ:2,gridR:2,pumpRadial4:true,pumpDiffraction:2}],
  ["z1-r3-c4-d8",{gridR:3,pumpRadial4:true,pumpDiffraction:8}]
 ],
 pupil:[
  ["unchirped",{gridR:2,chirpB:0}],
  ["collar90",{gridR:2,collarA:.9,collarB:.9}],
  ["collar110",{gridR:2,collarA:1.1,collarB:1.1}],
  ["offset",{gridR:2,focusB:295}],
  ["avalanche",{gridR:2,pumpRadial4:true,ionShare:1}]
 ],
 delay:[-10,-4,-2,0,2,4,10].map(delayB=>["z1-r2-c4",{gridR:2,pumpRadial4:true,delayB,energyB:700}]),
 delayFine:[-4,-2,10].map(delayB=>["z2-r2-c4",{gridZ:2,gridR:2,pumpRadial4:true,pumpDiffraction:2,delayB,energyB:700}]),
 weak:grids.map(([label,change])=>[label,{energy:0,energyB:.02,widthB:.4,chirpB:0,delayB:0,tail:3,...change}])
};
const [group="positive",first="0",last]=process.argv.slice(2);
if(!groups[group])throw Error("Choose positive, corrected, pupil, delay, delayFine or weak.");
const selected=groups[group].slice(+first,last==null?undefined:+last);
if(!selected.length)throw Error("No matching cases.");
const file=last==null&&first==="0"?`data/pupil31-${group==="delayFine"?"delay-fine":group}.csv`:`../.work/v31/${group}-${first}-${last}.csv`;
fs.mkdirSync(path.dirname(file),{recursive:true});
const rows=[];
for(const [caseName,change] of selected){
 const p={...preset,...change};
 let last=-1;
 const r=X.run(p,(stage,fraction)=>{
   const tick=fraction==null?10:Math.floor(10*fraction);
   if(tick>last){last=tick;console.error(caseName,p.delayB,stage,tick*10+"%");}
 });
 const s=X.summary(r),v=r.pair.causal;
 let before=0,beforeN=0,beforeT=0;
 for(let i=0;i<r.g.nz&&r.g.z[i]<(Math.min(p.focus,p.focusB)-3)*1e-6;i++){
   for(let j=0;j<r.g.nr;j++){
     const a=i*r.g.nr+j;
     before+=r.field.absorbed[a]*1e15*r.g.volume[a];
     beforeN=Math.max(beforeN,r.field.nMax[a]);
     beforeT=Math.max(beforeT,r.field.tMax[a]);
   }
 }
 const listed=group==="pupil"?{}:p.pumpRadial4?{radial4:1}:{};
 const row={caseName,...listed,delay_ps:p.delayB,A_nJ:p.energy,B_nJ:p.energyB,widthA_ps:p.width,widthB_ps:p.widthB,focusA_um:p.focus,focusB_um:p.focusB,
   chirpA:p.chirpA,chirpB:p.chirpB,collarA:p.collarA,collarB:p.collarB,pumpDiffraction:p.pumpDiffraction,span_um:p.pumpSpan,margin_um:p.pumpRadius,gridZ:p.gridZ,gridR:p.gridR,outerGridR:p.outerGridR,gridT:p.gridT,
   axial:v.nz,radial:v.nr,actualRadius_um:r.g.rmax*1e6,right_um:v.right_um,step_fs:v.dt_fs,
   prefocalAbs_nJ:before,prefocalN_cm3:beforeN,prefocalT_K:p.T0+beforeT,
   entered_nJ:p.energy*r.b.eff+p.energyB*r.b.eff,reflect_nJ:r.pair.reflected*1e9,exit_nJ:r.transmitted*1e9,radialLoss_nJ:v.radial*1e9,
   abs_nJ:s.absorbed_nJ,TPA_nJ:s.TPA_nJ,formal_um3:s.aFormal_um3,residual_um3:s.aResidual_um3,
   Tmax_K:s.Tmax_K,nMax_cm3:s.nMax_cm3,limit_ps:r.fusion.limitTime,
   zTmax_um:r.peaks.tMax.z,rTmax_um:r.peaks.tMax.r,zNmax_um:r.peaks.nMax.z,
   edge:r.phase.wave.edgeFraction,status:r.status,flags:s.flags,balance:Math.max(...Object.values(r.check))};
 if(!(row.balance<1e-6))throw Error("Balance: "+JSON.stringify(row));
 rows.push(row);
 console.log(JSON.stringify(row));
 fs.writeFileSync(file+".tmp",X.csv(rows)+"\r\n");
}
fs.renameSync(file+".tmp",file);
