"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const preset=L.preset("wangFull");
const groups={
 radial:[
   ["base",{}],["inner2",{gridR:2,outerGridR:.5}],["outer2",{outerGridR:2}],
   ["both2",{gridR:2}],["both3",{gridR:3}]
 ],
 phase:[["both2-d4",{gridR:2,pumpDiffraction:4}]],
 entrance:[["both2-d4-surface",{gridR:2,pumpDiffraction:4,pumpLaunch:"surface"}]],
 reference:[["both2-d4-positive",{gridR:2,pumpDiffraction:4,pumpLaunch:"surface",delayB:20,energyB:400}]],
 delay:[-10,-4,0,2,4,10].map(delayB=>["both2",{gridR:2,delayB}]),
 weak:[
   ["base",{}],["inner2",{gridR:2,outerGridR:.5}],
   ["outer2",{outerGridR:2}],["both3",{gridR:3}]
 ].map(([label,change])=>[label,{energy:0,energyB:.02,widthB:.4,delayB:0,tail:3,...change}])
};
const [group="base",first="0",last]=process.argv.slice(2);
if(!groups[group])throw Error("Choose radial, delay, weak, phase, entrance or reference.");
const selected=groups[group].slice(+first,last==null?undefined:+last);
if(!selected.length)throw Error("No matching cases.");
const file=last==null&&first==="0"?`data/radial30-${group==="radial"?"strong":group}.csv`:`../.work/v30/${group}-${first}-${last}.csv`;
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
 const row={caseName,...(["phase","entrance","reference"].includes(group)?{pumpDiffraction:p.pumpDiffraction,pumpLaunch:p.pumpLaunch}:{}),delay_ps:p.delayB,span_um:p.pumpSpan,margin_um:p.pumpRadius,gridZ:p.gridZ,gridR:p.gridR,outerGridR:p.outerGridR,gridT:p.gridT,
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
