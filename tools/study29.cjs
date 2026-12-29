"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const preset=L.preset("wangFull");
const groups={
 base:Array.from({length:11},(_,i)=>[`base`,{delayB:2*i-10}]),
 window:[[12,6],[8,12]].map(([pumpSpan,pumpRadius])=>["window",{pumpSpan,pumpRadius}]),
 mesh:[["radial",{gridR:2}],["temporal",{gridT:2}]],
 adaptive:[["axial",{gridZ:2,pumpAdapt:true}]],
 controls:[
   ["seed-only",{energyB:0,widthB:.2,delayB:0}],
   ["write-only",{energy:0}],
   ["no-kerr",{kerr:0}]
 ],
 reference:[["reference",{delayB:20,energyB:400}]],
 deepWeak:[
   ["deep-base",{}],["deep-z",{gridZ:2}],["deep-r",{gridR:2}],["deep-window",{pumpRadius:12}]
 ].map(([label,change])=>[label,{energy:0,energyB:.02,widthB:.4,delayB:0,tail:3,...change}]),
 weak:[[2.8,1,1,1,6],[6,1,1,1,6],[2.8,2,1,1,6],[2.8,1,2,1,6],[2.8,1,1,2,6],[2.8,1,1,1,12],[2.8,3,1,1,6],[2.8,4,1,1,6],[2.8,1,3,1,6],[2.8,1,4,1,6]].map(
   ([pumpSpan,gridZ,gridR,gridT,pumpRadius])=>["weak",{
     energy:0,energyB:.02,widthB:.4,delayB:0,pumpSpan,gridZ,gridR,gridT,pumpRadius,tail:3,
     focus:6,focusB:6,probeZ:6,depth:13
   }])
};
const [group="base",first="0",last]=process.argv.slice(2);
if(!groups[group])throw Error("Choose base, window, mesh, adaptive, reference, controls, weak or deepWeak.");
const selected=groups[group].slice(+first,last==null?undefined:+last);
if(!selected.length)throw Error("No matching cases.");
const file=last==null&&first==="0"?`data/full-${group==="deepWeak"?"deep-weak":group}.csv`:`../.work/v29/${group}-${first}-${last}.csv`;
fs.mkdirSync(path.dirname(file),{recursive:true});
const rows=[];
for(const [caseName,change] of selected){
 const p={...preset,...change};
 let lastStage="",last=-1;
 const progress=(stage,fraction)=>{
   if(stage!==lastStage){lastStage=stage;last=-1;}
   const tick=fraction==null?10:Math.floor(10*fraction);
   if(tick>last){last=tick;console.error(caseName,stage,tick*10+"%");}
 };
 const r=X.run(p,progress),s=X.summary(r),v=r.pair.causal;
 let before=0,beforeN=0,beforeT=0;
 for(let i=0;i<r.g.nz&&r.g.z[i]<(Math.min(p.focus,p.focusB)-3)*1e-6;i++){
   for(let j=0;j<r.g.nr;j++){
     const a=i*r.g.nr+j;
     before+=r.field.absorbed[a]*1e15*r.g.volume[a];
     beforeN=Math.max(beforeN,r.field.nMax[a]);
     beforeT=Math.max(beforeT,r.field.tMax[a]);
   }
 }
 const row={caseName,delay_ps:p.delayB,span_um:p.pumpSpan,margin_um:p.pumpRadius,gridZ:p.gridZ,gridR:p.gridR,gridT:p.gridT,
   axial:v.nz,radial:v.nr,actualRadius_um:r.g.rmax*1e6,right_um:v.right_um,step_fs:v.dt_fs,
   prefocalAbs_nJ:before,prefocalN_cm3:beforeN,prefocalT_K:p.T0+beforeT,
   entered_nJ:p.energy*r.b.eff+p.energyB*r.b.eff,reflect_nJ:r.pair.reflected*1e9,exit_nJ:r.transmitted*1e9,radialLoss_nJ:v.radial*1e9,
   abs_nJ:s.absorbed_nJ,TPA_nJ:s.TPA_nJ,formal_um3:s.aFormal_um3,residual_um3:s.aResidual_um3,
   Tmax_K:s.Tmax_K,nMax_cm3:s.nMax_cm3,limit_ps:r.fusion.limitTime,
   edge:r.phase.wave.edgeFraction,status:r.status,flags:s.flags,balance:Math.max(...Object.values(r.check))};
 if(!(row.balance<1e-6))throw Error("Balance: "+JSON.stringify(row));
 rows.push(row);
 console.log(JSON.stringify(row));
 fs.writeFileSync(file+".tmp",X.csv(rows)+"\r\n");
}
fs.renameSync(file+".tmp",file);
