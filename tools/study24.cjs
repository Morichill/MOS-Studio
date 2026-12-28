"use strict";
const fs=require("node:fs"),path=require("node:path"),X=require("../src/experiment.js"),F=globalThis.SiFront,L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const table={},write=(key,data)=>{table[key]=data;fs.writeFileSync("data/"+key+".csv",X.csv(data)+"\r\n")};
const p=L.preset("wangFront");
for(const name of ["wangFront","meltCycle"])fs.writeFileSync("examples/"+name+".json",JSON.stringify({format:"MOS-Studio/2",version:"2.4",params:L.preset(name)},null,2)+"\n");
const delays=Array.from({length:11},(_,i)=>2*i-10);
write("split-delay",delays.map(dt=>({...F.split(p,dt),crossInPlot:[-4,-2].includes(dt)?1:0,
 inTextRange:dt>=0&&dt<=4?1:0})));
write("split-variants",[{},...([400,600,650,750,800,1000].map(energyB=>({energyB}))),{thSeed:220},{thSeed:67},{thSeed:355},{thBare:600},{siteMix:.1},{siteMix:.25},{siteMix:.5},{siteMix:1},{widthB:11}].map(m=>{
 const q={...p,...m},w=F.windowOf(q),s=delays.map(t=>F.split(q,t));
 return {energyB:q.energyB,widthB:q.widthB,thresholdBare:q.thBare,thresholdSeed:q.thSeed,overlap:q.siteMix,lower_ps:w?.lo??null,upper_ps:w?.hi??null,
   belowGrid:s.filter(v=>v.below).map(v=>v.delayB_ps).join("|"),isolatedWindow:w?1:0};
}));
write("split-bounds",[[ -4,-2 ],[2,4],[0,2,4]].flatMap(missing=>[0,.1,.25,.5].map(siteMix=>{
 const v=F.bounds({...p,siteMix},missing);
 return {missing_ps:missing.join("|"),siteMix,min_nJ:v.lower,maxExclusive_nJ:v.upper,exists:+v.possible};
})));
const memo=new Map();
function one(extra={}){
 const q={...p,...extra},key=JSON.stringify(q);
 if(memo.has(key))return memo.get(key);
 const r=X.run(q),s=X.summary(r),h=r.fusion,w=r.phase.wave;
 const item={mode:q.frontModel,liquidLaw:h?q.meltOptics:null,quality:q.quality,depth_um:q.depth,propagation:q.propagation,
   zA_um:q.focus,zB_um:q.focusB,EA_nJ:q.energy,EB_nJ:q.energyB,delayB_ps:q.delayB,
   Aback_pJ:s.reflectedA_pJ??0,Bback_pJ:s.reflectedB_pJ??0,abs_nJ:s.absorbed_nJ,out_nJ:r.transmitted*1e9,
   liquidAbs_nJ:s.liquidAbs_nJ??0,nMax_cm3:s.nMax_cm3,Tmax_formal_K:s.Tmax_K,H_J_cm3:s.hPeak_J_cm3??null,
   zH_um:s.zH_um??null,melt:s.meltMax??null,volume_um3:s.volume_um3??null,end:s.meltEnd??null,
   start_ps:s.tMelt_ps??null,limit_ps:s.tLimit_ps??null,edge:w?.edgeFraction??null,maxStep:w?.maxPhaseStep??null,
   worst:Math.max(...Object.values(r.check)),status:s.status,flags:s.flags};
 if(item.worst>1e-6)throw Error("Energy residual "+key);
 if(q.depth===20&&q.quality===1)write("front-cooling",r.signal.map(v=>({t_ps:v.t,PB_W:v.powerB,RB_W:v.returnB,volume_um3:v.volume_um3,liquidPeak:v.liquidPeak,Tmax_K:v.Tmax})));
 if(key===JSON.stringify(p)){
  write("front-time",r.signal.map(v=>({t_ps:v.t,PA_W:v.powerA,PB_W:v.powerB,RA_W:v.returnA,RB_W:v.returnB,volume_um3:v.volume_um3,liquidPeak:v.liquidPeak,nMax_cm3:v.Nmax,Tmax_formal_K:v.Tmax,overLimit:+(h.limitTime!==null&&v.t>=h.limitTime)})));
  write("front-axis",X.axial(r,0).map(v=>({z_um:v.z,UA_J_cm3:v.doseA,UB_J_cm3:v.doseB,H_J_cm3:v.enthalpy,melt:v.melt,end:v.liquid,resolid:v.resolid,exposure_ps:v.liquidTime})));
 }
 memo.set(key,item);console.log(memo.size,q.frontModel,q.quality,q.delayB);
 return item;
}
write("front-delay",delays.map(delayB=>one({delayB})));
write("front-variants",[{energyB:0},{energy:0},{frontModel:"off"},{frontModel:"reflect"},{frontModel:"heat"},
 {meltOptics:"solid"},{},{quality:2},...[-10,-2,2,10].map(delayB=>({focusB:295,energyB:400,delayB}))].map(one));
write("front-cycle",[1,2,3].map(quality=>one({...L.preset("meltCycle"),quality})));
fs.writeFileSync("data/rev24.json",JSON.stringify(table,null,2)+"\n");
console.log("2.4",Object.keys(table).length,Object.values(table).reduce((s,t)=>s+t.length,0));
