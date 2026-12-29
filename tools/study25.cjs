"use strict";
const fs=require("node:fs"),path=require("node:path"),X=require("../src/experiment.js"),L=globalThis.Laser,K=globalThis.Kinetics;
process.chdir(path.join(__dirname,".."));
const table={},write=(key,data)=>{table[key]=data;fs.writeFileSync("data/"+key+".csv",X.csv(data)+"\r\n")};
for(const name of ["wangMotion","fastFreeze"])fs.writeFileSync("examples/"+name+".json",JSON.stringify({format:"MOS-Studio/2",version:"2.5",params:L.preset(name)},null,2)+"\n");
const memo=new Map();
function one(extra={},name="wangMotion"){
 const p={...L.preset(name),...extra},key=JSON.stringify(p);
 if(memo.has(key))return memo.get(key);
 const r=X.run(p),s=X.summary(r),h=r.fusion,w=r.phase.wave;
 const item={quality:p.quality,depth_um:p.depth,propagation:p.propagation,
   EA_nJ:p.energy,EB_nJ:p.energyB,delayB_ps:p.delayB,figAxis_ps:-p.delayB,
   Aback_pJ:s.reflectedA_pJ,Bback_pJ:s.reflectedB_pJ,abs_nJ:s.absorbed_nJ,out_nJ:r.transmitted*1e9,
   nMax_cm3:s.nMax_cm3,Tmax_formal_K:s.Tmax_K,H_J_cm3:s.hPeak_J_cm3,
   liquidPeak_um3:s.volume_um3,meltEnd:s.meltEnd,start_ps:s.tMelt_ps,limit_ps:s.tLimit_ps,
   edge:w?.edgeFraction??null,maxStep:w?.maxPhaseStep??null,
   ...Object.fromEntries(Object.entries(s).slice(Object.keys(s).indexOf("emWave")).filter(([k])=>!["gridZ","gridR","gridT","waveWindow"].includes(k))),
   worst:Math.max(...Object.values(r.check)),status:s.status,flags:s.flags};
 if(!(item.worst<1e-6))throw Error("Balance "+key);
 if(name==="fastFreeze"&&!Object.keys(extra).length){
   write("kin-time",r.signal.map(v=>({t_ps:v.t,PB_W:v.powerB,RB_W:v.returnB,liquid_um3:v.volume_um3,a_um3:v.amorphous_um3,unknown_um3:v.unresolved_um3,Tmax_K:v.Tmax,hot_nJ:v.hot})));
   write("kin-axis",X.axial(r,0).map(v=>({z_um:v.z,H_J_cm3:v.enthalpy,liquidMax:v.melt,f:v.liquid,a:v.amorphous,c:v.crystal,u:v.undecided,hotPeak_J_cm3:v.hotPeak,release_J_cm3:v.fluxHeat,backRatio:v.backWave})));
   write("kin-probe",r.em.trace);
 }
 memo.set(key,item);console.log(memo.size,name,p.quality,p.delayB,item.aFormal_um3,item.status);
 return item;
}
const delays=Array.from({length:11},(_,i)=>2*i-10),scores=[];
for(const [law,overrides] of [["base",{}],["transport",{hotD:3000,hotV:1,ep:2}],["density",{epLaw:"density",ep:.4}]]){
 const rows=delays.map(delayB=>one({...overrides,delayB}));
 write("kin-"+law,rows);
 for(const absent of [[-4,-2],[0,2,4]])for(const key of ["aResidual_um3","aFormal_um3","liquidPeak_um3"]){
   const q=K.compare(rows,absent,key);
   scores.push({law,absent_ps:absent.join("|"),key,maxIn:q?.maxIn??null,minOut:q?.minOut??null,ratio:q?.ratio??null,separated:q?.separated??null,extinct:q?.extinct??null});
 }
}
write("kin-compare",scores);
write("kin-variants",[{},{energy:0},{energyB:0},{emWave:"forward"},{emWave:"linear"},{hotD:0},{hotD:1000},
 {hotD:3000,hotV:1},{hotD:3000,hotV:1,ep:2},{hotD:3000,hotV:1,ep:5},{quality:2}].map(m=>one(m)));
write("kin-cycle",[{}, {hotD:0},{hotD:1000},{vCrit:5},{vCrit:50},{vCrit:150},{speLength:1},{emWave:"forward"},{emWave:"linear"},{quality:2},{quality:3}].map(m=>one(m,"fastFreeze")));
fs.writeFileSync("data/rev25.json",JSON.stringify(table,null,2)+"\n");
