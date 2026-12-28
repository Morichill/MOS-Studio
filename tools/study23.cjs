"use strict";
const fs=require("node:fs"),path=require("node:path"),X=require("../src/experiment.js"),A=require("../src/evidence.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const table={},write=(key,data)=>{table[key]=data;fs.writeFileSync("data/"+key+".csv",X.csv(data)+"\r\n")};
for(const name of ["mosPair","wangPair"])fs.writeFileSync("examples/"+name+".json",JSON.stringify({format:"MOS-Studio/2",version:"2.3",params:L.preset(name)},null,2)+"\n");
const p=L.preset("mosPair"),cache=new Map();
function one(v={}){
 const q={...p,...v},key=JSON.stringify(q);
 if(!cache.has(key))cache.set(key,X.summary(X.run(q)));
 return cache.get(key);
}
write("wang-focus",A.focusSeries);
const both=X.run(p),cases=[...X.pairControls(p),X.pairCase(both)];
cache.set(JSON.stringify(p),X.summary(both));
write("pair-control",cases.map(v=>v.summary));
write("pair-depth",X.axial(both,0).map((v,i)=>({z_um:v.z,x_um:v.x,UA_Jcm3:v.doseA,UB_Jcm3:v.doseB,
 BA_Jcm3:v.crossBA,AB_Jcm3:v.crossAB,NtA_cm3:cases[0].profile[i].Nt,NtB_cm3:cases[1].profile[i].Nt,NtAB_cm3:v.localNt,gate_cm3:v.Nt})));
write("pair-iv",cases[2].out.map((v,i)=>({Vds_V:v.x,Id0_mA:v.before,IdA_mA:cases[0].out[i].after,IdB_mA:cases[1].out[i].after,IdAB_mA:v.after,
 Vgs_V:cases[2].transfer[i].x,IgSweep0_mA:cases[2].transfer[i].before,IgSweepA_mA:cases[0].transfer[i].after,
 IgSweepB_mA:cases[1].transfer[i].after,IgSweepAB_mA:cases[2].transfer[i].after})));
console.log("controls and profiles");
write("pair-delay",[-200,-40,-20,-10,-4,0,2,4,10,20,40,100,200].map(delayB=>one({delayB})));
write("pair-focus",[11,12.2,14,15,16,17.2,18,19,19.5,19.92].map(focusB=>one({focusB})));
console.log("sweeps");
write("pair-mesh",[1,2,3].map(quality=>one({quality})));
write("pair-variants",[{},{gammaPair:0},{ionShare:.3},{pairLaw:"abc",fca:1.45e-17},{propagation:"rays"},{D:0},{energy:.11},{widthB:2}].map((v,i)=>({variant:["reference","noDecay","impact","abc","rays","noDiffusion","doubleA","shortB"][i],...one(v)})));
const w=L.preset("wangPair");
write("wang-limit",[1,2].map(quality=>{
 const r=X.run({...w,quality});
 return {...X.summary(r),edge:r.phase.wave.edgeFraction,step_rad:r.phase.wave.maxPhaseStep};
}));
fs.writeFileSync("data/rev23.json",JSON.stringify(table,null,2)+"\n");
console.log("2.3 series",Object.keys(table).length,"rows",Object.values(table).reduce((a,b)=>a+b.length,0));
