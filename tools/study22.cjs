"use strict";
const fs=require("node:fs"),path=require("node:path"),X=require("../src/experiment.js"),A=require("../src/evidence.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
const table={},write=(key,data)=>{table[key]=data;fs.writeFileSync("data/"+key+".csv",X.csv(data)+"\r\n")};
function calc(name,extra={}){
 const p={...L.preset(name),...extra},r=X.run(p);
 return {...X.summary(r),x_nm:p.manualZ*1000,tox_nm:p.tox,offset_um:p.offset,body:p.bodyMode,
   Qtotal_fC:r.electrical.integral,phaseStep_rad:r.phase.wave?.maxPhaseStep??null,edge:r.phase.wave?.edgeFraction??null};
}
const names=["mos1550","mosInterface","mosVolume"];
for(const key of names)fs.writeFileSync("examples/"+key+".json",JSON.stringify({format:"MOS-Studio/2",version:"2.2",params:L.preset(key)},null,2)+"\n");
write("sites1550",A.sites);
write("satellite1550",A.contrast);
write("seed1550",A.seeds);
write("mos22",names.map(name=>({name,...calc(name)})));
write("mechanisms",["oxide","interface","volume","neutral","all"].map(name=>({name,...calc("mosInterface",{
 deltaOx:["oxide","all"].includes(name)?1.5e11:0,deltaDit:["interface","all"].includes(name)?3e11:0,
 charge:name==="neutral"?0:-.08,manualN:["volume","neutral","all"].includes(name)?2e17:0})})));
write("mos_depth",[4,9,15,25,40,65,90,120,160,250,500].map(x=>calc("mosInterface",{manualZ:x/1000,deltaOx:0,deltaDit:0})));
write("mos_oxide",[3,5,7,10,15].map(tox=>calc("mosInterface",{tox})));
write("mos_mesh",names.flatMap(name=>[1,2,3].map(quality=>({name,...calc(name,{quality})}))));
write("mos_charge",["tied","floating"].flatMap(bodyMode=>[0,.3,.75,1.5,3].map(offset=>calc("mos1550",{offset,bodyMode}))));
write("mos_duration",[.2,.43,.8,2,10,100,1000,10000].map(width=>calc("mos1550",{width})));
write("mos_contrast",[-20,0,20].flatMap(satDelay=>[0,.017,.05].map(satContrast=>({satDelay,satContrast,...calc("mosVolume",{satDelay,satContrast})}))));
write("tpa_weak",["rays","wave"].flatMap(propagation=>[.001,.002,.035,.15,1,3].map(energy=>{
 const p={...L.preset("mos1550"),propagation,energy,focus:20,stack:"bulk",bodyMode:"tied",alpha:0,parasitic:0};
 const b=L.beam(p),r=L.simulate(p),z=b.zr*(Math.atan(p.focus*1e-6/b.zr)+Math.atan((p.depth-p.focus)*1e-6/b.zr));
 const weak=b.beta*(b.energy*b.eff)**2*Math.sqrt(2*Math.log(2)/Math.PI)*z/(2*b.photon*Math.PI*b.waist**2*p.width*1e-12);
 return {propagation,energy_nJ:energy,weak,pairs:r.generated,error_pct:100*(r.generated/weak-1),peak_cm3:r.peaks.nMax.peak,step_rad:r.phase.wave?.maxPhaseStep??null,edge:r.phase.wave?.edgeFraction??null};
})));
fs.writeFileSync("data/rev22.json",JSON.stringify(table,null,2)+"\n");
console.log("2.2 datasets",Object.values(table).reduce((a,b)=>a+b.length,0));
