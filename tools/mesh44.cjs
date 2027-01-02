"use strict";
const fs=require("node:fs"),path=require("node:path");
const {setup}=require("./grid43.cjs"),{write}=require("./study41.cjs");
const input=require("../examples/oxygen44.json");
const keys="quality refinement nz nr nt removed_pct peak_um share_pct selective corePpmN corePpmP delta_mV peak_K".split(" ");
const tests={
 one:[1],two:[2],three:[3],four:[4],
 axial:[2,{axial:2}],radial:[2,{radial:2}],time:[2,{temporal:2}],
 device:[2,{},3],coarse:[2,{},1],kinetics:[2,{},2,320],time8:[2,{temporal:4}],
};
function run(name){
 const [refinement,opt={},quality=input.quality,steps]=tests[name];
 const p={...input,quality,refinement};
 const {h,g,run}=setup(p,opt),m=run(p.survival,steps,true);
 const r={name,...p,...m,rays:h.g.rays,beam_nJ:h.check.absorbed_nJ,
   cellR_nm:h.g.R[1]*1e9,cellZ_nm:h.g.dz[h.peakZ]*1e9,pairs_cm3:h.check.peakPairs_cm3,
   phaseStep:h.check.maxPhaseStep,drude:h.check.drude_rad,tail_K:h.check.residualTemperature_K};
 const folder=path.resolve(__dirname,"../.build/mesh44");
 fs.mkdirSync(folder,{recursive:true});
 fs.writeFileSync(path.join(folder,name+".json"),JSON.stringify(r));
 console.log(name,keys.map(k=>r[k]).join(" "),r.cellR_nm,r.cellZ_nm,r.phaseStep,r.tail_K);
 return r;
}
function augment(r){
 const initial=r.chargedInitial_cm3/r.voMinus;
 return {...r,...require("../src/mobility44.js").evaluate(r,initial,r)};
}
function collect(tableOnly=false){
 const cases=Object.keys(tests);
 const records=(tableOnly?cases.slice(0,4):cases).map(name=>augment(JSON.parse(fs.readFileSync(path.resolve(__dirname,"../.build/mesh44/"+name+".json")))));
 const out=records.slice(0,4).map(r=>Object.fromEntries([...keys,"atomPpmN","atomPpmP"].map(k=>[k,r[k]])));
 write("mesh44",out);
 if(!tableOnly)write("meshDetails44",records);
}
if(require.main===module){
 for(const name of process.argv.length>2?process.argv.slice(2):[...Object.keys(tests),"collect"])
   if(name==="collect"||name==="preview")collect(name==="preview");else run(name);
}
module.exports={tests,keys,run,collect,augment};
