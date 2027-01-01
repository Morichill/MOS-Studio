"use strict";
// Rebuild the electrical controls and the non-calibrated dose sensitivity series.
const fs=require("node:fs"),path=require("node:path");
const S=require("../src/igbt.js"),X=require("../src/experiment.js");
const write=(k,rows)=>fs.writeFileSync(path.join(__dirname,"..","data",k+".csv"),X.csv(rows)+"\r\n");
const example=name=>require("../examples/"+name+"40.json");
const impact=[];
function record(name,params){
 const {summary,tables}=S.simulate(params),{parameters:c,channelBreakEven:inv,optical:o}=summary;
 const [r,d,b]=tables.metrics;
 for(const v of tables.metrics)impact.push({name,quality:c.quality,center_um:c.center_um,capture_cm2:c.capture_cm2,
   current_Acm2:c.current_Acm2,side:c.side,energy_nJ:c.mode==="laser"?c.energy_nJ:0,
   pulses:c.pulses,ps:c.width_ps,waist_um:c.waist_um,gatePeak_cm3:summary.channelPeak_cm3,
   cells:summary.cells,axis_cm3:o?.maxLocal_cm3??0,T_K:o?.maxTemperature_K??300,
   opticalResidual:o?Math.max(...Object.values(o.check)):0,...v,
   delta_mV:1000*(v.Vce_V-r.Vce_V),dQ_pct:100*(v.Q_uCcm2/r.Q_uCcm2-1),
   requiredMu:inv.minimumMu??"",requiredFraction:inv.minimumRecovery??""});
 console.log(name,c.quality,d.Vce_V.toFixed(5),b.Vce_V.toFixed(5),b.t10_ns.toFixed(2));
 return tables;
}
for(const name of ["igbt","joint","channel"]){
 for(const quality of [1,2,3]){
   const tables=record(name,{...example(name),quality});
   if(quality===2&&name==="igbt")for(const [k,v] of Object.entries(tables))write("igbt40-"+k,v);
   if(quality===2&&name==="joint")write("joint40",tables.mechanisms);
 }
}
for(const center_um of [20,80,240,300,330])record("position",{center_um});
for(const current_Acm2 of [20,50,150,200,300])record("bias",{...example("joint"),current_Acm2});
for(const chargedFraction of [-1,1])record(chargedFraction>0?"positive":"negative",{...example("channel"),chargedFraction});
for(const capture_cm2 of [0,5e-17,1.1e-16,2e-16])record("capture",{...example("joint"),capture_cm2});
for(const quality of [1,2,3])record("laser",{mode:"laser",quality});
for(const [name,settings] of Object.entries({
 rear:{side:"back"},wide:{waist_um:2.8},weak:{energy_nJ:.75},long:{width_ps:2},
 repeated:{pulses:10},shallow:{center_um:.018},stop:{side:"back",center_um:330}
}))record(name,{mode:"laser",...settings});
write("impact40",impact);
const scan=example("scan"),joint=S.sweep(scan).tables.frontier;
write("frontier40",joint);
write("base40",S.sweep({...scan,config:{...scan.config,extraGate_cm3:0}}).tables.frontier);
console.log("Profiles per series:",joint.length);
