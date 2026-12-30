"use strict";
const fs=require("node:fs"),path=require("node:path");
const X=require("../src/experiment.js"),L=globalThis.Laser;
function sample(name){
 const {params}=require("../examples/"+name+".json");
 const r=X.run({...L.preset(params.type),...params});
 const v=X.summary(r),curve=globalThis.Device.iv(r);
 return ["transfer","out"].flatMap(kind=>curve[kind].map(row=>({
    name,kind,x:row.x,before:row.before,during:row.during,after:row.after,delta:row.delta,photo:row.photo,
    vd:r.p.vd,vg:r.p.vg,energy_nJ:v.energy_nJ,width_ps:v.width_ps,VT0_V:v.VT0_V,
    VT1_V:v.VT1_V,mu0:v.mu0_cm2_Vs,mu1:v.mu1_cm2_Vs,peak_ps:v.peak_ps
 })));
}
if(require.main===module){
 const curves=["mos1550","mosVolume","mosInterface"].flatMap(sample);
 fs.writeFileSync(path.join(__dirname,"../data/device33.csv"),X.csv(curves)+"\r\n");
}
module.exports={sample};
