"use strict";
const {save}=require("./collect37.cjs");
const F=require("../src/focus.js"),M=require("../src/mos2d.js");
const rows=[],profile=[],targeting=[],box=[],shape=[];
for(const [stack,top_nm,bottom_nm] of [["soi",40,80],["bulk",360,440]]){
 const device={stack,nz:40,nx:10,access:4};
 for(const [name,light] of [
   ["ir",{waist_um:1.63}],["tight",{waist_um:.85}],["front",{side:"front",waist_um:.85}],
   ["visible",{lambda_nm:532,energy_pJ:.01,side:"front",waist_um:.85}],
   ["short",{lambda_nm:1064,energy_pJ:1,side:"front",waist_um:.85}],
   ["dual",{waist_um:1.63,energy_pJ:20,second:{waist_um:.85,energy_pJ:35,fwhm_ps:.2},delay_ps:0}]
 ]){
   const key=stack+"_"+name,which=name==="dual"?"second":"first";
   const cfg={device,light:{...light,quadrature:6},target:{which,top_nm,bottom_nm,
     from_um:-4,to_um:4,samples:33,jitter_um:.25,metric:"inside"}};
   const v=F.scan(cfg);
   for(const a of v.points)rows.push({name:key,...a});
   const inside=v.summary.best;
   const byShare=v.points.filter(r=>r.valid).sort((a,b)=>b.share-a.share)[0];
   const span=k=>Math.max(...v.points.map(r=>r[k]))-Math.min(...v.points.map(r=>r[k]));
   if(!inside||!byShare)throw Error(key);
   const max=v.depth.reduce((a,b)=>a+b.targetPairs,0);
   if(Math.abs(max-inside.inside)>1e-8)throw Error("Focal normalization");
   targeting.push({name:key,top_nm,bottom_nm,at_um:inside.focus_um,inside:inside.inside,share:inside.share,
     total:inside.total,worst:inside.worst,z10_nm:inside.z10_nm,z90_nm:inside.z90_nm,
     center_nm:inside.center_nm,peak_nm:inside.peak_nm,centerSpan_nm:span("center_nm"),peakSpan_nm:span("peak_nm"),
     biggestShare:byShare.share,atShare_um:byShare.focus_um});
   for(const a of v.depth)profile.push({name:key,...a});
   console.log(key,inside.focus_um,span("center_nm"),inside.share);
 }
 for(const s of ["gauss","ring","super","flat","inverse"])for(const quadrature of [4,8,12,16,24]){
   const v=M.simulate({mode:"optics",device:{stack,nx:8,nz:10,access:3},
     light:{quadrature,shape:s,waist_um:.6,offset_um:.2}});
   const o=v.report.optics;
   shape.push({stack,shape:s,quadrature,pairs:o.born,peak_cm3:o.peak_cm3,boundTPA:o.boundTPA});
 }
}
for(let box_nm=10;box_nm<=750;box_nm+=5){
 const v=M.simulate({mode:"optics",device:{stack:"soi",box_nm,nx:6,nz:10,access:2},light:{quadrature:5}});
 const o=v.report.optics;
 box.push({box_nm,pairs:o.born,charge_fC:o.charge_fC,R:o.R,T:o.T,field:o.peakFieldFactor});
}
save("focus",rows);save("focal",targeting);save("profile",profile);
save("box",box);save("aperture",shape);
