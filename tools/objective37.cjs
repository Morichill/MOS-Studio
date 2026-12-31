"use strict";
const J=require("../src/junction.js"),I=require("../src/illumination.js");
const {save}=require("./collect37.cjs");
const {rf,spot}=require("./cases37.cjs");
const box=[],sweep=[],control=[];
function optical(device,light){
 const p=J.settings({nx:8,access:3,nz:10,...device});
 const v=I.illuminate(p,J.makeGrid(p),I.settings({objective:"vector",quadrature:6,...light})).report;
 return {R:v.objective?.A.reflection??v.R,T:v.objective?.A.transmission??v.T,born:v.born,
    local_cm3:v.local_cm3,boundTPA:v.boundTPA,phase:v.phaseEstimate};
}
for(let box_nm=10;box_nm<=750;box_nm+=5){
 const p={box_nm};
 const base=optical(p,{objective:"paraxial"});
 const cw=optical(p,{}),wide=optical(p,{spectralNodes:15});
 const tight=optical(p,{waist_um:.65,spectralNodes:9});
 box.push({box_nm,plane:base.born,mono:cw.born,spectral:wide.born,tight:tight.born,
   Rplane:base.R,Rmono:cw.R,Rspec:wide.R,Rtight:tight.R});
 if(box_nm%50===0)console.log("BOX",box_nm);
}
for(const [id,p,l] of [
 ["soi",{},{}],["bulk",{stack:"bulk"},{}],["tight",{},{waist_um:.65}],
 ["metal",{...rf,film_nm:60},{...spot,cap_n:2,cap_k:4}],["rf",rf,spot]
]){
 for(const [type,options] of Object.entries({
   plane:{objective:"paraxial"},circular:{},parallel:{polarization:"x"},normal:{polarization:"y"},
   monoFine:{angleOrder:48,radialSamples:64,quadrature:12},spectrum9:{spectralNodes:9},
   spectrum15:{spectralNodes:15},spectrum25:{spectralNodes:25},lowNA:{pupilNA:.45},
   highNA:{pupilNA:.95},negative:{sphericalWaves:-.5},positive:{sphericalWaves:.5}
 })){
   sweep.push({id,type,...optical(p,{...l,...options})});
 }
 for(const [name,opts] of [
   ["base",{}],["angles",{angleOrder:48}],["radius",{radialSamples:64}],
   ["volume",{quadrature:12}],["depth",{nz:24}],["space",{nx:20,access:6,nz:24,quadrature:12}],
   ["joint",{nx:20,access:6,nz:24,quadrature:12,angleOrder:48,radialSamples:64}]
 ]){
   const {angleOrder=24,radialSamples=32,quadrature=6,...mesh}=opts;
   control.push({id,name,...optical({...p,...mesh},{...l,angleOrder,radialSamples,quadrature})});
 }
}
save("objective",sweep);save("coherence",box);save("pupil-grid",control);
