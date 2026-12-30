"use strict";
const fs=require("node:fs");
const {object,camera}=require("../src/microscope.js");
const {file}=require("./capture35.cjs");
const {save}=require("./coefficients35.cjs");
const {load}=require("./collect35.cjs");
function main(){
 const {summary,planes}=JSON.parse(fs.readFileSync(file,"utf8"));
 const seed=load("seed");
 if(planes.length!==2||Math.abs(summary.Tmax_K-seed.summary.Tmax_K)>1e-6)throw Error("Seed mismatch");
 const images=[],lines=[];
 for(const raw of planes){
   for(const [size,pitch] of [[256,.5],[512,.25],[512,.5]]){
     const obj=object(raw,size,pitch);
     for(const [NA,offset] of size===256?[[.4,0],[.4,-5],[.4,5],[.4,-15],[.4,15],[.25,0],[.6,0]]:[[.4,0]]){
       const {summary,axial}=camera(obj,NA,offset);
       images.push({time_ps:raw.time,...summary});
       if(size===256)for(const v of axial)lines.push({time_ps:raw.time,NA,offset,...v});
     }
   }
 }
 save("image35",images);save("line35",lines);
 console.table(images.map(v=>[v.time_ps,v.size,v.pitch,v.NA,v.focus_um,v.minimum,v.zMin]));
}
if(require.main===module)main();
