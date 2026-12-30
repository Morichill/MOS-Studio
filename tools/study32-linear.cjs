"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),linearPupil=require("./pupil-control.cjs");
const rows=[];
for(const [gridZ,gridR] of [[1,2],[1,3],[1,4],[2,3],[2,4],[3,4],[4,4]]){
 const L=globalThis.Laser,p={...L.preset("wangPupil"),gridZ,gridR};
 const grid=L.mesh(p,L.beam(p));
 for(const [pumpPade,pumpDiffraction] of [[false,Math.ceil(8/gridZ)],[true,1],[true,2],[true,4]]){
   const name=[gridZ,gridR,pumpPade?"pade":"cn",pumpDiffraction].join("-");
   rows.push({...linearPupil(name,{gridZ,gridR,pumpRadial4:true,pumpPade,pumpDiffraction},grid),pade:+pumpPade});
 }
}
fs.writeFileSync(path.resolve(__dirname,"../data/linear32.csv"),X.csv(rows)+"\r\n");
console.log("Linear comparisons",rows.length);
