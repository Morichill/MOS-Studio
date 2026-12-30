"use strict";
const path=require("node:path"),fs=require("node:fs");
const dir=path.resolve(process.argv[2]||".");
const X=require(dir+"/src/experiment.js"),L=globalThis.Laser;
const results={};
for(const name of ["mosInterface","mosVolume","igbt","power"]){
 for(const source of ["front","back"]){
  const r=X.run({...L.preset(name),quality:1,source});
  results[name+source]={summary:X.summary(r),profiles:r.profiles};
 }
}
const bytes=JSON.stringify(results);
if(process.argv[3])fs.writeFileSync(process.argv[3],bytes);
console.log("Eight summaries and profiles",require("node:crypto").createHash("sha256").update(bytes).digest("hex"));
const p={...L.preset("mosVolume"),quality:3};
const n=4000;
const g={nz:n,back:p.depth*1e-6,dz:new Float64Array(n).fill(p.depth*1e-6/n),x:Float64Array.from({length:n},(_,i)=>(i+.5)*p.depth*1e-6/n)};
const profile=Float64Array.from(g.x,x=>Math.exp(-x*1e6)*1e16),base=globalThis.Device.gate(p);
const samples=[];
for(let j=0;j<7;j++){
 const start=performance.now();
 for(let i=0;i<60;i++)globalThis.MosPhysics.make(p,g,profile,true,base);
 samples.push((performance.now()-start)/60);
}
console.log("ms / MOS projection + solve",samples.sort((a,b)=>a-b)[3]);