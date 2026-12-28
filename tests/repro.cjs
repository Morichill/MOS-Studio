"use strict";
// Compare regenerated results to the committed revision, allowing libm differences.
const {execFileSync}=require("node:child_process");
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
process.chdir(path.join(__dirname,".."));
function verify(a,b,key){
 if(a!==null&&typeof a==="object"){
   assert.deepEqual(Object.keys(a),Object.keys(b),key);
   for(const k of Object.keys(a))verify(a[k],b[k],key+"."+k);
 }else if(typeof a==="number"){
   assert.ok(Number.isFinite(b)&&Math.abs(a-b)<=1e-10+1e-6*Math.abs(a),key+" changed: "+a+" => "+b);
 }else assert.equal(b,a,key);
}
for (const file of ["data/rev22.json","data/rev23.json","data/rev24.json","data/rev25.json"]) {
  const expected=JSON.parse(execFileSync("git",["show","HEAD:"+file],{encoding:"utf8",maxBuffer:8000000}));
  const actual=JSON.parse(fs.readFileSync(file,"utf8"));
  verify(expected,actual,file);
  console.log("Reproduced all series in "+file);
}
