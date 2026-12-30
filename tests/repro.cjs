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
const radiation=process.argv.includes("--radiation");
const files=radiation?["radiation","photo","emission","slab","oxide","photon","tct","scan","track32-front","track32-rear","ramo32-front","ramo32-rear"]
  .map(k=>"data/"+k+(k.includes("32-")?"":"32")+".csv"):["data/rev22.json","data/rev23.json","data/rev24.json","data/rev25.json"];
function parse(text){
 if(!radiation)return JSON.parse(text);
 return text.trim().split(/\r?\n/).map((line,i)=>i===0?line:line.split(",").map(v=>v?JSON.parse(v):null));
}
for (const file of files) {
  const expected=parse(execFileSync("git",["show","HEAD:"+file],{encoding:"utf8",maxBuffer:8000000}));
  const actual=parse(fs.readFileSync(file,"utf8"));
  verify(expected,actual,file);
  console.log("Reproduced all series in "+file);
}
