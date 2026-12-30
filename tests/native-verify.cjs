"use strict";
const path=require("node:path"),fs=require("node:fs"),assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const W=require("../tools/wang-analysis.cjs");
function exported(file){
 const [head,...rows]=fs.readFileSync(path.join(process.argv[2],file+".csv"),"utf8").trim().split(/\r?\n/);
 const names=head.split(",");
 return rows.map(text=>{
   const values=text.split(",");
   return Object.fromEntries(names.map((k,i)=>[k,values[i]]));
 });
}
for(const [id,ref] of [["record",W.record().scan],["memory",read("sites33").filter(r=>r.grid==="joint"&&r.shape===700&&r.delay_ps!==20)]]){
 const rows=exported(id);
 assert.equal(rows.length,801);assert.equal(ref.length,11);
 for(const point of ref){
   const actual=rows.find(v=>Number(v.delay_ps)===point.delay_ps);
   assert.equal(Number(actual.record),point.record);
   assert.ok(Math.abs(Math.max(actual.bare,actual.seed)-point.score)<2e-6);
 }
}
const axis=exported("depth"),run=read("march33").find(r=>r.name==="closedJoint");
assert.equal(axis.length,run.nz);
assert.equal(Math.max(...axis.map(v=>+v.T_K)),run.Tmax_K);
const iv=exported("iv"),model=read("device33").filter(v=>v.name==="mosVolume"&&v.kind==="transfer");
assert.equal(iv.length,61);
for(const [i,v] of iv.entries()){
 for(const k of ["before","during","after","x"])assert.equal(+v[k],model[i][k]);
}
const imported=exported("import");
const before=fs.readFileSync(path.join(process.argv[3],"profile.csv"),"utf8").trim().split(/\r?\n/);
const keys=before.shift().split(",");
assert.equal(imported.length,before.length);
for(const [i,line] of before.entries()){
 for(const [j,x] of line.split(",").entries())assert.equal(+imported[i][keys[j]],+x);
}
console.log("Native outputs verified: 4 views, 2 observation models, device currents and CLI import.");
