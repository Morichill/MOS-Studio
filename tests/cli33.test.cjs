"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const root=path.join(__dirname,"..");
const read=require("../tools/study-table.cjs");
const {windowCheck}=require("../src/localization.js");
function bundle(t){
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"MOS 2.13 тест "));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const file=path.join(dir,"MOS-Solve.cjs");
 fs.copyFileSync(path.join(root,"MOS-Solve.cjs"),file);
 return {dir,run:(...args)=>spawnSync(process.execPath,[file,...args],{cwd:dir,encoding:"utf8",timeout:120000})};
}
test("Portable calculator reports a positive control before indicating missing marks",t=>{
 const {dir,run}=bundle(t);
 const example=path.join(root,"examples","record33.json");
 const r=run("record",example,"run");
 assert.equal(r.status,0,r.stderr);
 const text=fs.readFileSync(path.join(dir,"run","summary.json"),"utf8");
 const data=JSON.parse(text);
 assert.equal(data.positive.record,1);assert.deepEqual(data.zeros,[-4,-2]);
 assert.notEqual(run("record",example,"run").status,0);
 assert.equal(fs.readFileSync(path.join(dir,"run","summary.json"),"utf8"),text);
 assert.notEqual(run("record",path.join(root,"examples","field33.json"),"bad").status,0);
 assert.equal(fs.existsSync(path.join(dir,"bad")),false);
});
test("Portable convolution uses both embedded profiles and the independent 400 nJ control",t=>{
 const {dir,run}=bundle(t);
 const example=path.join(root,"examples","record33.json");
 const result=run("memory",example,"run");
 assert.equal(result.status,0,result.stderr);
 const data=JSON.parse(result.stdout);
 assert.deepEqual(data.zeros,[-4,-2]);assert.equal(data.outsideProfiles,false);
 const reference=read("sites33").filter(r=>r.grid==="joint"&&r.shape===700);
 const lines=fs.readFileSync(path.join(dir,"run","response.csv"),"utf8").trim().split(/\r?\n/);
 const column=lines.shift().split(",").indexOf("score");
 assert.equal(lines.length,12);
 for(const [i,row] of reference.entries())
   assert.ok(Math.abs(+lines[i].split(",")[column]-row.score)<1e-10);
 fs.writeFileSync(path.join(dir,"wrong.json"),'{"ps":11}');
 assert.notEqual(run("memory","wrong.json","bad").status,0);
});
test("Browser-free device solution exports all three current states on both sweeps",t=>{
 const {dir,run}=bundle(t);
 const result=run("device",path.join(root,"examples","mos1550.json"),"КНИ");
 assert.equal(result.status,0,result.stderr);
 const r=JSON.parse(result.stdout);
 assert.ok(r.energy_error<1e-6&&r.heat_error<1e-6&&r.pair_error<1e-6);
 for(const file of ["transfer","output"]){
   const lines=fs.readFileSync(path.join(dir,"КНИ",file+".csv"),"utf8").trim().split(/\r?\n/);
   assert.equal(lines.length,62);
   const v=read("device33",366).filter(v=>v.name==="mos1550"&&v.kind===(file==="transfer"?file:"out"));
   for(let j=0;j<v.length;j++){
     const a=lines[j+1].split(",").map(Number);
     for(const [i,key] of ["x","before","during","after","delta","photo"].entries())
       assert.ok(Math.abs(a[i]-v[j][key])<1e-10);
   }
 }
});
test("Two-port CLI actually runs without a browser or Node packages",t=>{
 const {dir,run}=bundle(t);
 const p={end:310,nt:6,tail:0,dr:.4,dz:2,vector:false,outer:85,A:1,B:2,bidirectional:true,selfConsistent:true};
 fs.writeFileSync(path.join(dir,"in.json"),JSON.stringify(p));
 const r=run("field","in.json","field");
 assert.equal(r.status,0,r.stderr);
 const v=JSON.parse(r.stdout);
 const view=fs.readFileSync(path.join(dir,"field","view.csv"),"utf8").trim().split(/\r?\n/);
 assert.equal(view.length,v.nz+1);
 assert.ok(view[0].endsWith("Tmax_K,zT_um,edgeRatio"));
 assert.ok(v.balance<1e-6&&v.reflected_pJ>0&&v.Tmax_K>300);
 assert.ok(v.iterations>=2&&v.defect<1e-6);
 assert.equal(v.nonthermal.volume_um3,0);
 const centres=fs.readFileSync(path.join(dir,"field","centres.csv"),"utf8").trim().split(/\r?\n/);
 assert.equal(centres.length,v.nz+1);
 assert.ok(centres.slice(1).some(row=>Number(row.split(",")[1])>0));
});
test("Thermal cells beyond the matched port do not mask a clipped maximum",()=>{
 const g={nr:2,k:8,z:[0,1e-6,2e-6,3e-6],depth:8e-6,pump:{start:1,sizes:[1,1],right:2.5e-6}};
 const heat=[0,0,50,5,0,49,1,1];
 assert.equal(windowCheck(g,heat).truncated,true);
 heat[5]=0;assert.equal(windowCheck(g,heat).truncated,false);
 heat[5]=70;g.depth=2.5e-6;
 assert.equal(windowCheck(g,heat).truncated,false);
 assert.equal(windowCheck(g,new Array(8).fill(0)).margin_um,null);
});
