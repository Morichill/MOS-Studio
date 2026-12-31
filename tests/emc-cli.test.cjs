"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os"),cp=require("node:child_process");
const input=require("../examples/smoke38.json");
test("Every distributed EMC input selects a supported device, integration scheme and continuation",()=>{
 const catalog=require("./examples38.cjs"),names=Object.keys(catalog).sort();
 const dir=path.join(__dirname,"../examples");
 A.deepEqual(fs.readdirSync(dir).filter(v=>/(38|39)\.json$/.test(v)).sort(),names);
 for(const name of names){
   const cfg=require("../examples/"+name);
   if(catalog[name]==="decay"){
     require("../src/decay.js").validate(cfg);
     continue;
   }
   A.equal(catalog[name],"emc");
   const {replicas,continuation,...raw}=cfg;
   const options=require("../src/emc.js").settings(raw);
   A.equal(options.device.stack,"soi");A.equal(options.device.body,"floating");
   if(replicas)require("../src/replicas.js").plan(cfg);
   if(continuation)require("../src/relax.js").settings(continuation,options);
 }
});
test("Repeated EMC rejects incompatible plans, budgets, and allocations",()=>{
 const {plan}=require("../src/replicas.js");
 for(const replicas of [null,1,[1],{count:1},{count:2,workers:3},{count:20},{count:3,worker:2}]){
   A.throws(()=>plan({...input,replicas}));
 }
 const v=plan(require("../examples/repeat38.json"));
 A.deepEqual(v.seeds,[2027,33811,87383,102251]);
 const wrap=plan({...input,emc:{...input.emc,seed:4294967295},replicas:{count:12}});
 A.equal(new Set(wrap.seeds).size,12);A.ok(wrap.seeds.every(v=>v>0&&v<=4294967295));
 const {critical}=require("../src/replicas.js");
 A.equal(critical[12],2.2009852);
 A.ok(critical.slice(3).every((v,i)=>v<critical[i+2]));
});
test("Portable replica ensemble gives identical tables with one or two workers",t=>{
 const wd=fs.mkdtempSync(path.join(os.tmpdir(),"mos-ensemble-"));
 t.after(()=>fs.rmSync(wd,{recursive:true,force:true}));
 const exe=path.join(wd,"solver.cjs");
 fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),exe);
 for(const workers of [1,2]){
   const v={...input,light:{...input.light,energy_pJ:7},emc:{...input.emc,end_ps:.51,relax_ps:0,
     integrator:"split",pairs:"mobile",minPhoto:1},replicas:{count:2,workers},continuation:{end_ps:.51+1}};
   fs.writeFileSync(path.join(wd,"start.json"),JSON.stringify(v));
   const r=cp.spawnSync(process.execPath,[exe,"emc","start.json","r"+workers],{cwd:wd,
      windowsHide:true,encoding:"utf8",timeout:120000});
   A.equal(r.status,0,r.stderr);
 }
 const read=(n,name)=>fs.readFileSync(path.join(wd,"r"+n,name),"utf8");
 for(const name of ["trace","metrics","fields","relaxation","valleys","replicas"]){
   const csv=read(1,name+".csv");
   A.equal(csv,read(2,name+".csv"));A.doesNotMatch(csv,/NaN|undefined|Infinity/);
 }
 const r=JSON.parse(read(2,"summary.json"));
 A.equal(r.replicas,2);
 A.ok(r.peak_mA<=r.peakMean_mA+1e-12&&r.peakHalf_mA>0);
 A.ok(r.continuation.finalHalf_fC>=0&&r.replicaPlan.workers===2);
 A.equal(read(1,"replicas.csv").trim().split(/\r?\n/).length,3);
});
test("Standalone EMC bundle writes a portable experiment and refuses to replace it",t=>{
 const wd=fs.mkdtempSync(path.join(os.tmpdir(),"mos-emc-"));
 t.after(()=>fs.rmSync(wd,{recursive:true,force:true}));
 const exe=path.join(wd,"solver.cjs");
 fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),exe);
 const launch=()=>cp.spawnSync(process.execPath,[exe,"emc","pulse.json","out"],
   {cwd:wd,timeout:120000,encoding:"utf8",windowsHide:true});
 const json=name=>JSON.parse(fs.readFileSync(path.join(wd,"out",name+".json"),"utf8"));
 const shape={...input,continuation:{end_ps:1.04}};
 fs.writeFileSync(path.join(wd,"pulse.json"),JSON.stringify(shape));
 const p=launch();A.equal(p.status,0,p.stderr);
 const result=json("summary");
 A.deepEqual(json("input"),shape);A.equal(result.groups,1);A.ok(result.pairs>100000);
 A.equal(result.continuation.end_ps,1.04);A.ok(result.errorParticles<1e-4);
 for(const key of ["trace","metrics","valleys","fields","relaxation"]){
   const lines=fs.readFileSync(path.join(wd,"out",key+".csv"),"utf8").trim().split(/\r?\n/);
   A.ok(lines.length>1);A.ok(lines.every(row=>!row.match(/NaN|Infinity|undefined/)));
 }
 const again=launch();A.notEqual(again.status,0);
 A.deepEqual(json("summary"),result);
});
