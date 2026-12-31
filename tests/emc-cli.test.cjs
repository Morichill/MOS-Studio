"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os"),cp=require("node:child_process");
const input=require("../examples/smoke38.json");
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
