"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const {compare,writing,suppression}=require("../tools/convergence32.cjs");
const field={name:"reference",Tmax_K:400,zT_um:300,heatCenter_um:295,heatQ50_um:296,
  absorbed_nJ:200,A_nJ:140,B_nJ:400,delay_ps:20,status:2,balance:1e-8,Vvalid_um3:.011};
test("Localization and temperature rise have separate acceptance criteria",()=>{
 assert.ok(compare(field,{...field,heatCenter_um:296}).admissible);
 for(const change of [{zT_um:298},{Tmax_K:406},{absorbed_nJ:205},{heatQ50_um:294},{balance:1e-5}]){
   assert.equal(compare(field,{...field,...change}).metricsPass,false);
 }
 const rejected=compare(field,{...field,status:3});
 assert.equal(rejected.metricsPass,true);assert.equal(rejected.admissible,false);
 assert.throws(()=>compare(field,{...field,B_nJ:700}));
});
test("Invalid and everywhere-zero volumes cannot demonstrate suppression",()=>{
 const rows=[field,...[-10,-4,-2,10].map(delay_ps=>({...field,name:"delay"+delay_ps,
   B_nJ:700,delay_ps,Vvalid_um3:Math.abs(delay_ps)===10?.01:0}))];
 assert.equal(suppression(rows),true);
 assert.equal(suppression(rows,[0,2,4]),null);
 assert.equal(suppression(rows.map(v=>({...v,Vvalid_um3:0}))),null);
 assert.equal(writing({...field,Vvalid_um3:null}),null);
 assert.equal(writing({...field,status:3,Vvalid_um3:0}),null);
 assert.equal(suppression([{...field,status:3},...rows.slice(1)]),null);
 rows[2].Vvalid_um3=.01;
 assert.equal(suppression(rows),false);
});
