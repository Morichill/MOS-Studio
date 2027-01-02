"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs"),{compare}=require("../tools/check44.cjs");
const R=require("../src/radial44.js"),M=require("../src/mobility44.js");
const input=require("../examples/oxygen44.json");
test("44: the 338 nJ solution survives separate axial and finite-area checks",()=>{
 const ref=require("../examples/oxygen44-axis.json"),{score}=require("../tools/axis44.cjs");
 const data=read("axis44",36),rows=read("oxygen44-axis-metrics",6);
 const main=rows.at(-1),byLevel=i=>data.filter(r=>r.energy_nJ===ref.energy_nJ&&r.pulses===ref.pulses&&r.refinement===i);
 assert.equal(ref.bind_eV,1);
 assert.equal(ref.refinement,3);
 assert.equal(byLevel(1)[2].selective,0);
 for(const i of [2,3,4]){
   const group=byLevel(i),[axis,small,disk]=group;
   assert.ok(score(group)>50);
   assert.ok(axis.axis===1&&axis.initialCount<1&&axis.targetCount<1);
   assert.ok(small.selective&&disk.selective);
   assert.ok(group.every(r=>r.center_pct>50&&r.share_pct>50&&r.peak_K<1100&&r.surface_K<506));
   if(i===3)for(const k of ["VO","VO2","newVO","O","atomSPpmN","atomSPpmP","removed_pct","share_pct"])
     assert.ok(Math.abs(main[k]-disk[k])<1e-8*Math.max(1,Math.abs(main[k])),k);
 }
 assert.ok(main.delta_mV<0&&main.flags.includes("STRONG_EXCITATION"));
 assert.ok(Math.abs(byLevel(3)[2].removed_pct-byLevel(4)[2].removed_pct)<.5);
 const yields=read("yieldAxis44",11),migration=read("barrier44",4);
 assert.ok([...yields,...migration].every(r=>r.bind_eV===1&&r.reverseScale===1&&r.energy_nJ===338));
 assert.ok(yields[5].removed_pct>50&&yields[6].removed_pct<50);
 assert.ok(Math.abs(yields[2].removed_pct-main.removed_pct)<1e-8);
 assert.ok(Math.abs(migration[1].removed_pct-byLevel(2)[2].removed_pct)<1e-8);
 assert.ok(migration.every(r=>r.peak_K===migration[0].peak_K));
 assert.ok(migration[2].removed_pct<20&&migration[3].removed_pct<0);
});
test("44: nonlocal s-projection at 338 and 345 nJ is cross-checked for two bases and two crystal sizes",()=>{
 const all=read("projector44",192);
 for(const energy of [338,345]){
   const selected=all.filter(x=>x.energy_nJ===energy&&x.refinement===4);
   assert.equal(selected.length,12);
   for(const basis of ["atomPotential44","atomDouble44","atomFine44","atomLarge44"]){
     const [local,check,proj]=selected.filter(x=>x.basis===basis);
     assert.equal(proj.model,"projectors");
     for(const k of ["atomPpmN","atomPpmP"]){
       assert.ok(Math.abs(local[k]-check[k])<1e-3);
       assert.ok(proj[k]>0&&proj[k]<20);
     }
   }
 }
});
test("44: area averaging and defect production give independent limits on selectivity",()=>{
 const disks=read("disk44",26);
 for(const [name,r] of [["yield44",read("meshDetails44",11)[1]],["yieldHot44",read("hot44",5)[2]]]){
   const selected=disks.filter(x=>x.energy_nJ===r.energy_nJ);
   assert.equal(selected.length,13);
   const disk=selected.find(x=>x.radius_um===r.radius_um);
   assert.ok(Math.abs(disk.removed_pct-r.removed_pct)<1e-8);
   const initial=r.chargedInitial_cm3/r.voMinus;
   assert.ok(Math.abs(disk.center_pct-100*(1-r.VO/initial))<1e-8);
   assert.ok(selected[0].center_pct<50&&disk.center_pct>50&&selected.at(-1).removed_pct<1);
   const y=read(name,11);
   assert.ok(Math.abs(y[4].removed_pct-r.removed_pct)<1e-9);
   assert.ok(y[6].removed_pct>50&&y[7].removed_pct<50);
   assert.ok(y.every((x,j)=>!j||x.removed_pct<y[j-1].removed_pct));
 }
});
test("44: successive refinements give selective passivation in both optical cases",()=>{
 const original=read("mesh44",4),[negative,...hot]=read("hot44",5);
 assert.equal(negative.selective,0);assert.ok(negative.peak_um<7.5);
 for(const rows of [original,hot]){
   for(const [i,r] of rows.entries()){
     assert.equal(r.refinement,i+1);assert.equal(r.nz,(i+1)*193);assert.equal(r.nr,(i+1)*44);
     assert.ok(r.removed_pct>=55&&r.share_pct>=60&&r.peak_um>=7.5&&r.peak_um<=8.5);
     assert.ok(r.atomPpmN>0&&r.atomPpmP>0&&r.delta_mV<0&&r.peak_K<1100);
   }
   assert.equal(compare(rows[2],rows[3],"fine").within,1);
   assert.equal(compare(rows[0],rows[1],"coarse").within,0);
 }
 const fine=hot[3];
 assert.ok(fine.atomSPpmN>14&&fine.atomSPpmP>10);
 assert.ok(fine.surface_K<506&&fine.Oerror<1e-10&&fine.Verror<1e-10);
 assert.equal(fine.bind_eV,1);assert.equal(fine.reverseScale,1);
});
test("44: doubling time steps or refining the material mesh does not mask failed tolerances",()=>{
 const a=read("meshDetails44",11);
 for(const x of a){
   assert.equal(x.bind_eV,1);assert.equal(x.oxygen_cm3,1e18);assert.ok(x.selective);
   assert.ok(x.energyResidual<1e-7&&x.tail_K<.05&&x.Verror<1e-9&&x.Oerror<1e-9);
 }
 const lookup=name=>a.find(v=>v.name===name);
 assert.ok(Math.abs(lookup("kinetics").removed_pct-lookup("two").removed_pct)<.005);
 assert.ok(Math.abs(lookup("device").removed_pct-lookup("two").removed_pct)<.01);
 const b=read("changes44",15);
 assert.ok(b.some(r=>r.within===0)&&b.some(r=>r.within===1));
 for(const name of ["base","hot"]){
   const r=b.find(v=>v.experiment===name&&v.first===3&&v.last===4);
   assert.ok(r.within&&r.bothSelective);
 }
});
test("44: external phase table has independently consistent k and local limit",()=>{
 const a=read("atomPotential44",600),phases=read("atomPhase44",288);
 const base=M.create(a,{step:.00025});
 const alt=M.create(a,{step:.00025,phases,local:true});
 const first=read("oxygen44-metrics",6);
 const y=first.at(-1),x=first[0].VO;
 for(const k of ["atomPpmN","atomPpmP"]){
   assert.ok(Math.abs(base.evaluate(input,x,y)[k]-alt.evaluate(input,x,y)[k])<1e-3);
 }
 assert.throws(()=>M.create(a,{phases:phases.slice(1)}));
 assert.throws(()=>M.create(a,{phases:[{...phases[0],k_nm:0},...phases.slice(1)]}));
 const truncated=R.radial(R.profiles(a).VO,.32);
 assert.throws(()=>truncated.cross(.5,Infinity));
});
