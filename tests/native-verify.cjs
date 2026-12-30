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
const I=require("../src/incubation.js");
const rows=read("exposure34",20),primary=rows.find(v=>v.name==="positive");
function checkModel(got,wanted){
 assert.ok(Math.abs(+got-wanted)<1e-9*Math.max(1,wanted),got+" != "+wanted);
}
const train=exported("train");
assert.equal(train.length,101);
for(const [i,v] of train.entries()){
 assert.equal(+v.pairs,i);
 checkModel(v.centres_cm3,I.point(primary.dose_J_cm3,{...I.defaults,pulses:i}).point_cm3);
}
const depth=exported("layer"),layers=read("layers34").filter(v=>v.name==="positive");
assert.equal(depth.length,primary.nz);
for(const [i,v] of depth.entries()){
 checkModel(v.z_um,layers[i].z_um);
 checkModel(v.centres_cm3,I.point(layers[i].dose_J_cm3,I.defaults).point_cm3);
}
const delays=exported("delays");
assert.equal(delays.length,11);
for(const [i,v] of delays.entries()){
 assert.equal(+v.delay_ps,2*i-10);
 checkModel(v.centres_cm3,rows.find(r=>r.name==="site"+v.delay_ps).point_cm3);
}
const curve=exported("scatter"),fit=read("scatter34",9);
assert.equal(curve.length,fit.length);
for(const [i,v] of curve.entries()){
 assert.equal(+v.pairs,fit[i].count);
 checkModel(v.observed,fit[i].estimate);checkModel(v.normalized,fit[i].model);
}
const transmission=exported("optics"),screen=exported("screen"),optics=read("optics35",1505);
const law=name=>optics.filter(v=>v.mode===name);
const fixed=law("wang"),dynamic=law("dynamic");
assert.equal(transmission.length,301);assert.equal(screen.length,301);
for(const [i,r] of dynamic.entries()){
 const v=transmission[i],m=screen[i];
 checkModel(v.log10_N_cm3,Math.log10(r.density_cm3));checkModel(m.log10_N_cm3,+v.log10_N_cm3);
 checkModel(v.transmission,r.transmission**3);checkModel(v.wang,fixed[i].transmission**3);
 checkModel(m.mass,r.mass);checkModel(m.nu_fs,r.nu_fs);
}
const camera=exported("camera"),images=read("line35",1974).filter(v=>v.NA===.4&&v.offset===0);
assert.equal(camera.length,141);
for(const [i,v] of camera.entries()){
 checkModel(v.z_um,images[i].z_um);
 checkModel(v.T10,images[i].transmission);checkModel(v.T20,images[i+141].transmission);
}
const heat=exported("pulse"),calc=read("layers35").filter(v=>v.name==="positive"&&v.z_um>=260&&v.z_um<=340);
assert.equal(heat.length,calc.length);
for(const [i,v] of heat.entries()){
 checkModel(v.z_um,calc[i].z_um);checkModel(v.H_dynamic_J_cm3,calc[i].H_J_cm3);
 checkModel(v.H_wang_J_cm3,layers.find(r=>r.z_um===calc[i].z_um).H_J_cm3);
}
const gate=exported("gate"),e=read("dense35",23);
assert.equal(gate.length,11);
for(const [i,v] of gate.entries()){
 assert.equal(+v.delay_ps,2*i-10);
 checkModel(v.dynamic_1e18_cm3,e.find(r=>r.name==="site"+v.delay_ps).point_cm3/1e18);
 checkModel(v.wang_1e18_cm3,rows.find(r=>r.name==="site"+v.delay_ps).point_cm3/1e18);
}
const coefficients=read("bands36",301),bands=exported("bands"),time=exported("lifetime");
assert.equal(bands.length,301);assert.equal(time.length,301);
for(const [i,v] of coefficients.entries()){
 checkModel(bands[i].log10_N_cm3,Math.log10(v.density_cm3));
 checkModel(bands[i].betaRatio,v.betaRatio);checkModel(bands[i].unblocked,v.unblocked);
 checkModel(time[i].lg_tau_ps,Math.log10(v.tau_ps));checkModel(time[i].lg_wang_ps,Math.log10(v.wang_ps));
}
const heating=exported("heating"),depth36=read("layers36").filter(v=>v.name==="positive"&&v.z_um>=260&&v.z_um<=340);
assert.equal(heating.length,depth36.length);
for(const [i,v] of heating.entries()){
 checkModel(v.z_um,depth36[i].z_um);checkModel(v.H_full_J_cm3,depth36[i].H_J_cm3);
 checkModel(v.H_old_J_cm3,calc[i].H_J_cm3);
}
const delay=exported("suppression"),series=read("runs36",29);
assert.equal(delay.length,11);
for(const [i,v] of delay.entries()){
 assert.equal(+v.delay_ps,2*i-10);
 checkModel(v.full_pct,100*series.find(r=>r.name==="site"+v.delay_ps).hRatio);
 checkModel(v.old_pct,100*e.find(r=>r.name==="site"+v.delay_ps).hRatio);
}
const decay=exported("s4"),refS4=read("s4curve36",18);
assert.equal(decay.length,18);
for(const [i,v] of decay.entries()){
 checkModel(v.time_ps,refS4[i].time_ps);checkModel(v.wang_1e18,refS4[i].wang);
 checkModel(v.observed_1e18,refS4[i].observed18);
}
console.log("Native outputs verified: 18 views, S4-1 decay, band kinetics, optics, camera, field, defects, scatter fit, currents and CLI import.");
