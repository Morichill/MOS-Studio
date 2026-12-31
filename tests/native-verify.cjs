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
const screens="current terminals charge balance transfer log out mobility pairs potential sites load teng teng-off thermal work heatmap retest dn dp end-n end-p".split(" ");
for(const screen of screens)assert.ok(fs.statSync(path.join(process.argv[2],"mos-"+screen+".png")).size>25000,screen);
for(const [id,k,source,key] of [
 ["current","soi","trace37","dID_mA"],["thermal","soi","trace37","dT_K"],
 ["transfer","soi","transfer37","after_mA"],["out","soi","output37","before_mA"],
 ["potential","bulk","fields37","peakPhi_mV"],["pairs","bulk","fields37","generated_cm3"],
 ["dn","soi","fields37","peakDn_cm3"],["dp","soi","fields37","peakDp_cm3"],
 ["end-n","soi","fields37","finalDn_cm3"],["end-p","soi","fields37","finalDp_cm3"],
 ["sites","soi","fields37","created_cm3"],["heatmap","soi","fields37","peakTemperature_K"]
]){
 const actual=exported("mos-"+id),expected=read(source).filter(r=>r.name===k);
 assert.equal(actual.length,expected.length);
 for(const [j,row] of actual.entries())assert.equal(+row[key],expected[j][key]);
}
const negative=exported("mos-pmos");
assert.equal(negative.length,25);
assert.equal(Number(negative.at(-1).gate_V),-1.2);
assert.ok(Number(negative.at(-1).before_mA)<0);
const repeat=exported("mos-retest"),post=read("post37").filter(r=>r.name==="soi");
for(const [i,row] of repeat.entries())assert.equal(+row.postD_mA,post[i].dID_mA);
const live=exported("mos-live");
assert.ok(live.length>100&&live.some(r=>Math.abs(+r.load_mV)>.001));
assert.ok(live.every(r=>Math.abs(+r.kcl_mA)<1e-8&&Math.abs(+r.load_mV+50*r.supply_mA)<1e-6));
const parts=exported("mos-layers"),sum=exported("mos-superposition");
assert.equal(parts.length,4);
assert.deepEqual(exported("mos-density"),parts);
for(const z of parts){
 assert.ok(+z.to_nm>+z.from_nm);
 assert.ok(Math.abs(+z.per_um-1e3*z.QD_fC/(+z.to_nm-z.from_nm))<1e-10);
}
assert.equal(live.length,sum.length);
assert.equal(+sum.at(-1).full_fC,+live.at(-1).QD_fC);
assert.ok(Math.abs(+sum.at(-1).sum_fC-parts.reduce((a,r)=>a+Number(r.QD_fC),0))<1e-10);
assert.ok(+live.at(-1).fca_fJ>0);
for(const name of ["layers","superposition","density","fit","fca","borzdov","channel"])
 assert.ok(fs.statSync(path.join(process.argv[2],"mos-"+name+".png")).size>25000,name);
const cal=exported("mos-fit");
assert.equal(cal.length,8);
assert.equal(cal.filter(a=>+a.holdout).length,3);
assert.ok(cal.filter(a=>!+a.holdout).every(a=>Math.abs(+a.residual)<.001));
assert.ok(cal.filter(a=>+a.holdout).every(a=>Math.abs(+a.residual)>.75&&Math.abs(+a.residual)<1.25));
const aperture=exported("mos-borzdov");
const pulse=read("borzdov37").find(r=>r.name==="bz532v50_base");
assert.ok(Math.abs(Math.max(...aperture.map(a=>+a.dID_mA))-pulse.increment_mA)<1e-8);
assert.ok(Math.abs(+aperture.at(-1).QD_fC-pulse.QD_fC)<1e-8);
const holes=exported("mos-channel").filter(a=>Math.abs(+a.x_nm)<25).reduce((s,a)=>s+(+a.peakDp_cm3)*a.dx_nm*a.dz_nm*1e-18,0);
assert.ok(Math.abs(holes-read("channel37").find(r=>r.time===2&&r.name==="bz532v50_base").holes)<1e-7);
function emcScreen(key,rows,column){
 const name="emc-"+key;
 assert.ok(fs.statSync(path.join(process.argv[2],name+".png")).size>25000,name);
 const actual=exported(name);
 assert.equal(actual.length,rows.length,name);
 for(let i=0;i<rows.length;i++){
   const y=Number(actual[i][column]);
   assert.ok(Number.isFinite(y)&&Math.abs(y-rows[i][column])<1e-10,name+" "+column+" at "+i);
 }
}
for(const [key,vg] of [["bias",0],["error",1]]){
 const points=read("teng38").filter(t=>t.gate_V===vg).sort((a,b)=>a.drain_V-b.drain_V);
 emcScreen(key,points,vg?"rawPct":"raw_mA");
}
const shot=read("transients38").filter(t=>!t.gate_V&&t.drain_V===.6);
emcScreen("signal",shot,"read_mA");
emcScreen("carriers",shot,"deltaH");
emcScreen("compare",read("peaks38").filter(t=>t.gate_V===1),"calculated_mA");
for(const [key,wave] of [["green",532],["red",650]]){
 emcScreen(key,read("borzdov38").filter(t=>t.lambda_nm===wave),"emc");
}
emcScreen("decay",read("gate38").filter(t=>t.lambda_nm===532&&t.drain_V===.5),"fractional");
for(const [key,vg,field] of [["charge",0,"model_pC"],["long",1,"model_mA"]]){
 const points=read("long38").filter(r=>r.time_ps>=0&&r.geom==="base"&&r.gate_V===vg&&(!vg||r.lab_mA!=null));
 emcScreen(key,points,field);
}
const emcLive=exported("emc-live/trace");
emcScreen("bounds",read("bounds38").filter(r=>r.gate_V===1&&r.window_ps===30)
 .sort((a,b)=>a.drain_V-b.drain_V),"maxPercent");
emcScreen("groups",read("convergence38").filter(r=>r.gate_V===1&&
 (r.kind.startsWith("group")||r.kind==="reference")).sort((a,b)=>a.groups-b.groups),"chargeDelta");
const fieldView=exported("emc-live/fields").filter(r=>+r.group===0);
for(const [key,column] of [["potential","delta_V"],["energy","excess_J_cm3"],["current","deltaJx_A_cm2"],
  ["n","n_cm3"],["p","p_cm3"]])emcScreen(key,fieldView,column);
emcScreen("spectrum",exported("emc-live/spectrum").filter(r=>+r.group===0),"N");
const inputEMC=JSON.parse(fs.readFileSync(path.join(process.argv[2],"emc-input.json"),"utf8"));
const {replicas,...one}=inputEMC;
const restored=require("../src/emc.js").settings(one);
assert.deepEqual(replicas,{count:4,workers:2});
assert.equal(restored.emc.pairs,"mobile");
require("../src/replicas.js").plan(inputEMC);
assert.deepEqual(exported("emc-batch"),exported("emc-settings"));
assert.equal(restored.emc.integrator,"split");
assert.equal(restored.emc.fieldMode,"coupled");
assert.equal(restored.light.energy_pJ,121);
emcScreen("settings",read("long38").filter(r=>r.time_ps>=0&&r.geom==="base"&&r.gate_V===1&&r.lab_mA!=null),"model_mA");
for(const [key,column] of [["live","read_mA"],["integral","source_fC"],["excess","deltaN"]]){
 emcScreen(key,emcLive,column);
}
console.log("Passed native checks including EMC bias, carriers, pulse, contact charge and live simulation.");
