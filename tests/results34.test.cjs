"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const path=require("node:path"),fs=require("node:fs"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const read=require("../tools/study-table.cjs"),I=require("../src/incubation.js");
const X=require("../tools/exposure34.cjs"),C=require("../tools/collect34.cjs");
const M=require("../src/march.js");
const values=read("exposure34",20),history=read("history34"),layers=read("layers34");
const by=Object.fromEntries(values.map(v=>[v.name,v]));
const a=by.positive;
const series=(rows,name)=>rows.filter(v=>v.name===name);
function near(u,v,tol=1e-10){
 assert.ok(Math.abs(u-v)<=tol*Math.max(1,Math.abs(v)),u+" != "+v);
}
test("Each exposure has a complete mesh and time history with independent energy checks",()=>{
 assert.deepEqual(Object.keys(by),Object.keys(X.runs));
 assert.equal(history.length,values.reduce((s,v)=>s+v.steps,0));
 assert.equal(layers.length,values.reduce((s,v)=>s+v.nz,0));
 for(const v of values){
   const t=series(history,v.name),z=series(layers,v.name);
   const p=M.options(X.runs[v.name]);
   assert.equal(v.gammaPair,p.gammaPair??1.7e-9);
   assert.equal(v.A_nJ,p.A);assert.equal(v.B_nJ,p.B);assert.equal(v.delay_ps,p.delay);
   assert.equal(t.length,v.steps);assert.equal(z.length,v.nz);
   assert.ok(v.balance<1e-6&&v.energyError<1e-6);
   near(z.reduce((s,b)=>s+b.absorbed_nJ,0),v.absorbed_nJ);
   near(t.at(-1).absorbed_nJ,v.absorbed_nJ);
   for(const [i,b] of t.entries()){
     assert.ok(b.dt_ps>0&&(!i||b.time_ps>t[i-1].time_ps));
     assert.ok(Math.abs(b.carriers_nJ+b.lattice_nJ+b.hot_nJ-b.absorbed_nJ)<1e-6*v.absorbed_nJ);
   }
   for(const k of ["H_J_cm3","dose_J_cm3","nPeak_cm3"])near(Math.max(...z.map(b=>b[k])),v[k]);
   near(Math.max(...t.map(b=>b.Hmax_J_cm3)),v.H_J_cm3);
   near(Math.max(...t.map(b=>b.nPeak_cm3)),v.nPeak_cm3);
   const check=I.assess(v,t);
   for(const k of ["growthBound","point_cm3","warm_cm3","residual_K"])near(check[k],v[k]);
   assert.equal(check.thermal,false);assert.equal(check.unstable,false);
 }
});
test("Pair increases total absorption while reducing focal dose relative to the long pulse",()=>{
 assert.ok(a.absorbed_nJ>by.Bonly.absorbed_nJ+by.Aonly.absorbed_nJ);
 assert.ok(a.focal_nJ<by.Bonly.focal_nJ&&a.H_J_cm3<by.Bonly.H_J_cm3);
 assert.ok(a.zN_um<300&&a.zH_um>300&&a.hRatio<.17);
 near(by.reference.Tmax_K,read("march33").find(r=>r.name==="closedFig4").Tmax_K);
 assert.ok(Math.abs(by.reference.Tmax_K-a.Tmax_K)<2);
});
test("Plasma control varies the actual kinetics before B and obeys the source-free decay bound",()=>{
 for(const gammaPair of [-1,1e-4,NaN,null,"1e-9"])assert.throws(()=>M.options({gammaPair}));
 for(const v of [by.Aonly,by.Aweak,by.Azero]){
   assert.ok(v.seed20_cm3>0&&v.seed20_cm3<=v.nPeak_cm3);
   if(v.gammaPair)assert.ok(v.seed20_cm3<=1/(19.6e-12*v.gammaPair));
 }
 assert.ok(by.Aonly.seed20_cm3<by.Aweak.seed20_cm3&&by.Aweak.seed20_cm3<by.Azero.seed20_cm3);
 const probe=read("probe34",a.nz);
 near(Math.max(...probe.map(v=>v.ringMax20_cm3)),by.Aonly.seed20_cm3);
 near(Math.max(...probe.map(v=>v.imposed_cm3)),2.85e20);
 assert.ok(probe.every(v=>v.transmission>0&&v.transmission<=1&&v.A_J_cm2>=0));
});
test("Quasistatic sensitivity and thermal convolutions stay labelled and bounded",()=>{
 const nano=read("nano34",32);
 for(const v of nano)assert.ok(v.local>=v.stationary&&v.stationary>=v.mobile&&v.mobile>0);
 for(const kind of ["calculated","imposed"]){
   const r=nano.filter(v=>v.kind===kind&&v.delay_ps===20&&v.radius_nm===30);
   assert.deepEqual(r.map(v=>v.order),[24,48,96]);
   for(const k of ["stationary","mobile"])assert.ok(Math.abs(r[2][k]/r[1][k]-1)<.005);
   assert.ok(r[2].mobileRatio<.1);
   assert.equal(r[2].localRatio>1,kind==="imposed");
 }
});
test("All observation alternatives are evaluated only after propagation",()=>{
 const rows=read("separation34",42);
 assert.deepEqual(rows,C.separation(values));
 assert.ok(!rows.some(r=>r.stage==="singles"&&r.interval));
 assert.ok(!rows.some(r=>r.metric==="point_cm3"&&r.interval));
 const narrow=rows.find(r=>r.stage==="delay"&&r.sign==="marks"&&r.metric==="nPeak_cm3");
 assert.ok(narrow.fractionalMargin>0&&narrow.fractionalMargin<.0002);
});
test("Linear and quadratic response fits use one scale each and preserve the original nine readings",()=>{
 const r=C.scan(a,series(history,"positive"));
 const obs=read("wang34-observations",9),curve=read("scatter34",9);
 assert.deepEqual(curve,r.fit);assert.deepEqual(r.scan,read("kinetics34",30));
 for(const [i,v] of curve.entries()){
   assert.equal(v.estimate,obs[i].signal);assert.equal(v.count,obs[i].count);
   near(v.estimate,(581.5-obs[i].y_px)/470,.002);
 }
 const nom=r.scan.find(v=>v.eta===I.defaults.eta&&v.barrier_eV===I.defaults.barrier_eV);
 assert.ok(nom.r2>.95&&nom.r2<.96&&nom.r2SquaredResponse<1);
 for(const key of ["model","quadratic"]){
   near(curve.reduce((s,v)=>s+v[key]*(v.estimate-v[key]),0),0);
 }
});
test("Standalone train command reads embedded tables, rejects unknown samples and never overwrites output",t=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"MOS 2.14 кремний "));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const file=path.join(dir,"MOS-Solve.cjs");
 fs.copyFileSync(path.join(__dirname,"..","MOS-Solve.cjs"),file);
 const call=(input,out)=>spawnSync(process.execPath,[file,"train",input,out],{cwd:dir,encoding:"utf8",timeout:30000});
 const src=path.resolve(__dirname,"../examples/train34.json");
 const run=call(src,"слой");
 assert.equal(run.status,0,run.stderr);
 const val=JSON.parse(run.stdout);
 near(val.point_cm3,a.point_cm3);near(val.warm_cm3,a.warm_cm3);
 assert.equal(val.growthBound,0);
 assert.ok(!Object.hasOwn(val,"points"));
 const custom=I.simulate(a,series(history,"positive"),series(layers,"positive"),{eta:0});
 assert.equal(custom.summary.point_cm3,0);
 assert.ok(custom.depth.every(v=>v.point_cm3===0)&&custom.series.every(v=>v.point_cm3===0));
 for(const [k,count] of [["series",100],["depth",a.nz]]){
   const lines=fs.readFileSync(path.join(dir,"слой",k+".csv"),"utf8").trim().split(/\r?\n/);
   assert.equal(lines.length,count+1);
 }
 assert.notEqual(call(src,"слой").status,0);
 for(const opt of [{sample:"missing"},{sample:"positive",eta:-1},{sample:"positive",wrong:1}]){
   fs.writeFileSync(path.join(dir,"input.json"),JSON.stringify(opt));
   assert.notEqual(call("input.json","bad").status,0);
   assert.equal(fs.existsSync(path.join(dir,"bad")),false);
 }
});
