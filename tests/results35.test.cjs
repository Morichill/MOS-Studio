"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const X=require("../tools/dense35.cjs"),C=require("../tools/collect35.cjs");
const I=require("../src/incubation.js"),S=require("../src/screening.js"),M=require("../src/march.js");
const read=require("../tools/study-table.cjs");
const rows=read("dense35",23),axis=read("layers35"),history=read("history35");
const runs=Object.fromEntries(rows.map(v=>[v.name,v])),positive=runs.positive;
const select=(data,name)=>data.filter(v=>v.name===name);
function near(got,wanted,tol=1e-9){
 assert.ok(Math.abs(got-wanted)<=tol*Math.max(1,Math.abs(wanted)),got+" != "+wanted);
}
test("All dynamic, static, collision-only and control runs have complete compatible grids",()=>{
 assert.deepEqual(Object.keys(runs),Object.keys(X.runs));
 assert.equal(axis.length,rows.reduce((s,v)=>s+v.nz,0));
 assert.equal(history.length,rows.reduce((s,v)=>s+v.steps,0));
 for(const v of rows){
   const opt=M.options(X.runs[v.name]),profile=select(axis,v.name),time=select(history,v.name);
   assert.equal(v.mode,opt.plasma?.mode??"wang");
   assert.equal(v.A_nJ,opt.A);assert.equal(v.B_nJ,opt.B);assert.equal(v.delay_ps,opt.delay);
   assert.equal(v.gammaPair,opt.gammaPair??1.7e-9);
   assert.equal(v.steps,time.length);assert.equal(v.nz,profile.length);
   for(const [i,t] of time.entries())assert.ok(t.dt_ps>0&&(!i||t.time_ps>time[i-1].time_ps));
   for(const [i,p] of profile.entries())assert.ok(p.dz_um>0&&(!i||p.z_um>profile[i-1].z_um));
   near(Math.max(...time.map(t=>t.nPeak_cm3)),v.nPeak_cm3);
   near(Math.max(...time.map(t=>t.Hmax_J_cm3)),v.H_J_cm3);
   near(Math.max(...profile.map(p=>p.T_K)),v.Tmax_K);
   near(Math.max(...profile.map(p=>p.dose_J_cm3)),v.dose_J_cm3);
   near(v.entered_nJ,v.absorbed_nJ+v.transmitted_nJ+v.radial_nJ+(v.reflected_pJ+v.stored_pJ)*.001,1e-6);
   near(v.hRatio,v.H_J_cm3/I.hM);
   assert.ok(v.balance<1e-6&&v.defect<1e-6&&v.residual<1e-6&&v.edge<.2);
   const p=S.state(S.calculator(opt.plasma??{mode:"wang"}),v.nPeak_cm3);
   for(const k of ["mass","nu_fs","epsRe","epsIm","alpha_cm"])near(p[k],v[k],1e-8);
   const score=I.assess(v,time);
   near(v.point_cm3,score.point_cm3);near(v.warm_cm3,score.warm_cm3);
   assert.equal(v.growth,0);assert.equal(v.melt_um3,0);assert.equal(v.volume_um3,0);
   assert.ok(!score.thermal&&!score.unstable);
 }
});
test("Parameter ablation and mesh comparison reproduce the direction of changes at +20 ps",()=>{
 const old=read("exposure34",20);
 near(runs.control.Tmax_K,select(old,"Aonly")[0].Tmax_K);
 assert.ok(positive.Tmax_K>select(old,"positive")[0].Tmax_K&&positive.Tmax_K<runs.single.Tmax_K);
 for(const [dyn,st] of [[positive,runs.static],[runs.reference,runs.referenceStatic]]){
   assert.equal(dyn.nz,st.nz);assert.equal(dyn.nr,st.nr);assert.equal(dyn.steps,st.steps);
   assert.ok(dyn.Tmax_K>st.Tmax_K&&dyn.hRatio<.2);
 }
 assert.ok(Math.abs(positive.Tmax_K-runs.reference.Tmax_K)<4);
 assert.ok(positive.focal_nJ<runs.single.focal_nJ);
 assert.ok(positive.absorbed_nJ>runs.seed.absorbed_nJ+runs.single.absorbed_nJ);
 assert.equal(runs.slow.gammaPair,1.7e-10);
 near(runs.cold.theta_eV,.026);near(runs.fast.background_fs,.5);
});
test("Both interpretations of probe timing are consistent with the transmitted columns and Drude bound",()=>{
 const probe=read("probe35",8),chords=read("chords35",8*positive.nz);
 for(const r of probe){
   const slice=chords.filter(v=>v.name===r.name&&v.probe===r.probe&&v.time_ps===r.time_ps);
   assert.equal(slice.length,positive.nz);
   near(r.transmission,Math.min(...slice.map(v=>v.transmission)));
   near(r.bound,Math.min(...slice.map(v=>v.bound)));
   near(r.nPeak_cm3,Math.max(...slice.map(v=>v.nPeak_cm3)));
   for(const b of slice){
     near(b.transmission,Math.exp(-b.depth));near(b.bound,C.lowerBound(b));
     assert.ok(b.bound<=b.transmission+1e-9&&b.transmission<=1);
   }
   assert.ok(r.bound>.2);
 }
 const r=probe.find(p=>p.name==="control"&&p.probe==="wang"&&p.time_ps===20);
 near(r.transmission,Math.min(...read("probe34").map(v=>v.transmission)));
});
test("Image minimum is stable under doubling sampling or field of view; exact experimental aperture is present",()=>{
 const images=read("image35",18),line=read("line35",1974);
 for(const t of [10,20]){
   const best=images.filter(v=>v.time_ps===t&&v.NA===.4&&v.focus_um===0);
   assert.equal(best.length,3);
   for(const v of best)near(v.minimum,best[0].minimum,.0006);
   for(const v of images.filter(r=>r.time_ps===t&&r.size===256)){
     const series=line.filter(r=>r.time_ps===t&&v.focus_um===r.offset&&r.NA===v.NA);
     assert.equal(series.length,141);
     assert.ok(Math.min(...series.map(q=>q.transmission))>=v.minimum-1e-12);
     assert.ok(v.minimum>.4&&v.maximum>v.minimum);
   }
 }
});
test("The calculated survey fails a threshold-independent suppression test",()=>{
 const criteria=read("criteria35",42);
 assert.deepEqual(criteria,C.classify(rows));
 assert.ok(criteria.every(v=>v.interval===0));
 const at=rows.filter(v=>v.name.startsWith("site")).sort((a,b)=>a.point_cm3-b.point_cm3);
 assert.equal(at[0].delay_ps,8);
 assert.ok(runs["site-4"].dose_J_cm3>positive.dose_J_cm3&&runs["site-2"].dose_J_cm3>positive.dose_J_cm3);
});
test("The portable field input selects the actual published model and exports its optical state",t=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"MOS 2.15 поле "));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const file=path.resolve(__dirname,"../MOS-Solve.cjs"),example=require("../examples/dense35.json");
 assert.deepEqual(M.options(example),M.options(X.runs.positive));
 const small={...example,A:2,B:1,end:310,nt:6,tail:0,dr:.4,dz:2,vector:false,outer:85};
 fs.writeFileSync(path.join(dir,"in.json"),JSON.stringify(small));
 const result=spawnSync(process.execPath,[file,"field","in.json","output"],{cwd:dir,encoding:"utf8",timeout:120000});
 assert.equal(result.status,0,result.stderr);
 const val=JSON.parse(result.stdout);
 assert.equal(val.plasma.mode,"dynamic");
 near(val.atPeak.mass,S.state(S.calculator(),val.nMax_cm3).mass);
 assert.ok(val.balance<1e-6&&val.defect<1e-6&&val.nonthermal.growth===0);
 for(const f of ["profile","centres","optics","view"])assert.ok(fs.existsSync(path.join(dir,"output",f+".csv")));
});
