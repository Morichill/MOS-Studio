"use strict";
const test=require("node:test"),A=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const X=require("../tools/bands36.cjs"),C=require("../tools/collect35.cjs");
const D=require("../tools/collect36.cjs"),M=require("../src/march.js"),L=require("../src/physics.js");
const {pupil}=require("../src/pupil-loss.js"),read=require("../tools/study-table.cjs");
const runs=read("runs36",29),layers=read("layers36"),history=read("history36");
const get=name=>runs.find(r=>r.name===name);
const select=(data,name)=>data.filter(v=>v.name===name);
function close(v,x,t=1e-8){
 A.ok(Math.abs(v-x)<=t*Math.max(1e-30,Math.abs(x)),v+" differs from "+x);
}
test("Each of the 29 field solutions has the complete independent time and space grids",()=>{
 A.deepEqual(runs.map(r=>r.name),Object.keys(X.runs));
 A.equal(history.length,runs.reduce((a,v)=>a+v.steps,0));
 A.equal(layers.length,runs.reduce((a,v)=>a+v.nz,0));
 for(const r of runs){
   const opt=M.options(X.runs[r.name]),t=select(history,r.name),z=select(layers,r.name);
   A.equal(r.A_nJ,opt.A);A.equal(r.B_nJ,opt.B);A.equal(r.delay_ps,opt.delay);
   A.equal(r.recombination,opt.bands.recombination);A.equal(r.crossover_cm3,opt.bands.crossover_cm3);
   A.equal(r.ionize,+opt.bands.ionize);A.equal(r.narrow,+opt.bands.narrow);A.equal(r.blocking,+opt.bands.pauli);
   A.equal(t.length,r.steps);A.equal(z.length,r.nz);
   const times=M.clock(opt).ts;
   for(const [i,v] of t.entries())close(v.time_ps,times[i+1]);
   close(Math.max(...t.map(v=>v.nPeak_cm3)),r.nPeak_cm3);
   close(Math.max(...t.map(v=>v.Hmax_J_cm3)),r.H_J_cm3);
   close(Math.max(...z.map(v=>v.H_J_cm3)),r.H_J_cm3);
   close(Math.max(...z.map(v=>v.T_K)),r.Tmax_K);
   close(z.reduce((s,v)=>s+v.dz_um,0),opt.end);
 }
});
test("Separate particle, photon and port accounts balance under all switches",()=>{
 for(const r of runs){
   A.ok(r.balance<1e-6&&r.defect<1e-6&&r.residual<1e-6&&r.edge<.2);
   close(r.entered_nJ,r.absorbed_nJ+r.transmitted_nJ+r.radial_nJ+.001*(r.reflected_pJ+r.stored_pJ),1e-6);
   close(r.bornPairs,r.TPA_nJ*1e-9/(2*L.h*L.c/1550e-9)+r.impactPairs);
   close(r.bornPairs,r.remainingPairs+r.lostPairs);
   close(r.impactShare,r.impactPairs/r.bornPairs);
   A.ok(r.mixing_nJ<1e-9&&r.augerPairs<=r.lostPairs);
   A.ok(r.impact_nJ<=r.impactPairs*1.12*L.q*1e9*(1+1e-8));
 }
 A.equal(get("noImpact").impactPairs,0);A.equal(get("noGap").gap_eV,1.12);
 A.equal(get("noPauli").pauli,1);A.equal(get("wang").augerPairs,0);
 close(get("auger").augerPairs,get("auger").lostPairs);
 A.ok(get("positive").impactPairs>0&&get("positive").auger_nJ>0);
});
test("The positive control, refined run and suppression scan cannot be interchanged",()=>{
 const p=get("positive"),fine=get("reference"),time=get("time");
 A.deepEqual(M.options(require("../examples/field36.json")),M.options(X.runs.positive));
 A.equal(p.delay_ps,20);A.equal(p.B_nJ,400);
 A.ok(fine.nz>p.nz&&fine.nr>p.nr&&fine.steps>p.steps);
 A.ok(time.nt===2*p.nt&&time.nz===p.nz&&time.nr===p.nr);
 for(const v of [p,time,fine])A.ok(v.hRatio<1&&v.ratioLow<1&&!v.volume_um3&&!v.melt_um3);
 A.ok(p.focal_nJ<get("single").focal_nJ&&p.H_J_cm3<get("single").H_J_cm3);
 for(let d=-10;d<=10;d+=2)A.equal(get("site"+d).B_nJ,700);
 A.equal(get("single700").A_nJ,0);A.equal(get("single700").B_nJ,700);
 A.deepEqual(read("criteria36",42),C.classify(runs));
});
test("The spatial factorial changes one coordinate at a time with unchanged time integration",()=>{
 const nominal=get("positive"),fine=get("reference"),axes=read("mesh36",6);
 for(const [name,z,r] of [["axial",true,false],["radial",false,true],["spatial",true,true]]){
    const v=get(name);
    A.equal(v.nz,z?fine.nz:nominal.nz);A.equal(v.nr,r?fine.nr:nominal.nr);
    A.equal(v.steps,nominal.steps);A.equal(v.nt,nominal.nt);
 }
 const results=axes.map(v=>({row:get(v.name),layers:select(layers,v.name)}));
 for(const [i,v] of D.meshMetrics(results).entries()){
   for(const k of ["radius_um","length_um","volume_um3","relativeL1","relativeMax","zError_um"])
       close(v[k],axes[i][k]);
   A.ok(v.volume_um3>30&&v.volume_um3<40);
 }
 A.equal(axes.find(v=>v.name==="reference").relativeMax,0);
});
test("Digitized S4-1 trace residuals, fit coefficients, widths and homogeneous decay are reproducible",()=>{
 const observed=read("wang36-s4",18);
 const {s4curve36:points,s4fit36:fit}=require("../tools/decay36.cjs").compare();
 A.deepEqual(points,read("s4curve36",18));A.deepEqual(fit,read("s4fit36",7));
 for(const [i,v] of points.entries()){
   A.ok(Math.abs(observed[i].x_px-(445+.585*v.time_ps))<=.51);
   close(v.observed18,.5+(1397-observed[i].y_px)/114);
   close(v.wang,points[0].observed18/(1+.0017*points[0].observed18*(v.time_ps-50)));
 }
 for(const v of fit)close(v.rmse18,Math.sqrt(points.slice(1).reduce((s,p)=>s+(p.observed18-p[v.name])**2,0)/17));
 close(fit.find(v=>v.name==="fit2").gamma_cm3,1.7e-9,.03);
 for(const [file,rows] of Object.entries(D.coefficients()))A.deepEqual(read(file),rows);
});
test("Frozen pupil has exact zero-density and on-axis homogeneous slab limits",()=>{
 const g={z:[.5,1.5,2.5],R:[0,1,2],n:new Array(6).fill(0)};
 const clear=pupil(g,undefined,16,.85,2.1);
 close(clear.summary.power,1);close(clear.summary.coherent,1);
 const n=1e20;g.n.fill(n);
 const S=require("../src/screening.js"),law=S.make(),r=pupil(g,law,32,0,2.1);
 close(r.summary.coherent,Math.exp(-S.state(S.calculator(),n,2.1).alpha_cm*.00021),1e-5);
 close(r.summary.power,r.summary.coherent);
 A.throws(()=>pupil(g,law,0));A.throws(()=>pupil({...g,R:[0,2,3]},law,16,.85,1));
});
test("Probe planes are distinct from axial pupil rays and obey independent passivity bounds",()=>{
 const images=read("image36",12),samples=read("probe36",12),rays=read("rays36",1536);
 const pupilRows=read("pupil36",18);
 for(const name of ["seed","seedWang","seedAuger"])for(const t of [10,20]){
   const plane=v=>v.name===name&&v.time_ps===t;
   const lines=rays.filter(plane),p=pupilRows.find(v=>plane(v)&&v.count===256);
   A.equal(lines.length,256);
   for(const r of lines)close(r.transmission,Math.exp(-r.depth));
   close(p.power,lines.reduce((s,r)=>s+r.transmission,0)/256);
   A.ok(p.coherent<=p.lossOnly&&p.lossOnly<=p.power&&p.power<1&&p.phaseFactor>=0);
   const probe=samples.filter(plane),camera=images.filter(plane);
   A.equal(camera.length,2);A.equal(probe.length,2);
   for(const r of probe)A.ok(r.transmission>=r.bound&&r.transmission<=1);
   A.ok(Math.abs(camera[0].minimum-camera[1].minimum)<.01);
 }
});
test("Standalone field command exports band state, energy channels and importable profile",t=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"MOS 2.16 поле "));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const exe=path.join(dir,"MOS-Solve.cjs");
 fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),exe);
 const p={...require("../examples/field36.json"),nt:6,end:310,dr:.4,dz:2,tail:1,outer:85,vector:false};
 fs.writeFileSync(path.join(dir,"in.json"),JSON.stringify(p));
 const run=spawnSync(process.execPath,[exe,"field","in.json","output"],{cwd:dir,encoding:"utf8",timeout:180000});
 A.equal(run.status,0,run.stderr);
 const result=JSON.parse(run.stdout);
 A.ok(result.impactShare>0&&result.bandsAtPeak.gap_eV<1.12&&result.balance<1e-6);
 for(const file of ["bands.csv","optics.csv","view.csv","centres.csv","summary.json"])
   A.ok(fs.statSync(path.join(dir,"output",file)).size>500);
});
