"use strict";
// Audit the published evidence separately from testing individual solvers.
const {test}=require("node:test");
const A=require("node:assert/strict"),fs=require("node:fs"),path=require("node:path");
const study=require("../tools/study-table.cjs");
const {cases,groups}=require("../tools/cases37.cjs");
const M=require("../src/mos2d.js");
const rows=(key,count)=>study(key+"37",count);
const near=(x,y,tol=1e-8)=>A.ok(Number.isFinite(x)&&Math.abs(x-y)<=tol,x+" != "+y);
const keyed=(key,count)=>new Map(rows(key,count).map(v=>[v.name,v]));
const sum=(values,key)=>values.reduce((s,v)=>s+v[key],0);
test("case names are unique, complete, and all public CSV and JSON inputs parse",()=>{
 const names=Object.values(groups).flat();
 A.equal(names.length,2384);
 A.equal(new Set(names).size,names.length);
 A.deepEqual(names.sort(),Object.keys(cases).sort());
 for(const key of names){
   const {fingers,pitch_um,axis,bins,shots,seed,...rest}=cases[key];
   if(!shots)M.settings(rest);
 }
 const dir=path.join(__dirname,"../examples"),inputs=require("./examples37.cjs");
 A.deepEqual(fs.readdirSync(dir).filter(v=>v.endsWith("37.json")).sort(),Object.keys(inputs).sort());
 for(const f of Object.keys(inputs))if(inputs[f]==="mos2d")M.settings(require("../examples/"+f));
 for(const file of fs.readdirSync(path.join(__dirname,"../data")).filter(v=>v.endsWith("37.csv"))){
   const table=study(file.slice(0,-4));
   A.ok(table.length>0,file);
   for(const v of table)for(const x of Object.values(v))if(typeof x==="number")A.ok(Number.isFinite(x),file);
 }
});
test("published transfer functions and cross-sections reconstruct the six pulse solutions",()=>{
 const all=rows("trace",708),field=rows("fields",3072),iv=rows("transfer",150),post=rows("post",708);
 const retry=keyed("retest",15);
 for(const d of rows("metrics",6)){
   const same=v=>v.name===d.name;
   const t=all.filter(same),cells=field.filter(same);
   A.equal(cells.length,512);
   A.equal(iv.filter(same).length,25);
   near(sum(t,"born"),d.born);
   near(t.reduce((q,a)=>q+a.dt_ps*a.dID_mA,0),d.QD_fC);
   near(t.at(-1).QD_fC,d.QD_fC);
   near(t.at(-1).QS_fC,d.QS_fC);
   near(t.at(-1).QG_fC+t.at(-1).QB_fC+d.QS_fC+d.QD_fC,0,1e-7);
   for(const [key,x] of [["generated_cm3",d.born],["finalDn_cm3",t.at(-1).excess_e],["finalDp_cm3",t.at(-1).excess_h]])
     near(cells.reduce((s,c)=>s+c[key]*c.dx_nm*c.dz_nm*d.width_um*1e-18,0),x,1e-5);
   A.ok(d.afterMu<d.beforeMu&&Math.sign(d.dc_mA)===(d.pChannel?-1:1));
   if(!d.pChannel)near(post.filter(same).at(-1).QD_fC,retry.get(d.name).postQD_fC);
   A.equal(d.conditional,1);A.equal(d.strong,0);
 }
});
test("limits of simultaneous space and time refinement and terminal balances",()=>{
 const fine=keyed("refined",29);
 for(const [id,target] of [["bulk",.158677486],["soi",1.00153855],["tie",.0066248527]]){
   const a=fine.get(id+"_ultra"),b=fine.get(id+"_limit");
   A.deepEqual([b.Nx,b.Nz,b.samples],[128,56,32]);
   near(b.QD_fC,target,1e-7);
   near(a.QD_fC/b.QD_fC,1,.00062);
   near(a.peak_mA/b.peak_mA,1,.0032);
 }
 for(const [k,count] of [["refined",29],["controls",54],["series",296],["substrate",28],
   ["vector",21],["complementary",21],["technology",20],["bolometer",138]]){
   for(const r of rows(k,count)){
     near(r.kcl_mA,0,1e-8);near(r.gauss_fC,0,1e-7);near(r.closure,0,1e-8);
     A.ok(!r.flags.includes("CHECK_BALANCE"),r.name);
     near(r.born,r.opa+r.tpa,1e-5);
   }
 }
});
test("shot counts, partition sum and finite-dose retest stay distinguishable",()=>{
 const all=rows("shots",3744);
 for(const a of rows("noise",8)){
   A.equal(a.shots,all.filter(v=>v.name===a.name).length);
   near(a.Nmean,a.N,6*Math.sqrt(a.N/a.shots));
   near(a.Pzero,Math.exp(-a.N));
 }
 const layers=rows("layers",240),split=keyed("partition",14);
 for(const r of split.values()){
   near(r.pairs,r.expected,1e-6);
   near(r.sum_fC,sum(layers.filter(x=>x.name===r.name),"QD_fC"));
   near(r.sum_fC-r.full_fC,r.difference_fC);
 }
 near(split.get("bulk_z35").relative,-.0163492,1e-6);
 near(split.get("bulk_z250").relative,-.2563765,1e-6);
 const b=rows("bursts",144).filter(v=>v.name==="soi_trainstandard");
 A.equal(b.length,8);A.ok(b.at(-1).afterH>b[0].afterH);
});
test("thermal energy and Drude loss remain distinct from pair creation",()=>{
 for(const r of rows("heat",33))near(r.hot_fJ+r.lattice_fJ+r.escaped_fJ,r.injected_fJ,1e-7);
 for(const r of rows("intraband",36)){
   near(r.absorbed_fJ,r.electron_fJ+r.hole_fJ);
   const gap_fJ=1.602176634e-4*(1.17-4.73e-4*300*300/936);
   near(r.injected_fJ,r.pair_fJ-r.born*gap_fJ+r.absorbed_fJ,1e-7);
 }
 const b=keyed("bolometer",138);
 for(const k of ["bulk","tie","soi"]){
   A.equal(b.get(k+"_heat_w10000").born,0);
   for(const mesh of ["both","grid","steps"])A.equal(Math.sign(b.get(k+"_"+mesh+"_w10000").QD_fC),k==="soi"?1:-1);
 }
});
test("Teng digitization, held-out bias split and common-source network",()=>{
 const q=rows("teng-charge",1101).at(-1),i=rows("teng-current",351);
 A.equal(q.time_ps,10000);near(q.vg0_pC,.39696);near(q.vg1_pC,3.64288);
 near(Math.max(...i.map(x=>x.vg0_mA)),3.012,.003);
 near(Math.max(...i.map(x=>x.vg1_mA)),2.36,.003);
 const metal=rows("metal",24).filter(r=>!r.selected);
 A.equal(metal.length,22);near(sum(metal,"absPercent")/22,38.833,.01);
 const bus=rows("bus",38),extra=bus.filter(r=>r.name.startsWith("bus")&&!["busrf0d6","busrf10d6"].includes(r.name));
 A.equal(extra.length,22);near(sum(extra,"absPercent")/22,52.55,.02);
 for(const v of bus){
   near(v.pairs,v.generated,1e-4);
   near(v.nodeError_mA,0,1e-8);
   near(v.kcl_mA,0,1e-8);
   A.equal(v.blocks,10);
 }
});
test("ICMNE six relative peaks, channel depth integrals and decay traces",()=>{
 for(const r of rows("icmne",6))near(r.peak_axis/r.dark_axis-1,r.fractional,1e-5);
 const cases=keyed("borzdov",84),depth=rows("channel-depth",1728);
 near(cases.get("bz532v50_base").fractional,.688756,.000002);
 near(cases.get("bz650v50_base").fractional,.11991,.00001);
 for(const a of cases.values()){
   near(a.intensity,5e10,1e-4);
   near(a.kcl_mA,0,1e-8);
   A.ok(a.flags.includes("CHECK_NONLOCAL_TRANSPORT"));
 }
 for(const a of rows("channel",120)){
   const z=depth.filter(v=>v.name===a.name&&v.time===a.time);
   near(sum(z,"holes"),a.holes);near(sum(z,"electrons"),a.electrons);near(sum(z,"dz_nm"),50);
 }
});
test("selection of optical and transport assumptions never uses the five validation peaks",()=>{
 const all=rows("match",540);
 A.equal(rows("match-shape",2700).length,2700);
 const check=rows("match-fine",12);
 for(const kind of ["wave","rays"]){
   const data=all.filter(v=>v.kind===kind);
   const fit=data.filter(v=>v.training);
   A.equal(fit.length,45);
   A.ok(fit.every(v=>v.drain_V===.5&&v.lambda_nm===532));
   const best=fit.sort((a,b)=>a.score-b.score)[0];
   A.ok(best.selected);
   A.equal(data.filter(v=>v.selected).length,6);
   const hold=check.filter(x=>x.kind===kind&&!x.training);
   A.equal(hold.length,5);
   for(const r of hold){
     near(r.kcl_mA,0,1e-8);
     near(r.initial,data.find(x=>x.name===r.name.slice(5)).fractional);
     near(r.change,0,.02);
   }
   const mape=hold.reduce((s,v)=>s+Math.abs(v.error),0)/hold.length;
   if(kind==="rays")A.ok(mape>.1&&mape<.18);
   else A.ok(mape>.40&&mape<.5);
   for(const a of data){
     A.equal(a.selected,+(a.key===best.key));
     if(!a.training)A.equal(a.score,null);
     near(a.kcl_mA,0,1e-8);
   }
 }
});
test("wafer series distinguishes the depth of the contact from the lateral body path",()=>{
 const wafer=keyed("wafer",74);
 for(const a of wafer.values()){
   near(a.kcl_mA,0,1e-8);near(a.residual_fC,0,1e-6);
   near(a.QD_fC+a.QS_fC+a.QG_fC+a.QB_fC,0,1e-6);
   A.ok(!a.flags.includes("CHECK_BALANCE"),a.name);
 }
 const deep=wafer.get("wafer120joint"),thin=wafer.get("wafer40joint");
 A.ok(deep.born/thin.born<1.10&&deep.QD_fC/thin.QD_fC>2);
 A.ok(wafer.get("well120fine").QD_fC<deep.QD_fC);
 for(const d of rows("body-gain",9)){
   const r=wafer.get(d.name);
   near(r.QB_fC,d.QB_fC);
   near((r.QD_fC-r.QS_fC)/2,d.trans_fC);
   near(d.half_uS,d.gmb_uS,.00001);
   near(d.estimate_fC,-r.QB_fC*d.half_uS*d.resistance*1e-6);
   if(d.depth_um>=40)near(d.estimate_fC/d.trans_fC,1,.05);
 }
});
test("inversion preserves the distinction between synthetic recovery and mesh mismatch",()=>{
 const inv=keyed("inverse",11);
 for(const name of ["soi","bulk","tie","psoi"]){
   const a=inv.get(name);
   A.equal(a.rank,3);near(a.volumeFraction,.0001,1e-8);near(a.interfaceFraction,.001,1e-8);
   A.ok(a.validation<.001);
 }
 A.ok(inv.get("bulk_coarse").validation>4);
 A.ok(Array.from(inv.values()).some(a=>a.reason==="STALLED"));
});
