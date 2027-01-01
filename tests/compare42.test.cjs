"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const fs=require("node:fs"),os=require("node:os"),path=require("node:path"),{spawnSync}=require("node:child_process");
const X=require("../src/compare.js"),A=require("../src/hydrogen42.js"),K=require("../src/anneal41.js");
const H=require("../src/photoH42.js"),read=require("../tools/study-table.cjs");
const example=require("../examples/compare42.json");
function near(a,b,t=1e-8){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),a+" vs "+b);
}
test("compare42: input is versioned by example; reject ambiguous combinations",()=>{
 assert.deepEqual(X.defaults,example);
 for(const args of [null,[],"", {center_um:"8"},{bad:0},{quality:1.2},{bath_K:NaN},{proton_MeV:0},
  {hMode:"uniform"},{alphaMode:"thermal"},{seconds:.5},{pulses:1.5},{wavelength_nm:1064},
  {propagation:"plane"},{yieldPair:1.1},{mobile:-.1},{vohN_cm2:Infinity}])assert.throws(()=>X.parse(args));
});
test("compare42: chemical mesh and finite surface H inventory",()=>{
 for(const center_um of [2,8,11.876,30]){
   const {g,c}=X.setup({hMode:"surface",center_um});
   near(g.x[g.index],center_um,1e-12);
   near(g.dx.reduce((v,w)=>v+w),351);
   for(const x of [.2,1,316,351,center_um-.5,center_um+.5])assert.ok(g.faces.includes(x));
   near(g.mobile.reduce((z,n,j)=>z+n*g.dx[j],0),.2*c.hydrogen_cm3,1e-12);
   assert.ok(g.dx.every(t=>t>0));
 }
});
test("compare42: Newton versus independent bracketed reference, cold and hot",()=>{
 for(const T of [300,523,900,1440])for(const H0 of [0,1e12,5e17])for(const dt of [1e-10,1e-5,1]){
   const a={parent:[2e14],hydrogenated:[5e12],hydrogen:[H0],dihydride:[0],product:[0],oxygen:[2e17]};
   const b=structuredClone(a),r=K.rates(T,"VO");
   A.reaction(a,0,r,dt);K.chemistry(b,0,r,dt);
   for(const key in a){
     assert.ok(a[key][0]>=0);
     assert.ok(Math.abs(a[key][0]-b[key][0])<2e-10*(H0+2.05e14)+32,key);
   }
   near(a.parent[0]+a.hydrogenated[0]+a.dihydride[0]+a.product[0],2.05e14);
   near(a.hydrogen[0]+a.hydrogenated[0]+2*a.dihydride[0],5e12+H0);
 }
});
test("compare42: photo-H limit, equilibrium, positive charge probabilities",()=>{
 for(const T of [300,500,1300]){
   const f=H.fractions(T,0),b=H.fractions(T,0,3.2,.34);
   near(f.neutral,b.neutral,1e-13);
   for(const n of [0,1e13,1e19]){
     const p=H.fractions(T,n);
     near(p.plus+p.neutral+p.minus,1,1e-13);
     assert.ok(p.neutral>=H.fractions(T,n,1,.34).neutral-1e-13);
     assert.ok(p.neutral<=H.fractions(T,n,3.2,.02).neutral+1e-13);
   }
 }
 assert.throws(()=>H.fractions(300,-1));
});
test("compare42: packaged command, no beam or laser, no overwrite",t=>{
 const tmp=fs.mkdtempSync(path.join(os.tmpdir(),"mos42-"));
 t.after(()=>fs.rmSync(tmp,{recursive:true,force:true}));
 const file=path.join(tmp,"experiment.json"),out=path.join(tmp,"study");
 fs.writeFileSync(file,JSON.stringify({electron_cm2:0,proton_cm2:0,energy_nJ:0,hMode:"none"}));
 fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),path.join(tmp,"cli.cjs"));
 const run=()=>spawnSync(process.execPath,["cli.cjs","compare",file,out],{cwd:tmp,encoding:"utf8"});
 const p=run();assert.equal(p.status,0,p.stderr);
 const r=JSON.parse(fs.readFileSync(path.join(out,"summary.json")));
 assert.equal(r.photoH,null);assert.equal(r.laser,null);
 for(const m of r.metrics){near(m.delta_mV,0,1e-6);near(m.ppmN,0,1e-6);assert.equal(m.selective,0)}
 assert.equal(fs.readdirSync(out).length,7);
 assert.notEqual(run().status,0);
});
test("compare42: paired transport reference, thermal, optical and chemical closure",()=>{
 const {summary:s,tables}=X.simulate(example),archive=read("compare42-metrics",7);
 assert.deepEqual(s.metrics.map(x=>x.state),X.branches);
 const [base,dark,laser,e,p,el,pl]=s.metrics;
 assert.ok(laser.selective&&laser.ppmN>0&&laser.ppmP>0&&laser.delta_mV<0);
 const layer=tables.depth.filter(r=>r.x_um>7.5&&r.x_um<8.5);
 near(laser.layerNppm,layer.reduce((v,r)=>v+r.dx_um*r.laserNppm,0));
 near(laser.positiveN_pct,100*layer.filter(r=>r.laserNppm>0).reduce((v,r)=>v+r.dx_um,0));
 assert.ok(laser.minNppm<0&&laser.maxNppm>laser.ppmN);
 assert.ok(e.ppmN<dark.ppmN&&p.ppmN<dark.ppmN&&el.ppmN<laser.ppmN&&pl.ppmN<laser.ppmN);
 assert.ok(laser.target_K>1200&&laser.Tmax_K<1685&&laser.surface_K<310);
 assert.ok(s.laserPeak_um>7.5&&s.laserPeak_um<8.5&&s.maxSinglePulseHazard<.01);
 assert.equal(s.photoH.hot.T_K,laser.target_K);
 assert.equal(s.photoH.hot.degenerate,1);
 for(const name of ["optical","thermal","carriers"])near(s.laser[name],0);
 for(const state of X.branches.slice(1))for(const k of ["H","VO","O"])near(s.checks[state][k],0);
 const point=tables.depth.find(x=>x.x_um===8),atJ=tables.iv.find(r=>r.J_Acm2===100);
 assert.equal(tables.depth[0].laserNppm,null);
 for(const [j,m] of s.metrics.entries()){
   for(const k of ["delta_mV","ppmN","ppmP","Tmax_K","Nt_cm3","share_pct","Vce_V"])near(m[k],archive[j][k],1e-6);
   near(atJ[m.state+"_V"],m.Vce_V,1e-6);
   near(point[m.state+"Nppm"],m.ppmN,1e-5);
   near(m.muChannel,base.muChannel);
 }
});
test("compare42: solid state cannot continue past melt boundary",()=>{
 const {c}=X.setup({energy_nJ:64});
 assert.throws(()=>A.heat(c),{code:"MELT_LIMIT"});
});
test("compare42: sensitivity and mesh evidence; surface-only H fails; VOH can invert the sign",()=>{
 const variants=Object.fromEntries(read("selection42").map(r=>[r.name,r]));
 near(variants.surface.ppmN,variants.noH.ppmN);
 assert.equal(variants.surface.selective,0);
 assert.ok(variants.E48.selective&&variants.E48.ppmN<0);
 assert.equal(variants.E64.status,"MELT_LIMIT");
 for(const u of read("convergence42"))assert.ok(u.selective&&u.ppmN>0&&u.closure<1e-7);
});
test("compare42: dry and implanted projects, disjoint evidence for layer and centre",()=>{
 for(const name of ["dry","implant"]){
   const input=require("../examples/compare42-"+name+".json");
   assert.deepEqual(X.parse(input),input);
   const result=X.simulate(input).summary;
   const impl=name==="implant",expected=impl?read("implantCheck42").find(t=>t.state==="pLaser"&&
     t.mobile===input.mobile&&t.quality===input.quality&&t.survival===input.survival)
     :read("layer42").find(t=>t.hMode==="none"&&t.quality===1);
   const m=result.metrics.find(r=>r.state===(impl?"pLaser":"laser"));
   for(const k of ["layerNppm","ppmN","delta_mV","targetCount"])near(m[k],expected[k],1e-6);
   assert.ok(m.ppmN>0);
   assert.ok(impl?m.layerNppm<0:m.minNppm>0);
 }
});
test("compare42: residual ionic fraction cancels benefit for each favourable scenario",()=>{
 const good=read("implant42",99).filter(t=>t.vsLaser>0);
 assert.equal(good.length,5);assert.ok(good.every(t=>t.mobile===1));
 const limits=read("donors42").filter(r=>r.fraction===r.threshold);
 assert.equal(limits.length,good.length+1);
 for(const l of limits){
   assert.ok(l.threshold>0&&l.threshold<1e-5);near(l.ppmN,0);near(l.ppmP,0);
   near(l.reservoir_cm3*l.threshold,l.reference_cm3-l.residual_cm3);
 }
});
