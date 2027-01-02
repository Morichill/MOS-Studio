"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const fs=require("node:fs"),os=require("node:os"),path=require("node:path"),{spawnSync}=require("node:child_process");
const X=require("../src/oxygen.js"),A=require("../src/oxide43.js"),K=require("../src/anneal41.js");
const read=require("../tools/study-table.cjs"),R=require("../tools/replay43.cjs");
const example=require("../examples/oxygen43.json");
function near(a,b,t=1e-8){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),a+" vs "+b);
}
test("oxygen43: strict configuration and preserved examples",()=>{
 assert.deepEqual(X.defaults,example);
 for(const name of fs.readdirSync(path.resolve(__dirname,"../examples")).filter(s=>/^oxygen43.*\.json$/.test(s))){
   const p=require("../examples/"+name);
   assert.deepEqual(X.parse(p),p);
 }
 for(const x of [null,[],{yieldPair:2},{reverseScale:-1},{hMode:"none"},{V:1},{vo2Scale:NaN},
   {bind_eV:0},{survival:-1},{oxygen_cm3:0},{vo2StarFraction:1.01},{iReturn:2},{quality:2.1},
   {fpOrder:1.1},{pulses:1e6,seconds:.002},{width_ps:"300"},{barrierVO_eV:Infinity}])
   assert.throws(()=>X.parse(x));
});
test("oxygen43: local reversible step agrees with independent RK4 and has semigroup property",()=>{
 const initial=[2,.7,1.3,1.1,3],keys=["old","fresh","bound","recent","o"];
 const state=()=>Object.fromEntries(keys.map((k,i)=>[k,[initial[i]]]));
 const advance=(a,b,h)=>a.map((v,i)=>v+h*b[i]);
 for(const [k,r,dt] of [[.5,.9,1],[0,2,1],[1,0,2],[.3,.07,10],[.8,1e-10,1]]){
   function rhs([a,b,q,p,o]){
     const x=k*a*o-r*q,y=k*b*o-r*p;
     return [-x,-y,x,y,-x-y];
   }
   const s=state(),u=state();
   A.exchange(s,0,k,r,dt);
   for(let j=0;j<20;j++)A.exchange(u,0,k,r,dt/20);
   let v=initial;
   const h=dt/2500;
   for(let i=0;i<2500;i++){
     const a=rhs(v),b=rhs(advance(v,a,h/2)),c=rhs(advance(v,b,h/2)),d=rhs(advance(v,c,h));
     v=v.map((z,j)=>z+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);
   }
   keys.forEach((key,i)=>{near(s[key][0],v[i],2e-10);near(u[key][0],v[i],2e-10)});
 }
});
test("oxygen43: finite reservoirs, equilibrium, equal concentrations and strong release",()=>{
 function make(){return {old:[3],fresh:[1],bound:[1],recent:[2],o:[4],removed:[0],dimer:[0]}}
 const s=make();A.exchange(s,0,3,16,5);
 near(s.old[0]+s.fresh[0],4);near(s.o[0],4);
 const u=make();A.exchange(u,0,.25,0,1);near(u.o[0],2);
 A.exchange(u,0,0,1e6,1);near(u.o[0],7);near(u.old[0],4);near(u.fresh[0],3);
 const v=make();A.supply(v,0,1.4,1);
 near(v.dimer[0],.6);near(v.removed[0],1.4);near(v.o[0],3.4);
 assert.throws(()=>A.supply(v,0,10,0),/кислорода/);
});
test("oxygen43: remap preserves integrals in z and annular area",()=>{
 const fine=[0,1,1.01,2,4.7,7],coarse=[0,.04,1.3,2,3,7];
 const data=[2,10,0,8,7],a=A.overlap(coarse,fine);
 let total=0;
 for(const [j,row] of a.entries()){
   near(row.reduce((s,[,w])=>s+w,0),1);
   total+=row.reduce((s,[i,w])=>s+w*data[i],0)*(coarse[j+1]-coarse[j]);
 }
 near(total,data.reduce((s,v,i)=>s+v*(fine[i+1]-fine[i]),0));
});
test("oxygen43: zero field, zero source and zero reversible dose agree",()=>{
 const {summary,tables}=X.simulate({energy_nJ:0,fpAttempt_s1:0});
 assert.equal(summary.laser,null);
 for(const r of tables.metrics){
   near(r.created,0);near(r.delta_mV,0,1e-7);near(r.corePpmN,0);near(r.criticalScaleN,-1);
   near(r.removed_pct,0,1e-9);assert.equal(r.selective,0);
 }
});
test("oxygen43: stepwise interstitial return, no underflow and conserved oxygen and vacancies",()=>{
 const {c,g}=X.setup({iReturn:.7}),u=A.prepare(c,g,null);
 u.D.fill(2e-12);u.reverse.fill(.02);u.photo.fill(5e16);
 const {s,check}=A.integrate(c,g,u);
 assert.ok(check.V<1e-10&&check.O<1e-10);
 assert.ok(s.annihilated[g.index]>0&&s.O2i[g.index]>0);
 for(const key of ["oldVO","newVO","oldVO2","newVO2","oxygen"])assert.ok(s[key].every(x=>x>=0));
 near(s.parent[g.index],s.oldVO[g.index]+s.newVO[g.index]);
 u.photo.fill(1e21);assert.throws(()=>A.integrate(c,g,u),/Уменьшите/);
});
test("oxygen43: matrix cycle limit and mass action agree for fixed O",()=>{
 const s={v:2,d:.2,k:.4,r:.1,y:0};
 const x=R.replay([s],5,true);
 near(x.VO2,.8*(1-Math.exp(-2.5)),1e-12);near(x.V,0);
 const y=R.replay([{...s,y:1e-6}],200000,false,true);
 near(y.V+y.VO+y.VO2,1.2,1e-8);
 const r=A.rates(example,1000);
 near(r.reverse/r.capture,require("../src/source43.js").sites_cm3*Math.exp(-1.6/(1000*K.kB)));
 for(const row of read("replay43",30))assert.ok(row.residual<1e-6&&Math.abs(row.error_pp)<.01);
});
test("oxygen43: melt limit stops the field before solid-state reactions",()=>{
 assert.throws(()=>A.heat(X.setup({energy_nJ:200}).c),e=>e.code==="MELT_LIMIT");
});
test("oxygen43: genuine sign changes, ordered residuals and numerical controls",()=>{
 const grid=read("grid43",12);
 for(const r of grid){
   assert.ok(r.Verror<1e-9&&r.Oerror<1e-9);
   if(r.survival===.001)assert.ok(r.selective&&r.corePpmN>0&&r.corePpmP>0&&r.delta_mV<0);
   if(r.survival===.1)assert.ok(!r.selective&&r.corePpmN<0&&r.corePpmP<0&&r.delta_mV>0);
 }
 for(const t of read("threshold43",15)){
   assert.ok(t.low<t.yield&&t.yield<t.high&&Math.abs(t.residual)<1e-4);
   assert.ok((t.lowValue-t.target)*(t.highValue-t.target)<0);
 }
 const w=read("oxygenMap43",150).filter(r=>r.bind_eV===1.1);
 assert.ok(w.length===30&&w.every(r=>!r.selective&&r.status==="ok"));
 const s=read("sensitivity43");
 assert.equal(s.find(x=>x.name==="rays").status,"MELT_LIMIT");
 assert.ok(s.find(x=>x.name==="vo2Scale-3").corePpmN<0);
});
test("oxygen43: DFT reference and marginal cases cannot be conflated with robust selectivity",()=>{
 const nominal=read("pesola43",12),depth=read("fineDepth43");
 for(const x of nominal){
   assert.ok(!x.selective);
   if(x.survival===.001)assert.ok(x.removed_pct>3&&x.removed_pct<6&&x.corePpmN>0&&x.corePpmN<1&&x.corePpmP>0);
   if(x.survival>=.01)assert.ok(x.corePpmN<0&&x.corePpmP<0&&x.delta_mV>0);
 }
 const full=read("weakBest43",9);
 for(const x of full.filter(x=>x.q===3)){
   const z=depth.filter(r=>r.energy_nJ===x.energy_nJ&&r.survival===x.survival);
   const peak=z.reduce((a,b)=>a.removed_cm3>b.removed_cm3?a:b);
   near(x.peak_um,peak.removed_cm3>0?peak.x_um:-1);
   assert.ok(x.peak_um<7.5);
   near(z.find(t=>t.x_um===8).VO,x.VO);
 }
 const trials=read("entropy43",20).filter(t=>t.oxygen_cm3===2e17);
 near(trials.find(t=>t.reverseScale===1).removed_pct,nominal[1].removed_pct);
 assert.ok(trials.every((t,i)=>!i||t.removed_pct<trials[i-1].removed_pct));
 const weak=read("weakSearch43",504).filter(x=>x.bind_eV===1);
 const best=weak.reduce((a,b)=>a.removed_pct>b.removed_pct?a:b);
 assert.equal(weak.length,252);assert.equal(best.energy_nJ,50.75);near(best.removed_pct,37.12,.001);
 assert.ok(weak.every(x=>!x.selective));
 for(const x of read("weakLow43",3))assert.ok(!x.selective&&x.corePpmN>0&&x.corePpmP>0&&x.delta_mV<0);
 for(const x of read("weakHigh43",3)){
   assert.ok(x.pass&&x.removed_pct>=50&&x.targetCount>1);
   assert.ok(Math.abs(x.fine_removed_pct-x.removed_pct)<.01);
 }
 for(const x of read("weakStress43",5).filter(x=>x.variant!=="refine"))assert.ok(!x.selective);
 const matched=read("electric43",16);
 for(const r of matched){
   if(!r.scatter)near(r.ppmN,0);
   assert.ok(r.residual<1e-8);
 }
 const [paired,noCapture,noScatter,charge]=matched;
 assert.ok(Math.abs(paired.delta_mV-noScatter.delta_mV)<.01);
 assert.ok(noCapture.delta_mV-paired.delta_mV>.5&&charge.delta_mV<0);
});
test("oxygen43: packaged CLI reproduces full six-way treatment, zero clobber",t=>{
 const tmp=fs.mkdtempSync(path.join(os.tmpdir(),"mos-oxygen-test-"));
 t.after(()=>fs.rmSync(tmp,{recursive:true,force:true}));
 const target=path.join(tmp,"study"),args=["MOS-Solve.cjs","oxygen","examples/oxygen43.json",target];
 const invoke=()=>spawnSync(process.execPath,args,{cwd:path.resolve(__dirname,".."),encoding:"utf8",timeout:180000});
 const proc=invoke();assert.equal(proc.status,0,proc.stderr);
 const ref=read("oxygen43-metrics",6),summary=JSON.parse(fs.readFileSync(path.join(target,"summary.json")));
 assert.deepEqual(summary.metrics.map(r=>r.state),X.branches);
 const [b,d,i,t1,p,m]=summary.metrics;
 near(b.Vce_V,d.Vce_V);
 near(i.VO,t1.VO,1e-7);near(p.VO,m.VO,1e-7);
 assert.ok(m.newVO>0&&m.newVO2>0&&m.oldVO<i.VO*1.01);
 assert.ok(summary.maxSinglePulseHazard<.05&&summary.photoFP>summary.thermalFP);
 for(const [j,r] of summary.metrics.entries()){
   for(const k of ["VO","VO2","removed_pct","corePpmN","corePpmP","delta_mV","surface_K","peak_um"])near(r[k],ref[j][k],1e-6);
   near(r.VO,r.oldVO+r.newVO);near(r.VO2,r.oldVO2+r.newVO2);
   near(r.ppmN,r.bornPpmN,1e-7);
 }
 for(const table of ["metrics","depth","iv","thermal"])assert.ok(fs.statSync(path.join(target,table+".csv")).size>100);
 assert.notEqual(invoke().status,0);
});
