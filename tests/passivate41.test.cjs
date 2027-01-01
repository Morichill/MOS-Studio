"use strict";
const {test}=require("node:test"),A=require("node:assert/strict"),path=require("node:path"),fs=require("node:fs");
const P=require("../src/passivate.js"),T=require("../src/traps41.js"),H=require("../src/heating41.js");
const K=require("../src/anneal41.js"),M=require("../tools/reaction41.cjs");
const near=(x,y,r=1e-8)=>A.ok(Math.abs(x-y)<=r*Math.max(Math.abs(y),1e-17),x+" vs "+y);
test("reject ambiguous H, optics, dose and invalid device settings",()=>{
 for(const bad of [[],null,{tau_ns:"1000"},{mode:"pulse",hydrogen_cm3:1},{species:"V2",hydrogen_cm3:1},
  {gate_V:8,current_Acm2:100},{pulses:1.5},{yieldPair:1e-8},{density_cm3:NaN},{species:"VO2"},{quality:4},
  {alphaMode:"thermal",mode:"pulse"},{fca_cm2:1e-18},{temperature:300}])A.throws(()=>P.parse(bad));
 for(const f of Object.keys(require("./examples41.cjs"))){const c=require("../examples/"+f);A.deepEqual(P.parse(c),c)}
});
test("finite oxygen ODE is symmetric and stable at equal densities and tiny doses",()=>{
 near(K.reacted(2,2,.25),2/3);
 near(K.reacted(1e14,1e17,1e-40),1e-9);
 near(K.reacted(8,3,200),3);near(K.reacted(3,8,.01),K.reacted(8,3,.01));
});
test("conservation and positivity of VO/H bath and V2O activity",()=>{
 for(const params of [{hydrogen_cm3:1e16},{species:"V2"}]){
   const c=P.parse({...params,quality:1}),g=K.grid(c),r=K.bath(c,g);
   near(g.x[g.index],8);
   for(const name of ["vacancyError","hydrogenError","oxygenError"])A.ok(r.check[name]<1e-7);
   for(const u of Object.values(r.s))A.ok(u.every(a=>a>=0&&Number.isFinite(a)));
   if(c.species==="V2")near(K.active(r.s,g.index,c),r.s.parent[g.index]+r.s.product[g.index]);
 }
});
test("occupation obeys detailed balance independent of capture asymmetry at equilibrium",()=>{
 const n=.012,p=T.ni**2/n;
 for(const species of ["VO","V2"]){
   const a=T.species(P.parse({species})),b=T.species(P.parse({species,sigmaN_cm2:2e-15,sigmaP_cm2:1e-18}));
   a.forEach((v,i)=>near(v.moments(n,p).z2,b[i].moments(n,p).z2));
   const site=T.site(a,2e14,1e13,n);near(site.n0,site.p0+n+site.evaluate(site.n0,site.p0).charge,1e-7);
 }
});
test("consistent Jacobian of the charge-coupled material on the injection branch",()=>{
 const c=P.parse({quality:1}),ctx=P.context(c),v=P.solve(ctx,K.inventory(c,ctx.g),"before");
 const t=v.b.material,x=v.point.x.slice(),i=v.j,d=x[i]*1e-5;
 for(const k of ["np","halfDen","fraction","reco"]){
   t.fill(x);
   const analytic=t["d"+(k==="np"?k:k[0].toUpperCase()+k.slice(1))][i];
   x[i]+=d;t.fill(x);const hi=t[k][i];x[i]-=2*d;t.fill(x);const lo=t[k][i];x[i]+=d;
   near((hi-lo)/(2*d),analytic,1e-5);
 }
});
test("VCE, charge decay and fixed-injection mobility agree with controlled results",()=>{
 const {summary:s,tables:t}=P.simulate({});
 for(const m of t.metrics){
   A.ok(m.residual<1e-7&&m.balance<1e-8&&m.offBalance<1e-7&&m.neutrality<1e-6);
   A.equal(m.x_um,8);A.equal(m.muChannel,400);A.ok(m.t10_ns>0);
 }
 near(s.diagnostics.delta_mV,-3.0986,1e-4);
 near(s.diagnostics.deltaFixedN_pct,.00082314,1e-4);
 A.equal(t.iv.find(v=>v.J_Acm2===100).after_V,t.metrics[2].Vce_V);
 A.equal(t.tail[0].after,1);A.ok(t.tail.at(-1).after<=.1);
 A.ok(t.depth.every(r=>Object.values(r).every(Number.isFinite)));
});
test("zero added traps exactly reproduces the same cooled IGBT",()=>{
 const {tables:t}=P.simulate({density_cm3:0,quality:1});
 A.ok(t.iv.every(r=>r.clean_V===r.before_V&&r.before_V===r.after_V));
 A.equal(t.diagnostics[0].deltaFixedN_pct,0);
});
test("enthalpy derivative, optical reference and calorimetry",()=>{
 for(const t of [300,600,1000,1650])near((H.enthalpy(t+.01)-H.enthalpy(t-.01))/.02,H.heatCapacity(t));
 const o=H.opticalLaw(800,{n:3.675,k:.0054113});
 near(o.ratio(300),1);near(o.ratio(600),2**1.2);
 const c={...require("../examples/pulse41.json"),quality:1,energy_nJ:2000,alphaMode:"thermal",fca_cm2:1e-18};
 const r=H.pulse(c,{plane:true});
 A.ok(r.peak>r.axisPeak&&r.axisPeak>300);
 A.ok(r.check.thermal<1e-8&&r.check.optical<1e-8&&r.check.carriers<1e-8);
 near(r.check.reflected_nJ+r.check.transmitted_nJ+r.check.absorbed_nJ,c.energy_nJ);
 A.throws(()=>H.pulse({...c,energy_nJ:50000},{plane:true}),e=>e.code==="MELT_LIMIT");
});
test("V2 DLTS holdouts preserve discrepancies at the ends of the temperature range",()=>{
 const {fits,trace}=M.mikelsen();A.equal(fits.length,5);A.ok(fits[0].loo_pct>40);
 A.ok(fits[2].rmse<.04);A.ok(trace.every(x=>Math.abs(x.observed_sum_ratio-1)<.08));
});
test("standalone passivate command writes seven complete tables to a new directory",()=>{
 const root=fs.mkdtempSync(path.join(require("node:os").tmpdir(),"anneal41-")),out=path.join(root,"out");
 const run=()=>require("node:child_process").spawnSync(process.execPath,[path.resolve(__dirname,"../MOS-Solve.cjs"),"passivate",
   path.resolve(__dirname,"../examples/divacancy41.json"),out],{cwd:root,windowsHide:true,encoding:"utf8"});
 try{
   const r=run();A.equal(r.status,0,r.stderr);A.equal(fs.readdirSync(out).length,9);
   A.ok(JSON.parse(r.stdout).flags.includes("V2O_ACTIVE"));A.notEqual(run().status,0);
 }finally{fs.rmSync(root,{recursive:true,force:true})}
});
