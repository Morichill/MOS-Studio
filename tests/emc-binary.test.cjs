"use strict";
const A=require("node:assert/strict"),{test}=require("node:test");
const C=require("../src/coulomb.js"),V=require("../src/valleys.js"),G=require("../src/inject.js");
const E=require("../src/emc.js"),sample=require("../examples/smoke38.json");
function near(a,b,tol=1e-10){
 A.ok(Number.isFinite(a)&&Math.abs(a-b)<tol,a+" != "+b);
}
test("Screened DSMC rate never exceeds its analytic majorant",()=>{
 const hbar=require("../src/physics.js").h/(2*Math.PI);
 for(const k of [1e6,1e8,1e10]){
   A.ok(C.majorant(k)>0);near(C.majorant(k*2)/C.majorant(k),.125);
   const v=hbar*k/(2*C.maxReduced);
   near(C.kernel(v,C.maxReduced,k),1);
   for(const mu of [.11,.5,1])for(const x of [0,.001,.1,.9,1,1.1,2,100]){
     const p=C.kernel(x*v,mu*C.maxReduced,k);
     A.ok(p>=0&&p<=1);
   }
 }
});
test("Kane pair projection conserves physical momentum and energy across all 64 pairs of valleys",()=>{
 const rand=G.stream(79371),keys=["PX","PY","PZ"];
 for(const b of V.bands)for(const d of V.bands){
   const data={band:[b.id,d.id]};
   for(let j=0;j<320;j++){
     for(const k of keys)data[k]=[rand()*2-1,rand()*2-1];
     const momentum=()=>["mx","my","mz"].map((key,u)=>Math.sqrt(b[key])*data[keys[u]][0]+Math.sqrt(d[key])*data[keys[u]][1]);
     const energy=()=>[b,d].reduce((s,z,i)=>s+V.energy(keys.reduce((a,k)=>a+data[k][i]**2,0),z.alpha),0);
     const old=momentum(),start=energy();
     const defect=C.scatter(data,0,1,j===0?1:j===1?-1:2*rand()-1,rand()*2*Math.PI);
     near(defect,0,1e-11);near(energy(),start,1e-11);
     momentum().forEach((v,i)=>near(v,old[i],1e-12));
     A.deepEqual(data.band,[b.id,d.id]);
   }
 }
});
test("Head-on equal-mass holes exchange lab momenta without changing centre of mass",()=>{
 const gas={band:[6,6],PX:[.2,-.4],PY:[.14,.14],PZ:[-.1,-.1]};
 C.scatter(gas,0,1,-1,.7);
 near(gas.PX[0],-.4);near(gas.PX[1],.2);
 for(const i of [0,1]){near(gas.PY[i],.14);near(gas.PZ[i],-.1)}
});
test("Binary modes preserve generated charge, match a dark trajectory and report skipped weight",()=>{
 A.throws(()=>E.settings({...sample,emc:{pairs:"mobile"}}),/minPhoto/);
 A.throws(()=>E.settings({...sample,emc:{pairs:"invalid"}}));
 const run=(pairs,energy_pJ)=>E.simulate({...sample,light:{...sample.light,energy_pJ},
   emc:{...sample.emc,pairs,integrator:"split",minPhoto:1,end_ps:.6,relax_ps:.1}});
 const off=run("mobile",0);
 near(off.summary.peak_mA,0);near(off.summary.source_fC,0);
 const ref=run("packets",121);
 for(const pairs of ["mobile","electrons"]){
   const l=run(pairs,121),s=l.blocks[0];
   A.ok(s.ee>0&&s.pairTrials>=s.ee+s.eh+s.hh);
   if(pairs==="mobile")A.ok(s.eh>0&&s.hh>0);
   else A.equal(s.eh+s.hh,0);
   A.ok(s.mobileWeight>0&&s.omittedWeight<s.mobileWeight*.01);
   near(l.summary.pairs,ref.summary.pairs,1e-6);
   near(s.pairError_eV,0,1e-10);
   near(l.summary.errorParticles,0,1e-5);
   near(l.summary.errorKinetic_eV,0,1e-6);
   near(l.summary.kcl_mA,0,1e-7);
 }
});
