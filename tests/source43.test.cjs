"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const S=require("../src/source43.js"),H=require("../src/heating41.js");
const F=require("../tools/source43.cjs"),read=require("../tools/study-table.cjs");
const example=require("../examples/oxygen43.json");
function near(x,y,eps=1e-10){
 A.ok(Number.isFinite(x)&&Math.abs(x-y)<=eps*Math.max(1e-280,Math.abs(y)),x+" vs "+y);
}
test("source43: thermal Arrhenius slope, absolute site count and switch off",()=>{
 const z=S.create();
 near(S.sites_cm3,4.994e22,1e-3);
 near(z.rate(1300),S.sites_cm3*1e13*Math.exp(-6.88/(S.kB_eVK*1300)));
 near(Math.log(z.rate(1500)/z.rate(1200))*S.kB_eVK/(1/1200-1/1500),6.88);
 near(S.create({fpAttempt_s1:0}).rate(1650),0);
 for(const a of [null,NaN,Infinity,-10,0,1685])A.throws(()=>z.rate(a));
 for(const a of [null,NaN,Infinity,-10])A.throws(()=>z.yieldAt(a));
 for(const c of [{fpOrder:1.5},{yieldPair:1.1},{fpOrder:0},{fpBarrier_eV:Infinity},
   {fpAttempt_s1:-1},{fpRef_cm3:"1e20"},{yieldPair:null}])A.throws(()=>S.create(c));
});
test("source43: exact weighted generation across a linear density ramp, including saturation",()=>{
 for(const fpOrder of [1,2,3]){
   const s=S.create({yieldPair:.25,fpOrder,fpRef_cm3:1e19});
   near(s.mean(0,1e19),.25/fpOrder);
   near(s.mean(1e19,0),.25/fpOrder);
   near(s.yieldAt(1e19),.25);
   near(S.create({fpOrder,yieldPair:0}).mean(0,1e20),0);
   if(fpOrder===1)continue;
   near(s.mean(0,2*s.cap),.5*(1+1/fpOrder));
   near(s.mean(s.cap,3*s.cap),1);
   const whole=s.mean(.3*s.cap,1.3*s.cap);
   const pieces=.7*s.mean(.3*s.cap,s.cap)+.3*s.mean(s.cap,1.3*s.cap);
   near(whole,pieces);
 }
});
test("source43: SI coupling, no double count of cumulative pairs or dark bath",()=>{
 const lut=H.table("VO",false,500),out={},z=S.create();
 const step=S.observer(S.defaults,{k:2},lut,out,500);
 const a=lut.step*16000,r=z.rate(500+lut.t[16000])-z.rate(500);
 step([a,0],1e-9,[2e25,1e25],[3e26,1e26]);
 step([a,0],1e-9,[0,0],[3e26,1e26]);
 step([0,0],1e-9,[0,0],[4e26,1e26]);
 near(out.thermalFP[0],r*2e-9);
 near(out.thermalFP[1],0);
 near(out.photoFP[0],4e10);
 near(out.photoFP[1],1e10);
 A.equal(out.fpCapped,false);
 A.throws(()=>step([0,0],1e-9,[0,0],[3e26,1e26]));
 A.throws(()=>step([0],1e-9,[0],[0]));
 A.throws(()=>step([lut.limit,0],1e-9,[0,0],[4e26,1e26]));
});
test("source43: nonlinear production stops once generation ends, even in a dense plasma",()=>{
 const lut=H.table("VO"),out={};
 const step=S.observer({fpOrder:3,fpRef_cm3:1e19,yieldPair:.25},{k:1},lut,out,300);
 step([0],1e-10,[4e25],[6e24]);
 near(out.photoFP[0],4e18);
 A.equal(out.fpCapped,true);
 step([0],1e-10,[1e25],[6e24]);
 near(out.photoFP[0],4e18);
 step([0],1e-10,[1e25],[7e24]);
 near(out.photoFP[0],4.25e18);
});
test("source43: published DTU Appendix A concentrations at the melting point",()=>{
 const a=F.balance(1685);
 near(a.V,1.22e15,.02);
 near(a.I,9.92e14,.001);
 near(a.R6,20*a.I);
 for(let k=5;k<=8;k++)near(a["R"+k],a["a"+k]*a.V*a.I);
});
test("source43: replay archived traces, invert inventory condition, respect dimer availability",()=>{
 const steps=read("sourcePulse43"),barriers=read("sourceBarrier43",24),dimers=read("sourceDimer43",15);
 for(const row of read("sourceCases43",3)){
   const quality=row.quality,sel=r=>r.quality===quality,c={...example,quality};
   const points=steps.filter(sel),run={points,c};
   A.ok(points.length>10);
   const x=F.exposure(run);
   for(const name of ["T_K","n_cm3","pairs_cm3","thermal_cm3","photo1_cm3","photo2_cm3","photo3_cm3",
     "surviving_cm3","yieldEqualInventory","A5_cm3","A6_cm3","A7_cm3","A8_cm3"])near(x[name],row[name]);
   near(x.photo1_cm3,c.yieldPair*x.pairs_cm3);
   near(c.survival*(x.thermal_cm3+x.yieldEqualInventory*x.pairs_cm3),c.density_cm3);
   const scan=F.barrier(run),arch=barriers.filter(sel);
   near(scan.at(-1).postSurvival_cm3,c.density_cm3);
   scan.forEach((v,i)=>near(v.thermal_cm3,arch[i].thermal_cm3));
   const precursors=dimers.filter(sel);
   F.dimer(run).forEach((v,i)=>{
     A.ok(v.maxGross_cm3<=.5*c.oxygen_cm3);
     near(v.gross1pct_cm3,precursors[i].gross1pct_cm3);
     near(v.maxGross_cm3*v.fractionToMatchBefore,c.density_cm3);
     A.ok(v.fractionToMatchSurvivors>1);
   });
 }
});
test("source43: independently replay the first heated grid and audit the carrier balance",()=>{
 const row=read("sourceCases43",3)[0],run=F.history(1),actual=F.exposure(run);
 for(const name of ["T_K","n_cm3","pairs_cm3","absorbed_nJ","thermal_cm3","photo3_cm3"])near(actual[name],row[name],1e-6);
 A.ok(Math.abs(run.carrierResidual)<1e-8);
 A.ok(run.peakError<1e-10);
});
