"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const beam=require("../src/beams42.js");
const read=require("../tools/study-table.cjs");
const study=require("../tools/beams42.cjs");
const p={kind:"proton",energy_MeV:.6256,fluence_cm2:1e11};
const e={kind:"electron",energy_MeV:1,fluence_cm2:5e14};
const channels=["pairs","vacancies","implanted","dose"];
function near(a,b,tol=1e-10){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(Math.abs(b),1e-16),a+" != "+b);
}
function totals(c,g,r){
 const s=r.summary,F=c.fluence_cm2;
 const sum=v=>v.reduce((a,t,i)=>a+t*g.dx[i]*1e-4,0);
 for(const key of channels){
   assert.ok(r[key] instanceof Float64Array);
   assert.equal(r[key].length,g.x.length);
   assert.ok(r[key].every(x=>Number.isFinite(x)&&x>=0));
 }
 near(sum(r.pairs),F*s.ion_MeV*1e6/3.65);
 near(sum(r.vacancies),F*s.vacanciesPerParticle);
 near(sum(r.implanted),F*s.stoppedFraction);
 near(sum(r.dose),F*(s.ion_MeV+s.recoil_MeV)*1.602176634e-13);
 near(s.ion_MeV+s.recoil_MeV+s.radiation_MeV+s.exit_MeV,c.energy_MeV);
 assert.ok(s.balance<1e-10);
}
test("beam | projected PSTAR range, ESTAR path and non-ionizing partition",()=>{
 near(beam.pathLength("proton",.6),.001792*1e4/2.33);
 near(beam.pathLength("electron",1),.5386*1e4/2.33);
 near(beam.straggle(.6),.333);
 for(const t of [10,100,1000,1e4,1e5])assert.ok(beam.damage(t)>0&&beam.damage(t)<t);
});
test("beam | closed energy and number balances for stopped, transmitted and partially stopped tracks",()=>{
 const g=study.grid(.1);
 for(const [c,energies] of [[p,[.1,.6256,6.65,15]],[e,[.1,1,3.5,10]]]){
   for(const energy_MeV of energies){
     const u={...c,energy_MeV},r=beam.profile(u,g);
     totals(u,g,r);
     if(c===p){
       assert.equal(r.summary.radiation_MeV,0);
       if(energy_MeV===6.65)near(r.summary.stoppedFraction,.47846,.001);
       else assert.equal(r.summary.stoppedFraction,energy_MeV<1?1:0);
     }else{
       assert.ok(r.summary.radiation_MeV>0);
       assert.equal(r.summary.stoppedFraction,0);
       if(energy_MeV===.1){
         assert.ok(r.flags.includes("BELOW_DISPLACEMENT_THRESHOLD"));
         assert.equal(r.summary.vacanciesPerParticle,0);
         assert.ok(r.summary.pairsPerParticle>0);
       }
     }
   }
 }
});
test("beam | finite-volume restriction on a nonuniform mesh, zero straggle and zero fluence",()=>{
 const g=study.grid(.04),r=beam.profile(p,g);
 // Independent moments of stopped protons. The histogram uses cell centres
 // and its variance therefore includes an O(dx^2) discretization error.
 const average=f=>r.implanted.reduce((s,n,i)=>s+n*g.dx[i]*1e-4*f(g.x[i]),0)/p.fluence_cm2;
 const mean=average(z=>z),sd=Math.sqrt(average(z=>(z-mean)**2));
 near(mean,r.summary.range_um,1e-7);
 near(sd,r.summary.straggle_um,.0007);
 const median=mean/Math.sqrt(1+(r.summary.straggle_um/mean)**2);
 const half=beam.profile(p,{x:[median/2],dx:[median]});
 near(half.summary.stoppedFraction,.5,1e-7);
 totals(p,{x:[median/2],dx:[median]},half);
 const coarse={x:[2,6,9,180.5],dx:[4,4,2,341]},q=beam.profile(p,coarse);
 for(const key of channels){
   let i=0;
   for(const [j,end] of [100,200,250,g.x.length].entries()){
     let mass=0;
     for(;i<end;i++)mass+=r[key][i]*g.dx[i];
     near(mass,q[key][j]*coarse.dx[j],2e-8);
   }
 }
 const sharp=beam.profile(p,g,{widthFactor:0});
 assert.equal(sharp.implanted.filter(v=>v>0).length,1);
 near(sharp.summary.vacanciesPerParticle,r.summary.vacanciesPerParticle);
 const zero=beam.profile({...p,fluence_cm2:0},g);
 for(const key of channels)assert.ok(zero[key].every(v=>v===0));
 assert.ok(zero.flags.includes("ZERO_FLUENCE"));
});
test("beam | displacement and ionization scale with fluence, not with a fitted retention",()=>{
 const g=study.grid(.1);
 for(const c of [p,e]){
   const a=beam.profile(c,g),b=beam.profile({...c,fluence_cm2:2*c.fluence_cm2},g);
   for(const key of channels)for(let i=0;i<g.dx.length;i++)near(b[key][i],2*a[key][i]);
 }
});
test("beam | invalid configuration, gaps and negative widths are rejected",()=>{
 const g=study.grid(.1);
 for(const c of [{kind:"toString"},{kind:"alpha"},{energy_MeV:.099},{energy_MeV:15.01},
   {energy_MeV:NaN},{fluence_cm2:Infinity},{fluence_cm2:-1},{fluence_cm2:1.1e16}])
   assert.throws(()=>beam.profile({...p,...c},g),RangeError);
 for(const t of [{Ed_eV:0},{segments:8},{segments:128.1},{widthFactor:-1},{recoilSteps:0}])
   assert.throws(()=>beam.profile(p,g,t),RangeError);
 for(const grid of [{x:[2],dx:[1]},{x:[.5,2],dx:[1,1]},{x:[0],dx:[-1]},{x:[],dx:[]}])
   assert.throws(()=>beam.profile(p,grid),/grid/);
});
test("beam | 8 um peak is resolved separately from implanted H, physical uncertainty exceeds grid error",()=>{
 const lines=read("beamGrid42",15);
 const base=lines[3],fine=lines[4];
 const {row}=study.run("proton",.6256,1e11,.01);
 for(const field of ["peak_um","peakVacancies_cm3","implantPeak_um","vacanciesPerParticle"])near(row[field],base[field]);
 near(row.peak_um,8,.001);
 assert.ok(row.implantPeak_um>row.peak_um+.1);
 near(fine.peakVacancies_cm3,row.peakVacancies_cm3,1e-4);
 near(lines[7].vacanciesPerParticle,row.vacanciesPerParticle,3e-5);
 near(lines[9].vacanciesPerParticle,row.vacanciesPerParticle,1e-5);
 assert.ok(lines[10].vacanciesPerParticle>2.7*lines[12].vacanciesPerParticle);
 assert.ok(lines[13].peakVacancies_cm3>2*lines[14].peakVacancies_cm3);
});
test("beam | independent unscreened entrance integrals recover JPL Table 3.1, the NRT cascade is distinct",()=>{
 const bridge=read("beamBridge42",4),current=study.bridge();
 for(const [i,t] of bridge.entries()){
   for(const k of Object.keys(t))near(t[k],current[i][k]);
   near(t.MF_barn,t.JPL_barn,.01);
   near(t.KP_R_avg,t.JPL_avg,.01);
   near(t.KP_R_cm1,t.JPL_cm1,.01);
   assert.ok(t.KP_MF_cm1<t.KP_R_cm1&&t.NRT12p9_cm1<t.KP_MF_cm1&&t.NRT15_cm1<t.NRT12p9_cm1);
   near(t.NRT15_cm1/t.JPL_cm1,.5,.04);
 }
});
test("beam | Hallen flux dependence and Drevinsky kinetics remain distinct from primary counts",()=>{
 const h=read("beamHallen42",15),d=read("beamElectron42",12);
 const electron=study.drevinsky();
 for(const [i,t] of d.entries())for(const k of Object.keys(t))near(t[k],electron[i][k]);
 const rebuilt=study.hallen();
 for(const [i,t] of h.entries())for(const k of Object.keys(t))near(t[k],rebuilt[i][k]);
 const peak=h.find(t=>t.B_norm===1);
 near(peak.z_um,19.78,.001);
 near(peak.E4_D_cm3/peak.E4_B_cm3,.79027,.001);
 assert.ok(peak.NRT_norm<.16);
 assert.equal(d.at(-1).extra295K_min,210);
 near(d[0].VV_perFluence_cm1,.0054);
 assert.ok(d[0].Ci_cm3>7*d.at(-1).Ci_cm3&&d[0].CO_cm3<d.at(-1).CO_cm3/4);
 const c=read("beamChecks42",13);
 near(c[0].range_um,7.51,.03);
 near(c[0].vacanciesPerParticle/30.9,.7564,.002);
 assert.ok(c[3].peak_um-peak.z_um>3.9);
 const z=read("beamDepth42",320);
 near(z[159].z_um,7.975);
 assert.ok(z[159].p_NRT_cm3>1.47e16);
});
