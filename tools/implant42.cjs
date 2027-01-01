"use strict";
// Can the implanted protons supply enough usable H without a bulk loading?
// Keep the same pulse history. Contrast mobile=0 on the same recoil profile,
// plus a run without protons. Ignore beam heating, defect clusters and donors.
const X=require("../src/compare.js");
function checkDevice(){
 const records=[];
 for(const [survival,mobile,quality] of [[1e-4,1,1],[1e-4,.1,1],[1e-5,1,1],[1e-4,1,2]]){
   const {summary}=X.simulate({hMode:"none",proton_cm2:5e13,survival,mobile,quality});
   for(const a of summary.metrics.filter(r=>["before","laser","proton","pLaser"].includes(r.state))){
     const ref=summary.metrics.find(r=>r.state===(a.state==="pLaser"?"laser":"before"));
     records.push({survival,mobile,quality,proton_cm2:5e13,beam_Jcm2:summary.proton.deposited_Jcm2,
       ...a,vsReferencePpm:1e6*(a.ppmN-ref.ppmN)/(1e6+ref.ppmN),vsReference_mV:a.delta_mV-ref.delta_mV});
   }
 }
 write("implantCheck42",records);
}
const {series}=require("./selection42.cjs"),{write}=require("./study41.cjs");
function run(){
 const vacancies=X.setup({}).p.summary.vacanciesPerParticle;
 const jobs=[["onlyLaser",{hMode:"none"}]];
 for(const survival of [1e-5,1e-4,1e-3,1e-2]){
   for(const proton_cm2 of [1e10,1e11,1e12,5e12,1e13,2e13,3e13,4e13,5e13,1e14]){
     // Initial added VO must not exceed the solver ceiling.
     if(1.5e5*proton_cm2*survival>9e15)continue;
     for(const mobile of [0,.1,1]){
       jobs.push([[survival,proton_cm2,mobile].join("-"),{hMode:"none",proton_cm2,survival,mobile},{},{},"pLaser"]);
     }
   }
 }
 const results=series(jobs),rows=[];
 for(const a of results.slice(1)){
   const control=results.find(b=>b.mobile===0&&b.survival===a.survival&&b.fluence_cm2===a.fluence_cm2);
   const ratio=(m,n)=>1e6*(a[m]-n[m])/(1e6+n[m]);
   rows.push({...a,vsNoMobile:ratio("ppmN",control),vsLaser:ratio("ppmN",results[0]),
     laserOnlyPpmN:results[0].ppmN,requiredMobile:2*a.survival*vacancies});
 }
 write("implant42",rows);
}
if(require.main===module){run();checkDevice()}
