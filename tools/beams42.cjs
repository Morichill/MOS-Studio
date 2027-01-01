"use strict";
// Rebuild with node tools/beams42.cjs. No article lookup at run time.
const fs=require("node:fs"),path=require("node:path");
const {csv}=require("../src/experiment.js"),{profile}=require("../src/beams42.js");

function grid(step=.02,depth=351){
 const n=Math.round(32/step),dx=new Float64Array(n+depth-32).fill(1).fill(step,0,n);
 return {dx,x:dx.map((v,i)=>i<n?(i+.5)*v:32.5+i-n)};
}
function indexMax(a){
 let k=0;
 for(let i=1;i<a.length;i++)if(a[i]>a[k])k=i;
 return k;
}
function run(kind,energy_MeV,fluence_cm2,step=.02,depth=351,options={}){
 const c={kind,energy_MeV,fluence_cm2},g=grid(step,depth);
 const r=profile(c,g,options),h=indexMax(r.implanted);
 return {g,r,row:{...c,step_um:step,depth_um:depth,segments:options.segments??512,
   recoilSteps:options.recoilSteps??48,widthFactor:options.widthFactor??1,...r.summary,
   implantPeak_um:r.implanted[h]?g.x[h]:null,entryDisplacements_cm1:r.vacancies[0]/fluence_cm2,
   at8Displacements_cm1:r.vacancies[Math.round(8/step)]/fluence_cm2}};
}
// Hallén et al. JAP 70 (1991), Table I and Fig. 2, rates B and D.
// Coordinates in crop from p. 3 rendered at -scale-to 4800 -x 200 -y 150.
const markers=[
 [773,766,780],[866,752,764],[959,728,746],[1005,708,729],[1051,677,706],
 [1097,625,666],[1144,532,602],[1191,320,431],[1214,184,332],[1227,161,299],
 [1237,174,309],[1260,316,425],[1283,528,545],[1307,702,708],[1330,775,775]
];
function hallen(){
 const {g,r,row}=run("proton",1.3,5e9,.01);
 const maxB=Math.min(...markers.map(t=>t[1])),maxD=Math.min(...markers.map(t=>t[2]));
 return markers.map(([x_px,yB_px,yD_px])=>{
   const z_um=25*(x_px-309)/1160,i=Math.floor(z_um/row.step_um);
   return {x_px,yB_px,yD_px,z_um,E4_B_cm3:3e12*(819-yB_px)/736,E4_D_cm3:3e12*(819-yD_px)/736,
     B_norm:(819-yB_px)/(819-maxB),D_norm:(819-yD_px)/(819-maxD),
     modelCell_um:g.x[i],NRT_cm3:r.vacancies[i],NRT_norm:r.vacancies[i]/row.peakVacancies_cm3};
 });
}
// Drevinsky et al. IEEE TNS 41 (1994), p. 1915, Table I, first 10 h.
// Only rows with unchanged DLTS and FILL biases. Exclude initial transfer
// from incremental time at 295 K; the clock includes cold measurements.
const dlts=[
 [28,0,24.4,5.7,2.7],[47,0,24.8,5.8,2.8],[66,0,24.5,6.2,2.8],
 [83,0,24.5,6.2,2.5],[112,0,24.4,6.1,2.7],[220,60,14.0,15.8,2.8],
 [266,60,14.1,16.0,3.2],[330,90,11.2,18.2,2.8],[395,120,8.4,20.6,2.8],
 [462,150,5.6,21.5,2.8],[540,180,4.2,23.7,2.8],[600,210,3.1,24.3,2.8]
];
function drevinsky(){
 const F=5e14;
 const {row}=run("electron",1,F);
 return dlts.map(([elapsed_min,extra295K_min,ci,co,vv])=>({
   elapsed_min,extra295K_min,Ci_cm3:ci*1e12,CO_cm3:co*1e12,VV_cm3:vv*1e12,
   Ci_perFluence_cm1:ci*1e12/F,CO_perFluence_cm1:co*1e12/F,VV_perFluence_cm1:vv*1e12/F,
   NRT_entry_cm1:row.entryDisplacements_cm1
 }));
}
function depthSeries(){
 const p=run("proton",.6256,1e11,.05),e=run("electron",1,5e14,.05);
 return Array.from({length:320},(_,i)=>({z_um:p.g.x[i],p_NRT_cm3:p.r.vacancies[i],
   p_stopped_cm3:p.r.implanted[i],p_pairs_cm3:p.r.pairs[i],p_Jcm3:p.r.dose[i],
   e_NRT_cm3:e.r.vacancies[i],e_pairs_cm3:e.r.pairs[i],e_Jcm3:e.r.dose[i]}));
}
function checks(){
 return [
   ["TRIM600","proton",.6,1e11],["8um","proton",.6256,1e11],["Budde","proton",1,1e11],
   ["Hallen","proton",1.3,5e9],["partial","proton",6.65,1e11],["through","proton",10,1e11],
   ["below","electron",.1,5e14],["Drevinsky","electron",1,5e14],["JPL2","electron",2,5e14],
   ["JPL5","electron",5,5e14],["JPL10","electron",10,5e14],
   ["LastovskiA","electron",3.5,1e15,270],["LastovskiB","electron",3.5,5e15,270]
 ].map(([label,kind,E,F,d])=>({label,...run(kind,E,F,.01,d).row}));
}
function gridSeries(){
 return [[.08],[.04],[.02],[.01],[.005],
   [.01,{segments:256}],[.01,{segments:1024}],[.01,{segments:2048}],
   [.01,{recoilSteps:24}],[.01,{recoilSteps:96}],
   [.01,{Ed_eV:10}],[.01,{Ed_eV:21}],[.01,{Ed_eV:25}],
   [.01,{widthFactor:.5}],[.01,{widthFactor:1.5}]]
   .map(([step,opts])=>run("proton",.6256,1e11,step,351,opts).row);
}
// Independent entrance-plane integrals for a heavy unscreened target.
// JPL 77-56 Table 3.1 gives sigma, average multiplicity and their product.
// Compute all three, then vary the shape of the recoil spectrum, the
// cascade model and finally the displacement threshold, one at a time.
function bridge(){
 const JPL=[[1,68,1.53,5.2],[2,73,2,7.3],[5,77,2.76,10.6],[10,77,3.39,13]];
 return JPL.map(([energy_MeV,JPL_barn,JPL_avg,JPL_cm1])=>{
   const E=energy_MeV,Ed_eV=12.9,m=.51099895,M=28.0855*931.49410242;
   const p=Math.sqrt(E*(E+2*m)),beta=p/(E+m),Tmax_eV=2e6*p*p/M;
   const a=Ed_eV/Tmax_eV,b=2*a,A=Math.PI*14*beta/137.035999084,B=A+beta**2;
   const unit=Math.PI*(14*197.3269804/(137.035999084*p*beta))**2*1e-2;
   const F=y=>-1/y-2*A/Math.sqrt(y)-B*Math.log(y);
   const G=y=>Math.log(y)+2*A*Math.sqrt(y)-B*y;
   const MF_barn=unit*(F(1)-F(a));
   const KP_R_avg=(.5-.5*Math.log(b))/(1-a);
   const KP_MF_avg=(F(b)-F(a)+(G(1)-G(b))/b)/(F(1)-F(a));
   // JPL uses 5e22 Si/cm^3, hence 0.05 per barn.
   const KP_R_cm1=.05*MF_barn*KP_R_avg,KP_MF_cm1=.05*MF_barn*KP_MF_avg;
   function nrt(Ed_eV){
     return run("electron",energy_MeV,5e14,.01,351,{Ed_eV}).row.entryDisplacements_cm1;
   }
   return {energy_MeV,JPL_barn,JPL_avg,JPL_cm1,Ed_eV,Tmax_eV,MF_barn,KP_R_avg,KP_R_cm1,
     reconstruction_pct:100*(KP_R_cm1/JPL_cm1-1),KP_MF_avg,KP_MF_cm1,
     NRT12p9_cm1:nrt(12.9),NRT15_cm1:nrt(15)};
 });
}
function rebuild(){
 const tables={beamBridge42:bridge(),beamHallen42:hallen(),beamElectron42:drevinsky(),beamDepth42:depthSeries(),
   beamChecks42:checks(),beamGrid42:gridSeries()};
 for(const [name,rows] of Object.entries(tables)){
   fs.writeFileSync(path.resolve(__dirname,"../data",name+".csv"),csv(rows)+"\n");
   console.log(name,rows.length);
 }
}
if(require.main===module)rebuild();
module.exports={grid,run,hallen,drevinsky,depthSeries,checks,gridSeries,bridge};
