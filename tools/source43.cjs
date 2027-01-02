"use strict";
// Replay one optical history, keeping an independent trace on axis at
// z=8 µm. Here interpolation precedes the rate law, unlike projection
// of finite-volume chemistry. All V-I counts below precede oxygen capture.
const S=require("../src/source43.js"),H=require("../src/heating41.js");
const {write}=require("./study41.cjs");
const ref=require("../examples/compare42-dry.json");

// DTU dissertation phd75_00-f, Appendix A, A.1 to A.8. Retain the
// printed precision of kB for a direct check at Tm. Diagnostic only.
function balance(T){
 const k=8.617e-5,t=k*T,m=1685;
 const V=4.97e22*Math.exp(-3.7+.00353*T-(2.48+.000233*T)/t);
 const I=2.97e23*Math.exp(1.40+.00385*T-(3.46+.000308*T)/t);
 const Dv=.001*Math.exp(-.457/t),Di=.242*Math.exp(-.937/t);
 const a5=1.2e-6*(Dv+Di)*Math.exp(-.61/t+2.3-.00738*T);
 const a6=20/V*Math.exp(-1.25*(1/T-1/m)/k);
 const a7=4e-7*Math.PI*(Dv+Di)*Math.exp(-11.5);
 const a8=4e-7*Math.PI*(Dv+Di)*Math.exp(-1.4/t);
 return {T_K:T,V,I,Dv,Di,a5,a6,a7,a8,R5:a5*V*I,R6:a6*V*I,R7:a7*V*I,R8:a8*V*I};
}

function history(quality,energy_nJ=54){
 const c={...ref,...S.defaults,side:"front",species:"VO",quality,energy_nJ};
 const points=[{quality,energy_nJ,time_ns:0,dt_s:0,T_K:c.bath_K,n_cm3:0,G_cm3:0}];
 let time=0;
 function observer(g,lut,out,T0){
   const [lo,hi,w]=H.bracket(g.z,c.center_um*1e-6);
   const a=lo*g.nr,b=hi*g.nr;
   const mix=v=>v[a]*(1-w)+v[b]*w;
   const observe=S.observer(c,g,lut,out,T0);
   return (h,dt,carriers,pairs)=>{
     observe(h,dt,carriers,pairs);
     function temperature(k){
       const x=h[k]/lut.step,j=x|0;
       return lut.t[j]+(x-j)*(lut.t[j+1]-lut.t[j]);
     }
     time+=dt;
     const T_K=T0+temperature(a)*(1-w)+temperature(b)*w;
     points.push({quality,energy_nJ,time_ns:time*1e9,dt_s:dt,T_K,n_cm3:mix(carriers)*1e-6,G_cm3:mix(pairs)*1e-6});
   };
 }
 const h=H.pulse(c,{wave:true,initial_K:c.bath_K,observer});
 let peakError=0;
 for(let i=0;i<points.length;i++){
   if(Math.abs(points[i].T_K-h.thermal[i].axis_K)>1e-9)throw Error("Axial interpolation mismatch.");
 }
 const scale=h.check.maxGenerated_cm3*c.yieldPair;
 for(let i=0;i<h.pairs.length;i++)peakError=Math.max(peakError,Math.abs(h.pairs[i]*c.yieldPair-h.photoFP[i])/scale);
 if(!(peakError<1e-10))throw Error("Gross photopair budget failed.");
 return {points,c,peakError,absorbed_nJ:h.check.absorbed_nJ,carrierResidual:h.check.carriers};
}

// Integrate increments above the bath. The alternate A.5 to A.8
// descriptions are effective sources. They are never added to Arrhenius.
function excess(points,rate){
 let sum=0,last=0;
 const ref=rate(points[0].T_K);
 for(const p of points.slice(1)){
   const r=rate(p.T_K)-ref;
   sum+=.5*p.dt_s*(last+r);
   last=r;
 }
 return sum;
}
function photon(points,c,fpOrder){
 const z=S.create({...c,fpOrder});
 let sum=0;
 for(let j=1;j<points.length;j++){
   const a=points[j-1],b=points[j];
   sum+=(b.G_cm3-a.G_cm3)*z.mean(a.n_cm3,b.n_cm3);
 }
 return sum;
}
function exposure(run){
 const {points:p,c,peakError,absorbed_nJ,carrierResidual}=run;
 const times=fn=>c.pulses*excess(p,fn);
 const ref=S.create(c),thermal=times(ref.rate),pairs=c.pulses*p.at(-1).G_cm3;
 const rates=[1,2,3].map(q=>c.pulses*photon(p,c,q));
 const inv=1/(c.survival*pairs);
 const alternate={};
 for(let j=5;j<=8;j++)alternate["A"+j+"_cm3"]=times(T=>balance(T)["R"+j]);
 return {quality:c.quality,energy_nJ:c.energy_nJ,pulses:c.pulses,T_K:Math.max(...p.map(v=>v.T_K)),
   n_cm3:Math.max(...p.map(v=>v.n_cm3)),pairs_cm3:pairs,thermal_cm3:thermal,
   photo1_cm3:rates[0],photo2_cm3:rates[1],photo3_cm3:rates[2],
   surviving_cm3:c.survival*(thermal+rates[0]),yieldEqualInventory:Math.max(0,c.density_cm3-c.survival*thermal)*inv,
   ...alternate,peakError,absorbed_nJ,carrierResidual};
}

// Vary the unknown activation barrier, not the initial oxygen content.
function barrier(run){
 const {points,c}=run;
 const thermal=fpBarrier_eV=>c.pulses*excess(points,S.create({...c,fpBarrier_eV}).rate);
 let a=2,b=12;
 for(let j=0;j<52;j++){
   const m=.5*(a+b);
   if(thermal(m)*c.survival>c.density_cm3)a=m;else b=m;
 }
 const equivalent_eV=.5*(a+b);
 return [4,4.87,5.5,6.88,7.18,7.31,7.44,equivalent_eV].map(E=>{
   const dose=thermal(E);
   return {quality:c.quality,barrier_eV:E,equivalent_eV,thermal_cm3:dose,
     hazard:dose/S.sites_cm3,postSurvival_cm3:c.survival*dose};
 });
}

// Finite, single-use O2 precursor population. The DFT formation energy
// offsets the illustrative *additional* barrier; it is not a measured
// rate. This test remains outside the kinetic VO + O -> VO2 solver.
function dimer(run){
 const {points,c}=run,O=c.oxygen_cm3;
 return [0,.5,1,1.5,2].map(extra_eV=>{
   const z=S.create({...c,fpBarrier_eV:2.30+extra_eV});
   const hazard=c.pulses*excess(points,z.rate)/S.sites_cm3;
   const probability=-Math.expm1(-hazard);
   return {quality:c.quality,extra_eV,barrier_eV:2.30+extra_eV,hazard,probability,
     maxGross_cm3:.5*O*probability,gross1pct_cm3:.005*O*probability,
     fractionToMatchBefore:2*c.density_cm3/(O*probability),
     fractionToMatchSurvivors:2*c.density_cm3/(O*probability*c.survival)};
 });
}
function run(){
 const histories=[1,2,3].map(q=>history(q));
 const tables={sourcePulse43:histories.flatMap(t=>t.points),sourceCases43:histories.map(exposure),
   sourceBarrier43:histories.flatMap(barrier),sourceDimer43:histories.flatMap(dimer),
   sourceRates43:[300,500,700,900,1100,1200,1300,1400,1500,1600,1685].map(balance)};
 for(const [name,rows] of Object.entries(tables))write(name,rows);
 console.table(tables.sourceCases43);
}
if(require.main===module)run();
module.exports={balance,history,excess,photon,exposure,barrier,dimer,run};
