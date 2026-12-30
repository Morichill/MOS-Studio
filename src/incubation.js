"use strict";
// Transparent screening model for silicon. Inputs are in cm, ps, eV and J
// where named. No digitized optical threshold or delay label enters the dynamics.
const L=require("./physics.js");
const mat=globalThis.SiFront.properties(300);
const atoms=2329/.0280855*6.02214076e23*1e-6; // atoms per cubic cm
const hM=mat.onset*1e-6, hL=mat.full*1e-6;
const eV=L.q,kEV=L.kB/eV;
const freq=520*100*L.c; // Hz, optical mode of crystalline silicon
const omega=2*Math.PI*freq;
const nLow=2.6e21,nHigh=.09*4*atoms;
const defaults={pulses:100,Hz:1000,eta:.0001,cost_eV:5,barrier_eV:.9,
   threshold_cm3:nLow,retention:1,volume_nm3:1000,amorphous_eV:.1,grain_nm:25};
function settings(input={}){
 if(!input||typeof input!=="object"||Array.isArray(input))throw Error("Invalid train options");
 const p={...defaults,...input};
 if(Object.keys(p).some(k=>!Object.hasOwn(defaults,k)||!Number.isFinite(p[k]))||
    !Number.isInteger(p.pulses)||p.pulses<1||p.pulses>1e6||p.Hz<1||p.Hz>1e4||
    p.eta<0||p.eta>.01||p.cost_eV<1||p.cost_eV>20||p.barrier_eV<0||p.barrier_eV>4||
    p.threshold_cm3<1e18||p.threshold_cm3>4*atoms||p.retention<0||p.retention>1||
    p.volume_nm3<1||p.volume_nm3>1e9||p.amorphous_eV<.01||p.amorphous_eV>1||
    p.grain_nm<1||p.grain_nm>1000)throw Error("Invalid train options");
 return p;
}
// At fixed occupation the imaginary harmonic frequency gives a growth
// exponent. This is a soft-mode diagnostic, not atomistic evolution.
function exponent(n,threshold,dt_ps){
 if(!(n>=0&&threshold>0&&dt_ps>=0&&Number.isFinite(n+threshold+dt_ps)))throw Error("Invalid instability step");
 return omega*dt_ps*1e-12*Math.sqrt(Math.max(0,n/threshold-1));
}
// Exact energy bounds under the stated assumptions. The heat kernel is
// the infinite-medium point source envelope at the next pulse, summed
// over all earlier pulses via sum(j^-1.5) <= 1 + integral_1^infty x^-1.5 dx.
function residualHeat(nJ,Hz){
 const cv=mat.solidC,alpha=130/cv;
 return 3*nJ*1e-9/(cv*(4*Math.PI*alpha/Hz)**1.5);
}
function memoryLoss(temperature,dt_s,barrier){
 return freq*dt_s*Math.exp(-barrier/(kEV*temperature));
}
// Occupied residual sites immediately after pulse m. During the gap a
// fraction exp(-loss) survives. A new pulse acts only on available sites.
function train(source,loss,m){
 if(!(source>=0&&loss>=0&&Number.isInteger(m)&&m>=0&&m<=1e6&&Number.isFinite(source+loss)))
   throw Error("Invalid rate or count");
 if(!source||!m)return 0;
 const rate=loss+source;
 return -Math.expm1(-source)*(-Math.expm1(-rate*m))/(-Math.expm1(-rate));
}
function packet(dose,p){
 return p.eta*dose/(p.cost_eV*eV*atoms);
}
function point(dose,p,loss=memoryLoss(300,1/p.Hz,p.barrier_eV)){
 if(!(dose>=0&&Number.isFinite(dose)))throw Error("Invalid dose");
 const g=packet(dose,p),fraction=train(g,loss,p.pulses),survival=Math.exp(-loss);
 return {point_cm3:fraction*atoms,beforeNext_cm3:fraction*atoms*survival,
   stored_J_cm3:fraction*atoms*p.cost_eV*eV,source:g,survival};
}
// A robust upper bound on the growth integral using the instantaneous
// maximum n(t). Changing location cannot underestimate any sampled cell.
function envelope(trace,p){
 let upper=0,duration=0,hotLoss=0,total=0;
 for(const v of trace){
   upper+=exponent(v.nPeak_cm3,p.threshold_cm3,v.dt_ps);
   if(v.nPeak_cm3>p.threshold_cm3)duration+=v.dt_ps;
   const dt=v.dt_ps*1e-12;
   hotLoss+=memoryLoss(300+mat.rise(v.Hmax_J_cm3*1e6),dt,p.barrier_eV);
   total+=dt;
 }
 return {growthBound:upper,timeAbove_ps:duration,hotLoss:hotLoss+
   memoryLoss(300,Math.max(0,1/p.Hz-total),p.barrier_eV)};
}
// Poisson Chernoff bound for a single hypothetical independent volume.
// Does not describe correlated absorption or imply modification probability.
function fluctuation(n,threshold,nm3){
 if(!(n>=0&&threshold>0&&nm3>0&&Number.isFinite(n+threshold+nm3)))throw Error("Invalid volume");
 const mean=n*nm3*1e-21,need=Math.ceil(threshold*nm3*1e-21);
 const log10=mean===0?null:mean>=need?0:(need*Math.log(mean/need)+need-mean)/Math.LN10;
 return {mean,need,log10};
}
function assess(summary,trace,input={}){
 const p=settings(input),m=envelope(trace,p);
 const d=point(summary.dose_J_cm3,p),warm=point(summary.dose_J_cm3,p,m.hotLoss);
 return {...d,warm_cm3:warm.point_cm3,hotLoss:m.hotLoss,
   nRatio:summary.nPeak_cm3/p.threshold_cm3,growthBound:m.growthBound,timeAbove_ps:m.timeAbove_ps,
   thermal:summary.H_J_cm3>=hM,unstable:summary.nPeak_cm3>p.threshold_cm3,
   residual_K:residualHeat(summary.absorbed_nJ,p.Hz),
   fluctuations:fluctuation(summary.nPeak_cm3,p.threshold_cm3,p.volume_nm3)};
}
// Only an optional live field experiment evolves a cell's actual density
// history. Do not mix multiple locations in one growing mode.
function tracker(input={}){
 const p=settings(input);
 let gain,peak=0,where=-1,when=null,disorder,accounted=0;
 // This passive branch competes with solid phase epitaxy. A cell that
 // enters the thermal melt pathway is excluded from retained NT volume.
 let excluded,volume;
 const energy=(1-p.eta)/(atoms*1e6*eV*p.amorphous_eV);
 const critical=p.threshold_cm3*1e6;
 function observe({n,dt,time,heat,volume:dv,absorbed}){
   if(!gain){
     gain=new Float64Array(n.length);disorder=gain.slice();excluded=new Uint8Array(n.length);volume=dv;
   }
   if(n.length!==gain.length||!(dt>0&&Number.isFinite(dt)))throw Error("Invalid history");
   for(let a=0;a<n.length;a++){
     if(heat[a]+300>=mat.Tm){excluded[a]=1;disorder[a]=0;continue}
     if(excluded[a]||(!(n[a]>critical)&&!disorder[a]))continue;
     const drive=omega*Math.sqrt(Math.max(0,n[a]/critical-1));
     const restoration=4.64e6*Math.exp(-2.7/(kEV*(300+heat[a])))/(p.grain_nm*1e-9);
     const rate=drive+restoration;
     gain[a]+=drive*dt;
     if(rate)disorder[a]+=(drive/rate-disorder[a])*(-Math.expm1(-rate*dt));
     disorder[a]=Math.min(disorder[a],absorbed[a]*energy);
     if(gain[a]>peak){peak=gain[a];where=a;when=time}
   }
 }
 function result(){
   const orderLoss=-Math.expm1(-peak);
   let retainedProxy=0,volume_um3=0,maximum=0;
   accounted=0;
   if(disorder)for(let i=0;i<disorder.length;i++){
     if(excluded[i]){accounted++;continue}
     const proxy=disorder[i]*p.retention;
     retainedProxy=Math.max(retainedProxy,proxy);
     maximum=Math.max(maximum,disorder[i]);
     volume_um3+=proxy*volume[i]*1e18;
   }
   return {growth:peak,orderLoss,retainedProxy,maximum,volume_um3,excludedCells:accounted,cell:where,time_ps:when};
 }
 return {observe,result};
}
function counts(pulses){
 const samples=new Set([1,pulses]);
 for(let i=1;i<=Math.min(100,pulses);i++)samples.add(i);
 for(let i=1;i<=200&&pulses>100;i++)samples.add(Math.round(100*(pulses/100)**(i/200)));
 return [...samples].sort((a,b)=>a-b);
}
function simulate(summary,trace,layers,input){
 const p=settings(input);
 const result=assess(summary,trace,p);
 const series=counts(p.pulses).map(count=>({count,...point(summary.dose_J_cm3,{...p,pulses:count})}));
 const depth=layers.map(v=>({z_um:v.z_um,dose_J_cm3:v.dose_J_cm3,H_J_cm3:v.H_J_cm3,
    nPeak_cm3:v.nPeak_cm3,nRatio:v.nPeak_cm3/p.threshold_cm3,
    ...point(v.dose_J_cm3,p)}));
 // The volume integral was accumulated over the raw 2D cells for the
 // reference train only. Radial maxima cannot reconstruct it for new inputs.
 const {points:referenceCentres,...field}=summary;
 return {summary:{...field,...result,parameters:p},series,depth};
}
module.exports={atoms,hM,hL,kEV,eV,freq,omega,nLow,nHigh,defaults,settings,exponent,residualHeat,
 memoryLoss,train,point,packet,envelope,fluctuation,assess,tracker,counts,simulate};
