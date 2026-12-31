"use strict";
// Weak absorption of the prescribed field by mobile carriers in active Si.
// SI Drude conductivity divided by dielectric irradiance gives m² per carrier.
const {q,c,h,e0,vec}=require("./physics.js"),J=require("./junction.js");
const m0=9.1093837e-31;
const defaults={mode:"dynamic",mass_n:.26,mass_p:.39,tau_n_fs:50,tau_p_fs:25};
function settings(input){
 return J.checked(input,defaults,{mass_n:[.05,3],mass_p:[.05,3],tau_n_fs:[.1,1000],tau_p_fs:[.1,1000]},
   {mode:["dark","dynamic"]},"heat.fca");
}
function invert(input){
 const v=settings(input);
 return {...v,mass_n:v.mass_p,mass_p:v.mass_n,tau_n_fs:v.tau_p_fs,tau_p_fs:v.tau_n_fs};
}
function cross(photon,index,mass,tau_fs){
 const omega=2*Math.PI*photon/h,t=tau_fs*1e-15;
 return 1e4*q*q*t/(m0*mass*index*e0*c*(1+(omega*t)**2));
}
function make(p,g,opt,cfg,dc,cycles){
 const {photon,n,available_pJ}=opt.report;
 const sn=cross(photon,n,cfg.mass_n,cfg.tau_n_fs);
 const sp=cross(photon,n,cfg.mass_p,cfg.tau_p_fs);
 const total=vec(g.k),input=vec(g.k),scale=p.width_um*1e-3;
 const stats={sigma_n_cm2:sn,sigma_p_cm2:sp,electron_fJ:0,hole_fJ:0,absorbed_fJ:0,
   peakAlpha_cm:0,maxOpticalDepth:0,share:0};
 function advance(weights,left,right){
   input.fill(0);
   if(!weights[0]&&!weights[1])return input;
   if(cfg.mode==="dark")left=right=dc;
   for(let a=0;a<g.k;a++){
     const fluence=weights[0]*opt.fluence[0][a]+weights[1]*opt.fluence[1][a];
     if(!fluence)continue;
     const e=sn*.5e18*(left.y[3*a+1]+right.y[3*a+1]);
     const h=sp*.5e18*(left.y[3*a+2]+right.y[3*a+2]);
     const factor=fluence*g.area[a]*scale;
     stats.electron_fJ+=e*factor;stats.hole_fJ+=h*factor;
     stats.peakAlpha_cm=Math.max(stats.peakAlpha_cm,e+h);
     input[a]=fluence*(e+h);total[a]+=input[a];
   }
   stats.absorbed_fJ=stats.electron_fJ+stats.hole_fJ;
   stats.maxOpticalDepth=stats.peakAlpha_cm*g.thickness*1e-7;
   stats.share=available_pJ>0?stats.absorbed_fJ/(1e3*available_pJ*cycles):0;
   return input;
 }
 return {advance,stats,total};
}
module.exports={make,settings,invert,cross};
