"use strict";
// Read 18 samples of the black experimental trace in Fig. S4-1.
// The initial condition uses the first unambiguous point after the peak.
// Keep this independent of both field simulation and visibility labels.
const read=require("./study-table.cjs"),B=require("../src/bands.js");
function compare(){
 const samples=read("wang36-s4",18).map(r=>({...r,observed18:.5+(1397-r.y_px)/114}));
 const {time_ps:t0,observed18:n0}=samples[0];
 const error=f=>Math.sqrt(samples.slice(1).reduce((s,r)=>s+(f(r.time_ps-t0)-r.observed18)**2,0)/(samples.length-1));
 function fit(order){
   const law=k=>t=>n0/(1+order*k*n0**order*t)**(1/order);
   let lo=0,hi=.1;
   for(let i=0;i<80;i++){
     const a=(2*lo+hi)/3,b=(lo+2*hi)/3;
     if(error(law(a))<error(law(b)))hi=b;else lo=a;
   }
   const k=(lo+hi)/2;
   return {rate:k*10**(12-18*order),calc:law(k)};
 }
 const curves=samples.map(v=>({...v})),summary=[];
 for(const [name,settings] of Object.entries({wang:{recombination:"wang"},auger:{recombination:"auger"},
   blend:{},low:{crossover_cm3:3e18},high:{crossover_cm3:3e19}})){
   const law=B.make(settings);
   function calc(time){
     let n=n0*1e24;
     for(let i=0;i<time;i++)n=law.decay(n,0,1e-12);
     return n*1e-24;
   }
   for(const v of curves)v[name]=calc(v.time_ps-t0);
   summary.push({name,rmse18:error(calc),gamma_cm3:name==="auger"?0:1.7e-9,
     auger_cm6:name==="wang"?0:law.p.auger_cm6,crossover_cm3:law.p.recombination==="blend"?law.p.crossover_cm3:0});
 }
 for(const order of [1,2]){
   const {calc,rate}=fit(order),name=order===1?"fit2":"fit3";
   for(const v of curves)v[name]=calc(v.time_ps-t0);
   summary.push({name,rmse18:error(calc),gamma_cm3:order===1?rate:0,auger_cm6:order===2?rate:0,crossover_cm3:0});
 }
 return {s4curve36:curves,s4fit36:summary};
}
module.exports={compare};
