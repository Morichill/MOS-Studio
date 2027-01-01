"use strict";
const {write}=require("./study41.cjs"),H=require("../src/heating41.js"),K=require("../src/anneal41.js");
const base=require("../examples/pulse41.json");
function threshold(mode,quality=1,temporal=1){
 const c={...base,wavelength_nm:532,width_ps:18000,quality,alphaMode:mode==="cold"?"cold":"thermal"};
 let lo=0,hi=1200,best;
 for(let j=0;j<12;j++){
   const F=j===0?hi:(lo+hi)/2;
   try{
     const r=H.pulse({...c,energy_nJ:F*c.waist_um**2*Math.PI*.005},{plane:true,temporal,alphaLaw:mode,tail_ps:2e5});
     if(!j)throw Error("Melt threshold not bracketed");
     lo=F;best=r;
   }catch(e){if(e.code!=="MELT_LIMIT")throw e;hi=F}
 }
 return {mode,quality,temporal,lo_mJcm2:lo,hi_mJcm2:hi,Tmax_K:best.peak,observedLo:330,observedHi:380,
   nz:best.check.nz,steps:best.check.steps,energy:best.check.thermal,optical:best.check.optical};
}
function laser(name,c,options){
 const g=K.grid(c);
 try{
   const h=H.pulse(c,options),r=H.apply(c,g,h),i=g.index;
   const eta=r.s.product[i]/(c.pulses*(H.apply({...c,yieldPair:1e-14},g,h).s.created[i]/c.pulses/1e-14));
   const peak=h.maxima.indexOf(Math.max(...h.maxima));
   return {name,quality:c.quality,energy_nJ:c.energy_nJ,mode:c.alphaMode,fca_cm2:c.fca_cm2,status:"solid",
     peak_K:h.peak,target_K:h.axisPeak,peak_um:h.g.x[peak]*1e6,target_pct:r.kinetics.at(-1).converted_pct,
     migration_um:r.check.migration_um,yieldEstimate:eta,...h.check};
 }catch(e){
   if(e.code!=="MELT_LIMIT")throw e;
   return {name,quality:c.quality,energy_nJ:c.energy_nJ,mode:c.alphaMode,fca_cm2:c.fca_cm2,status:e.code};
 }
}
function series(){
 const settings=[
   ["coarse",{quality:1}],["standard",{}],["fine",{quality:3}],["z",{},{axial:2}],["r",{},{radial:2}],["t",{},{temporal:2}],
   ["thermal",{alphaMode:"thermal"}],["cold6",{energy_nJ:6000}],["hot6",{energy_nJ:6000,alphaMode:"thermal"}],
   ["hot4",{energy_nJ:4000,alphaMode:"thermal"}],["fca4",{energy_nJ:4000,alphaMode:"thermal",fca_cm2:1e-18}],
   ["ir",require("../examples/infrared41.json")]];
 const out=[];
 for(const [name,overrides,opts] of settings){
   const r=laser(name,{...base,...overrides},opts);out.push(r);
   console.log(name,r.peak_K,r.target_K,r.target_pct);write("optics41",out);
 }
}
if(require.main===module){
 if(process.argv[2]==="laser")series();
 else {
   const data=[];
   for(const [m,q,t] of [["cold",1],["thermal",1],["A2",1],["A2",2],["A2",3],["A2",2,2],["A2",2,4]]){
     const x=threshold(m,q,t);data.push(x);
     console.log(m,q,x.lo_mJcm2,x.hi_mJcm2);write("melting41",data);
   }
 }
}
module.exports={laser,threshold};
