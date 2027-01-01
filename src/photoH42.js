"use strict";
// Dilute interstitial H probe. Sun et al., JAP 117, 045702 (2015),
// Eq. (17)-(19), Zs=1 limit. No feedback into the measured effective DH.
// Excess electron and hole densities are equal; all densities in cm^-3.
function fractions(T,excess,kD=1,kA=.05,ND=1.2e13){
 if(![T,excess,kD,kA,ND].every(Number.isFinite)||T<200||T>1685||excess<0||kD<=0||kA<=0||ND<0)
   throw RangeError("Некорректное состояние водорода.");
 const theta=8.617333262145e-5*T,Eg=1.17-4.73e-4*T*T/(636+T);
 const Nc=2.8e19*(T/300)**1.5,Nv=1.04e19*(T/300)**1.5;
 const ni2=Nc*Nv*Math.exp(-Eg/theta),n0=.5*ND+Math.sqrt(.25*ND*ND+ni2);
 const n=n0+excess,p=ni2/n0+excess;
 function ratio(level,k){
   const n1=Nc*Math.exp((level-Eg)/theta),p1=ni2/n1;
   return (k*n+p1)/(k*n1+p);
 }
 const b=2*ratio(Eg-.16,kD),a=.25*ratio(Eg*.5-.064,kA),den=1+b+b*a;
 return {plus:1/den,neutral:b/den,minus:b*a/den,degenerate:+(Math.max(n/Nc,p/Nv)>.1)};
}
function track(){
 const history=[];
 function sample(time_ns,dt_s,T_K,excess_cm3){
   const photo=fractions(T_K,excess_cm3);
   history.push({time_ns,dt_s,T_K,excess_cm3,...photo,darkNeutral:fractions(T_K,0).neutral,
     minNeutral:fractions(T_K,excess_cm3,1,.34).neutral,
     maxNeutral:fractions(T_K,excess_cm3,3.2,.02).neutral});
 }
 function summary(){
   const at=name=>history.reduce((a,b)=>a[name]>b[name]?a:b);
   return history.length?{hot:at("T_K"),injection:at("excess_cm3"),approximation:"DILUTE_STEADY_Z1"}:null;
 }
 return {history,sample,summary};
}
module.exports={fractions,track};
