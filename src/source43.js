"use strict";
// Gross excess V-I pair production in solid silicon. No post-creation
// survival, diffusive capture, or reservoir depletion is included here.
// See docs/Source-2.23.md for the separation between data and assumptions.
const sites_cm3=2.329/28.0855*6.02214076e23;
const kB_eVK=8.617333262145e-5;
const defaults=Object.freeze({fpBarrier_eV:6.88,fpAttempt_s1:1e13,yieldPair:1e-10,fpOrder:1,fpRef_cm3:1e19});
const limits=Object.freeze({fpBarrier_eV:[2,12],fpAttempt_s1:[0,1e16],yieldPair:[0,1],fpOrder:[1,3],fpRef_cm3:[1e15,1e22]});
for(const range of Object.values(limits))Object.freeze(range);

function create(c={}){
 const p={...defaults,...c};
 for(const [name,[lo,hi]] of Object.entries(limits)){
   const v=p[name];
   if(!Number.isFinite(v)||v<lo||v>hi||(name==="fpOrder"&&!Number.isInteger(v)))
     throw RangeError("Недопустимый параметр источника пар Френкеля: "+name);
 }
 const {fpOrder:order,fpRef_cm3:reference,yieldPair:Y}=p;
 const activation=p.fpBarrier_eV/kB_eVK,frequency=sites_cm3*p.fpAttempt_s1;
 function rate(T_K){
   if(!(Number.isFinite(T_K)&&T_K>0&&T_K<1685))throw RangeError("Ожидается температура твёрдой фазы Si в К.");
   return frequency*Math.exp(-activation/T_K);
 }
 // Rate integrated with respect to the number of photogenerated pairs.
 // Across each step n is linear in cumulative generation. The mean is
 // exact for the resulting degree 0, 1 or 2 polynomial, even at the cap.
 const cap=order===1||!Y?Infinity:reference*(order===2?1/Y:1/Math.sqrt(Y));
 function mean(a,b){
   if(order===1||!Y)return Y;
   const lo=Math.min(a,b),hi=Math.max(a,b);
   if(lo>=cap)return 1;
   const edge=Math.min(cap,hi),x=lo/reference,z=edge/reference;
   const m=Y*(order===2?(x+z)/2:(x*x+x*z+z*z)/3);
   return hi<=cap?Math.min(m,1):1-(1-m)*(edge-lo)/(hi-lo);
 }
 function yieldAt(n_cm3){
   if(!Number.isFinite(n_cm3)||n_cm3<0)throw RangeError("Ожидается неотрицательная плотность носителей.");
   return mean(n_cm3,n_cm3);
 }
 return {rate,yieldAt,mean,cap,order};
}

// The solver calls this with enthalpy in J/m³, time in s, then mobile
// excess and *cumulative* generated e-h pairs, both in m⁻³. Save each
// gross contribution in cm⁻³ per pulse. Repetition and survival are external.
function observer(c,g,lut,out,T0){
 const {rate,mean,cap,order}=create(c);
 const base=rate(T0),rise=lut.t.map(d=>{
   // End guard point of the enthalpy table may be just above solidus.
   // Evaluate it only for interpolation from below, not as a physical state.
   const T=T0+d;
   return T>=1685?sites_cm3*(c.fpAttempt_s1??defaults.fpAttempt_s1)*
     Math.exp(-(c.fpBarrier_eV??defaults.fpBarrier_eV)/(kB_eVK*T))-base:rate(T)-base;
 });
 const arr=()=>new Float64Array(g.k);
 const th=out.thermalFP=arr(),ph=out.photoFP=arr();
 const lastRate=arr(),lastPairs=arr(),lastN=order===1?null:arr();
 out.fpCapped=false;
 return function advance(h,dt,carriers,pairs){
   if(!(dt>0&&Number.isFinite(dt))||h.length!==g.k||carriers.length!==g.k||pairs.length!==g.k)
     throw RangeError("Неправильный шаг или размер сетки источника пар Френкеля.");
   for(let i=0;i<g.k;i++){
     if(!(h[i]>=0&&h[i]<lut.limit&&pairs[i]>=lastPairs[i]&&carriers[i]>=0&&Number.isFinite(pairs[i]+carriers[i])))
       throw RangeError("Некорректная история генерации в твёрдом Si.");
     const x=h[i]/lut.step,j=x|0,r=rise[j]+(x-j)*(rise[j+1]-rise[j]);
     th[i]+=.5*dt*(r+lastRate[i]);
     lastRate[i]=r;
     const n=carriers[i]*1e-6,dG=(pairs[i]-lastPairs[i])*1e-6;
     if(dG>0){
       const old=lastN?lastN[i]:0;
       if(old>cap||n>cap)out.fpCapped=true;
       ph[i]+=dG*mean(old,n);
       lastPairs[i]=pairs[i];
     }
     if(lastN)lastN[i]=n;
   }
 };
}
module.exports={sites_cm3,kB_eVK,defaults,limits,create,observer};
