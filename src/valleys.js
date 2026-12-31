"use strict";
// Three-dimensional k-space for silicon. Scaled momenta p_i = hbar*k_i /
// sqrt(2*m_i*q), so sum(p_i^2)=E(1+alpha*E) with E in eV. One state
// per spin per valley in scattering rates. All clocks exposed in ps.
const {q,h,e0,kB,vec}=require("./physics.js");
const hbar=h/(2*Math.PI),m0=9.1093837015e-31,rho=2329,sound=9040,eps=11.7*e0;
const C=Math.sqrt(2*q/m0)*1e-3; // nm/ps/sqrt(eV)
const bands=Array.from({length:8},(_,id)=>{
 const axis=id>>1,hole=id>=6;
 const mass=i=>hole?(id===6?.49:.16):(i===axis?.916:.19);
 const speed=i=>C/Math.sqrt(mass(i));
 return {id,hole,alpha:hole?0:.5,md:Math.cbrt(mass(0)*mass(1)*mass(2)),
         vx:speed(0),vy:speed(1),vz:speed(2),mx:mass(0),my:mass(1),mz:mass(2)};
});
const gamma=(e,a)=>e*(1+a*e);
const energy=(p2,a)=>2*p2/(1+Math.sqrt(1+4*a*p2));
const dos=(b,e)=>e<=0?0:Math.pow(2*b.md*m0/(hbar*hbar),1.5)*
   Math.sqrt(q*gamma(e,b.alpha))*(1+2*b.alpha*e)/(4*Math.PI*Math.PI);
// Representative intervalley phonon energies (meV) and zero-order
// deformation potentials (10^8 eV/cm). Parameters are a model choice,
// not values extracted from either the ICMNE abstract or Teng's data.
const silicon=[["g",12.06,.5],["g",18.53,.8],["g",62.04,11],
               ["f",18.96,.3],["f",47.39,2],["f",59.03,2]];
function mechanisms(id,T,settings){
 const b=bands[id],theta=kB*T/q;
 const ac=(b.hole?5:9)*q;
 const channels=[{kind:"acoustic",target:id,delta:0,perDOS:
   (2*Math.PI/hbar)*ac*ac*kB*T/(rho*sound*sound)*1e-12*settings.acoustic}];
 function optical(kind,meV,D,target,multiplicity){
   const hw=meV*.001,w=hw*q/hbar,occ=1/Math.expm1(hw/theta);
   const factor=settings.phonons*multiplicity*1e-12*Math.PI*(D*1e10*q)**2/(rho*w);
   for(const sign of [-1,1])channels.push({kind,target,delta:sign*hw,perDOS:factor*(sign>0?occ:1+occ)});
 }
 if(b.hole){
   for(const to of [6,7])optical("optical",63,6,to,1);
 }else{
   for(const [kind,hw,d] of silicon)optical(kind,hw,d,kind==="f"?id:id^1,kind==="f"?4:1);
 }
 // Independent sensitivity of the effective spherical valence-band
 // model. One multiplier preserves absorption/emission balance.
 if(b.hole)for(const c of channels)c.perDOS*=settings.holeRate??1;
 return channels;
}
// Non-degenerate, screened, first Born approximation. The angular
// distribution is proportional to [1 + b sin^2(theta/2)]^-2.
function impurity(b,e,T,screen_cm3){
 const ks2=q*q*screen_cm3*1e6/(eps*kB*T);
 const k2=2*b.md*m0*q*gamma(e,b.alpha)/(hbar*hbar);
 return {ratio:4*k2/ks2,perUnit:2*Math.PI/hbar*1e24*1e-12*(q*q/eps)**2*
   dos(b,e)/(ks2*(ks2+4*k2))};
}
function tableFor(id,T,cfg){
 const channels=mechanisms(id,T,cfg),b=bands[id],step=cfg.bin_meV*.001;
 const size=Math.ceil(4/step)+1,stride=channels.length;
 const cumulative=vec(size*stride),rates=vec(size),imp=vec(size),angle=vec(size);
 for(let i=0;i<size;i++){
   const e=i*step;
   let rate=0;
   for(let j=0;j<stride;j++){
     const c=channels[j];
     rate+=c.perDOS*dos(bands[c.target],e+c.delta);
     cumulative[i*stride+j]=rate;
   }
   rates[i]=rate;
   const ion=impurity(b,e,T,cfg.screen_cm3);
   imp[i]=cfg.impurities*ion.perUnit;angle[i]=ion.ratio;
 }
 return {channels,stride,cumulative,rates,imp,angle,step,last:size-1};
}
function makeTables(T,cfg){
 const electron=tableFor(0,T,cfg);
 return [electron,electron,electron,electron,electron,electron,tableFor(6,T,cfg),tableFor(7,T,cfg)];
}
// Positive flux through a plane for the equilibrium electron or hole
// reservoir. The density is proportional to sqrt(gamma)*gamma' exp(-E/kT).
// The flux distribution instead contains gamma exp(-E/kT).
function reservoir(T,hole){
 const start=hole?6:0,end=hole?8:6;
 const theta=kB*T/q,alpha=bands[start].alpha;
 const n=1024,step=25/n,energyCdf=vec(n),population=vec(end-start),flux=vec(end-start);
 let normalization=0;
 for(let i=0;i<n;i++){
   const x=(i+.5)*step,eta=alpha*theta;
   normalization+=Math.sqrt(x*(1+eta*x))*(1+2*eta*x)*Math.exp(-x)*step;
   energyCdf[i]=normalization;
 }
 // Analytic Maxwell-Boltzmann integral for parabolic bands.
 if(!alpha)normalization=Math.sqrt(Math.PI)/2;
 const factor=Math.sqrt(theta)*(1+2*alpha*theta)/(4*normalization);
 let total=0,sum=0;
 for(let i=start;i<end;i++){
   const b=bands[i],prob=b.md**1.5;
   total+=prob;sum+=prob*b.vx;
   population[i-start]=total;flux[i-start]=sum;
 }
 return {start,population,flux,theta,alpha,energyCdf,step,speed:factor*sum/total};
}
// Boundary distribution at fixed density (units of 10^18 cm^-3).
// Integrate over u=sqrt(E/kT) to remove the DOS singular derivative.
// Each band has two spins; degeneracy over valleys is explicit. Only
// incoming particles are drawn from this law. The silicon interior
// still uses the classical collision operator and potential reference.
function fermiReservoir(T,hole,density){
 if(!(T>0&&Number.isFinite(T)&&density>0&&Number.isFinite(density)))
   throw Error("Invalid Fermi reservoir");
 const bath=reservoir(T,hole),{theta,alpha,population,flux}=bath;
 const N=1024,du=Math.sqrt(48)/N;
 const populationCdf=vec(N),fluxCdf=vec(N),w=vec(N),j=vec(N),ex=vec(N);
 const masses=population.at(-1);
 const scale=masses*1e-24*(2*m0*q*theta/(hbar*hbar))**1.5/(2*Math.PI**2);
 let dilute=0;
 for(let i=0;i<N;i++){
   const u=(i+.5)*du,x=u*u,g=x*(1+alpha*theta*x);
   ex[i]=Math.exp(x);
   w[i]=2*du*u*Math.sqrt(g)*(1+2*alpha*theta*x);
   j[i]=2*du*u*g;
   dilute+=w[i]/ex[i];
 }
 function integral(eta,record){
   const factor=Math.exp(-eta);
   let a=0,b=0;
   for(let i=0;i<N;i++){
     const f=1/(1+factor*ex[i]);
     a+=w[i]*f;
     if(record){
       b+=j[i]*f;
       populationCdf[i]=a;fluxCdf[i]=b;
     }
   }
   return scale*a;
 }
 let lo=Math.log(density/(scale*dilute))-1,hi=16;
 if(lo>=hi||integral(hi,false)<density)throw Error("Fermi density outside quadrature range");
 for(let k=0;k<52;k++){
   const mid=.5*(lo+hi);
   if(integral(mid,false)<density)lo=mid;else hi=mid;
 }
 const eta=.5*(lo+hi),resolved=integral(eta,true);
 const speed=.25*Math.sqrt(theta)*flux.at(-1)/masses*fluxCdf.at(-1)/populationCdf.at(-1);
 return {...bath,eta,resolved,speed,energyCdf:populationCdf,fluxCdf,du};
}
function pick(cdf,u){
 let lo=0,hi=cdf.length-1;
 const target=cdf[hi]*u;
 while(lo<hi){
   const mid=(lo+hi)>>1;
   if(cdf[mid]<target)lo=mid+1;else hi=mid;
 }
 return lo;
}
function thermal(r,rand,side=0){
 const band=r.start+pick(side?r.flux:r.population,rand());
 let e;
 if(r.fluxCdf){
   const cdf=side?r.fluxCdf:r.energyCdf;
   const u=rand(),i=pick(cdf,u),prev=i?cdf[i-1]:0;
   const root=r.du*(i+(u*cdf.at(-1)-prev)/(cdf[i]-prev));
   e=r.theta*root*root;
 }else if(!side){
   const u=rand(),i=pick(r.energyCdf,u),prev=i?r.energyCdf[i-1]:0;
   e=r.theta*r.step*(i+(u*r.energyCdf.at(-1)-prev)/(r.energyCdf[i]-prev));
 }else{
   const t=2*r.theta*r.alpha;
   const extra=rand()<t/(1+t)?rand():1;
   e=-r.theta*Math.log(rand()*rand()*extra);
 }
 const norm=Math.sqrt(gamma(e,r.alpha)),cos=side?side*Math.sqrt(rand()):2*rand()-1;
 const angle=2*Math.PI*rand(),trans=norm*Math.sqrt(1-cos*cos);
 return {band,px:norm*cos,py:trans*Math.sin(angle),pz:trans*Math.cos(angle)};
}
function otherValley(id,u){
 // One of four valleys in the two different longitudinal directions.
 return ((id&~1)+2+Math.floor(4*u))%6;
}
module.exports={bands,gamma,energy,dos,mechanisms,impurity,makeTables,thermal,reservoir,fermiReservoir,pick,otherValley};
