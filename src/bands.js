"use strict";
// Density of electron-hole PAIRS in m^-3, time in s. The optical DOS
// masses (including valley multiplicity) are distinct from Drude masses.
const L=require("./physics.js"),S=require("./screening.js");
const {q,h,c,pi,e0,kB}=L,m0=9.1093837e-31;
const E0=L.materials.si.gap,excess=2*h*c/(1550e-9*q)-E0;
const defaults={narrow:true,pauli:true,ionize:true,recombination:"blend",
  auger_cm6:L.materials.si.Ca,crossover_cm3:1e19,width_eV:excess/3,epsilon:11.7};
const modes=["wang","auger","blend"];
function settings(input={}){
 if(!input||typeof input!=="object"||Array.isArray(input))throw Error("Invalid band settings");
 const p={...defaults,...input};
 if(Object.keys(p).some(k=>!Object.hasOwn(defaults,k)||typeof p[k]!==typeof defaults[k]||
    (typeof p[k]==="number"&&!Number.isFinite(p[k])))||!modes.includes(p.recombination)||
    p.auger_cm6<1e-32||p.auger_cm6>1e-29||p.crossover_cm3<1e17||p.crossover_cm3>1e22||
    p.width_eV<.02||p.width_eV>1||p.epsilon<5||p.epsilon>25)throw Error("Invalid band settings");
 return p;
}
const nodes=S.rule(64,1);
// Normalized F_{1/2}. Substitute x=s² and split off the occupied core.
function fermi(eta){
 if(eta<-14){
   const z=Math.exp(eta);
   return z*(1-z/Math.sqrt(8)+z*z/(3*Math.sqrt(3)));
 }
 const lo=Math.sqrt(Math.max(0,eta-42)),span=Math.sqrt(Math.max(1,eta+42))-lo;
 let sum=lo**3/3;
 for(const {x,weight} of nodes){
   const t=lo+x*span;
   sum+=weight*span*t*t/(1+Math.exp(t*t-eta));
 }
 return 4*sum/Math.sqrt(pi);
}
function inverse(ratio){
 if(!ratio)return -Infinity;
 if(ratio<1e-6)return Math.log(ratio)+ratio/Math.sqrt(8);
 let lo=Math.log(ratio),hi=lo+3+(ratio*3*Math.sqrt(pi)/4)**(2/3);
 for(let i=0;i<39;i++){
   const m=(lo+hi)*.5;
   if(fermi(m)<ratio)lo=m;else hi=m;
 }
 return .5*(lo+hi);
}
const states=(m,width)=>2*(2*pi*m*m0*width*q/(h*h))**1.5;
const phase=S.rule(32,pi/2).map(({x,weight})=>({u:Math.sin(x)**2,w:weight*4/pi*Math.sin(2*x)**2}));
function blocking(delta,theta,e,hole){
 let sum=0;
 for(const {u,w} of phase){
   const a=1/(1+Math.exp(delta*u/theta-e)),b=1/(1+Math.exp(delta*(1-u)/theta-hole));
   sum+=w*(1-a-b);
 }
 // Passive model. Population inversion needs a gain-enabled wave solver.
 return Math.max(0,Math.min(1,sum));
}
function make(input,gammaPair=1.7e-9,perDecade=80){
 const p=settings(input);
 if(!(Number.isFinite(gammaPair)&&gammaPair>=0&&gammaPair<=1e-5&&
     Number.isInteger(perDecade)&&perDecade>=8&&perDecade<=256))throw Error("Invalid band table");
 const nc=states(1.08,p.width_eV),nv=states(.56,p.width_eV);
 // Coulomb scale at the Wigner-Seitz radius. Smooth at the origin
 // in energy, with a continuation beyond the intended density range.
 const scale=p.narrow?q/(4*pi*e0*p.epsilon)*Math.cbrt(4*pi/3):0;
 const limit=.4,cap=scale?(limit/scale)**3:Infinity;
 const shift=n=>Math.min(limit,scale*Math.cbrt(n));
 function energy(n){
   return q*(n<=cap?n*(E0-.75*scale*Math.cbrt(n)):n*(E0-limit)+.25*limit*cap);
 }
 const w=gammaPair*1e-6,C=p.auger_cm6*1e-12,Ns=p.crossover_cm3*1e6;
 const blend=p.recombination==="blend",auger=p.recombination==="auger";
 function fraction(n){
   return blend?1/(1+(n/Ns)**2):auger?0:1;
 }
 function coefficient(n){
   const u=fraction(n);
   return w*u+C*n*(1-u);
 }
 // Positive, exact Riccati step with midpoint predictor for R(n)/n².
 // Split stiff dark steps as well as very large injections.
 function decay(n,dN,dt){
   const rate=globalThis.PulsePair.decay;
   if(!blend&&!auger)return rate(n,dN,dt,w);
   let left=dt;
   const source=dN/dt;
   while(left>0){
     const peak=n+left*source;
     const step=Math.min(left,.15/(coefficient(peak)*peak));
     const mid=rate(n,.5*step*source,.5*step,coefficient(n));
     n=rate(n,step*source,step,coefficient(mid));
     left-=step;
   }
   return n;
 }
 function point(n){
   if(!(Number.isFinite(n)&&n>=0&&n<=1e32))throw Error("Invalid pair density");
   const delta=shift(n),gap=E0-delta;
   const e=inverse(n/nc),hp=inverse(n/nv);
   const free=p.pauli?blocking(excess+delta,p.width_eV,e,hp):1;
   const ratio=free*(1+delta/excess)**2;
   return {density_cm3:n*1e-6,gap_eV:gap,shift_eV:delta,pauli:free,betaRatio:ratio,
     pair_eV:n?energy(n)/(q*n):E0,wangWeight:fraction(n),rate_ps:coefficient(n)*n*1e-12,
     tau_ps:n&&coefficient(n)?1e12/(coefficient(n)*n):null};
 }
 const n0=1e16,s=perDecade/Math.LN10,last=14*perDecade+1;
 const table=Float64Array.from({length:last+1},(_,i)=>point(i?n0*Math.exp((i-1)/s):0).betaRatio);
 function beta(n){
   if(!(n>=0&&n<=1e32))throw Error("Density outside band table");
   const x=n<n0?n/n0:Math.min(last,1+s*Math.log(n/n0)),i=Math.min(last-1,x|0);
   return table[i]+(x-i)*(table[i+1]-table[i]);
 }
 // Impact follows the optical reaction. Use the mean mobile energy over
 // the step with exponential cooling and uniform energy injection.
 function impact(n,hot,source,dt,tau){
   if(!p.ionize||!n||!(hot+source>0))return 0;
   const x=dt/tau,res=-Math.expm1(-x)/x;
   const mean=hot*res+source*(x<1e-5?.5-x/6:(1-res)/x);
   const theta=mean/(3*n*q);
   const count=3.6e10*dt*n*Math.exp(-1.5*(E0-shift(n))/theta);
   return Math.min(count,(hot+source)/(E0*q));
 }
 return {p,nc,nv,point,beta,shift,energy,decay,impact,coefficient,fraction,C,w};
}
function curve(model){
 return Array.from({length:301},(_,i)=>model.point(10**(22+i/50)));
}
// Return Auger energy to carriers and the empirical two-body loss to
// the lattice. Track correlation work when diffusion dilutes a packet.
function reservoir(law,g){
 const pair=L.vec(g.k),energy=law.energy;
 let induced=0,cost=0,recycled=0,work=0,removed=0,three=0;
 function react(n,hot,H,source,dN,dU,dt,tau){
   for(let a=0;a<g.k;a++){
     const v=g.volume[a],initial=n[a],total=initial+dN[a];
     const next=law.decay(initial,dN[a],dt),lost=total-next;
     const u=energy(total),out=energy(next),released=u-out;
     const mid=.5*(initial+next),weight=law.fraction(mid),ca=law.C*mid*(1-weight);
     const share=ca?ca/(law.w*weight+ca):0;
     const mobile=Math.max(0,dU[a]-(u-pair[a]))+share*released;
     H[a]+=(1-share)*released;
     const added=law.impact(next,hot[a],mobile,dt,tau);
     n[a]=next+added;pair[a]=added?energy(n[a]):out;
     const spent=pair[a]-out;
     const fraction=spent?Math.max(0,1-spent/(hot[a]+mobile)):1;
     hot[a]*=fraction;source[a]=mobile*fraction;
     induced+=added*v;cost+=spent*v;recycled+=share*released*v;
     removed+=lost*v;three+=share*lost*v;
   }
 }
 function mix(n,H,carrier,dt,tmp){
   L.transport(pair,g,carrier,dt,tmp);
   for(let a=0;a<g.k;a++){
     const u=energy(n[a]),delta=pair[a]-u;
     H[a]+=delta;work+=delta*g.volume[a];pair[a]=u;
   }
 }
 const totals=()=>({impactPairs:induced,impact_nJ:cost*1e9,auger_nJ:recycled*1e9,
   mixing_nJ:work*1e9,lostPairs:removed,augerPairs:three});
 return {pair,react,mix,totals};
}
module.exports={settings,defaults,modes,make,fermi,inverse,states,blocking,curve,reservoir};
