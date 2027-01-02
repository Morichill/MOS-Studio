"use strict";
// Local 300 K transport of cooled Si at fixed electron/hole densities.
// The short-range well is a sensitivity model, NOT a VO2 pseudopotential.
// Units: eV, nm, ps, cm^-3, cm^2/(V s). See docs/Scatter-2.23.md.
const V=require("./valleys.js"),T=require("./transport41.js"),C=require("./centres42.js");
const {q,kB,h}=require("./physics.js");
const m0=9.1093837015e-31,hbar=h/(2*Math.PI),pi=Math.PI;
const defaults=Object.freeze({
 n_cm3:1086285396389512.8,p_cm3:1076083641233964.2,nd_cm3:1.2e13,muN:1200,muP:420,
 voN_cm2:2e-16,voP_cm2:1.5e-14,voAcceptor_eV:.17,
 vo2StarFraction:0,vo2Star_eV:.05,vo2StarN_cm2:2e-16,vo2StarP_cm2:1.5e-14,
 vo2Scale:1,radius_nm:.235,lengthN_nm:.20378337367127153,lengthP_nm:.37253111398986233,
 order:12,lmax:4
});
const empty=Object.freeze({initial:0,vo:0,vo2:0,extraNeutral:0,extraNegative:0,extraPositive:0});
function valid(x,min,max,key){
 if(!Number.isFinite(x)||x<min||x>max)throw RangeError(key+" outside ["+min+", "+max+"]");
 return x;
}
function merge(raw,base){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw TypeError("Expected an object");
 for(const k of Object.keys(raw))if(!Object.hasOwn(base,k))throw TypeError("Unknown scattering parameter "+k);
 return {...base,...raw};
}
function options(raw){
 const c=merge(raw,defaults);
 for(const [k,v] of Object.entries(c)){
   if(k.endsWith("_cm3"))valid(v,0,1e21,k);
   if(k.endsWith("_cm2"))valid(v,1e-30,1e-8,k);
   if(k.endsWith("_eV"))valid(v,.01,.55,k);
   if(k.startsWith("mu"))valid(v,1e-6,1e6,k);
   if(k.startsWith("length"))valid(v,0,2,k);
 }
 valid(c.vo2StarFraction,0,1,"vo2StarFraction");valid(c.vo2Scale,0,4,"vo2Scale");
 valid(c.radius_nm,.1,.4,"radius_nm");
 if(!Number.isInteger(c.lmax)||!Number.isInteger(c.order))throw TypeError("Integer lmax, order required");
 valid(c.lmax,0,10,"lmax");valid(c.order,4,48,"order");
 return c;
}
// Invert |a|=R(tan(u)/u-1) on 0 <= u < pi/2. This branch has no
// bound state. We use |a| because the signed scattering length is negative.
function strength(length,radius){
 if(!length)return 0;
 let lo=0,hi=.5*pi;
 const ratio=length/radius;
 for(let j=0;j<52;j++){
   const u=(lo+hi)/2,z=u*u;
   const t=z<1e-4?z*(1/3+z*(2/15+z*(17/315+62*z/2835))):Math.tan(u)/u-1;
   if(t<ratio)lo=u;else hi=u;
 }
 return (lo+hi)/2;
}
// Normalized regular spherical Bessel J_l(x)=(2l+1)!! j_l(x)/x^l.
// The thermal grid has x<1.6. Evaluate directly to avoid upward recurrence
// and loss of significance close to threshold.
function regular(l,x2){
 let term=1,sum=1;
 for(let j=1;j<=24;j++){
   term*=-x2/(2*j*(2*l+2*j+1));sum+=term;
   if(Math.abs(term)<1e-17)break;
 }
 return sum;
}
function gauss(n){
 const nodes=Array(n);
 for(let i=0;i<Math.ceil(n/2);i++){
   let x=Math.cos(pi*(i+.75)/(n+.5)),d;
   for(let j=0;j<24;j++){
     let a=1,b=x;
     for(let l=2;l<=n;l++){const z=((2*l-1)*x*b-(l-1)*a)/l;a=b;b=z}
     d=n*(a-x*b)/(1-x*x);
     if(Math.abs(b/d)<3e-16)break;
     x-=b/d;
   }
   const w=1/((1-x*x)*d*d);
   nodes[i]=[(1-x)/2,w];nodes[n-1-i]=[(1+x)/2,w];
 }
 return nodes;
}
const angles=gauss(12);
// Born angular integral of the Fourier transform of a spherical well.
// t=(1-cos chi)/2. Transport weight 2t, not the total cross section.
function bornForm(x2){
 let integral=0;
 for(const [t,w] of angles){
   const f=regular(1,4*x2*t)/3;
   integral+=2*t*w*f*f;
 }
 return integral;
}
// Phase matching of j_l(y) inside to j_l(x) cos(delta)-n_l(x) sin(delta).
// Use Y_l=-x^(l+1) n_l(x)/(2l-1)!! to remove the singularity at the origin.
// If the series is cut after l=L, delta_(L+1)=0 closes the transport sum.
function well(x,u,R,L){
 if(!u)return 0;
 if(!x)return 4*pi*R*R*(Math.tan(u)/u-1)**2;
 const x2=x*x,y2=x2+u*u;
 if(u<1e-5)return 4*pi*R*R*u**4*bornForm(x2);
 let J=regular(0,x2),K=regular(0,y2);
 let Y=Math.cos(x),Y1=Y+x*Math.sin(x);
 let factor=x,previous=0,sum=0;
 for(let l=0;l<=L;l++){
   const J1=regular(l+1,x2),K1=regular(l+1,y2);
   const inner=y2*K1/(2*l+3);
   const num=factor*(inner*J-x2*J1*K/(2*l+3));
   const den=(2*l+1)*Y1*K-inner*Y;
   const phase=Math.atan2(num,den);
   if(l)sum+=l*Math.sin(phase-previous)**2;
   previous=phase;
   const ratio=x2/((2*l+1)*(2*l+3)),next=Y1-ratio*Y;
   factor*=ratio;J=J1;K=K1;Y=Y1;Y1=next;
 }
 return 4*pi*R*R*(sum+(L+1)*Math.sin(previous)**2)/x2;
}
function crossSection(k_nm,length_nm,radius_nm=.235,lmax=4){
 valid(radius_nm,.1,.4,"radius_nm");valid(k_nm,0,4,"k_nm");valid(length_nm,0,8,"length_nm");
 valid(lmax,0,10,"lmax");if(!Number.isInteger(lmax))throw TypeError("Integer lmax required");
 const u=strength(length_nm,radius_nm),x=k_nm*radius_nm;
 return {u,partial_nm2:x?well(x,u,radius_nm,lmax):4*pi*length_nm**2,
   born_nm2:4*pi*radius_nm**2*u**4*bornForm(x*x)};
}
function logTerm(x){
 if(x<.001)return x*x*(.5+x*(-2/3+x*(.75+x*(-.8+x*5/6))));
 return Math.log1p(x)-x/(1+x);
}
// Same thermal measure, energy grid and phonon normalization as transport41.
// Each band is represented by its equal-density-of-states sphere.
function thermal(c,hole,Tk,phScale,screen){
 const theta=kB*Tk/q,nodes=gauss(c.order),rows=[];
 const R=c.radius_nm,length=hole?c.lengthP_nm:c.lengthN_nm,u=strength(length,R);
 let norm=0;
 for(const id of hole?[6,7]:[0]){
   const band=V.bands[id],m=band.md*m0;
   const events=V.mechanisms(id,Tk,{acoustic:phScale,phonons:phScale,holeRate:1});
   const edges=new Set([1e-6,1e-4,.01,.1,1,6,16,40].map(v=>theta*v));
   for(const e of events)if(e.delta<0)edges.add(-e.delta);
   let left=0;
   for(const right of [...edges].sort((a,b)=>a-b)){
     for(const [z,w] of nodes){
       const E=left+(right-left)*z*z;
       const weight=w*2*z*(right-left)*Math.exp(-E/theta)*V.dos(band,E);
       norm+=weight;
       const gamma=V.gamma(E,band.alpha),eta=1+2*band.alpha*E;
       const v2=(band.vx**2+band.vy**2+band.vz**2)*gamma/(9*eta**2);
       let phonon=0;
       for(const e of events)phonon+=e.perDOS*V.dos(V.bands[e.target],E+e.delta);
       const {perUnit,ratio}=V.impurity(band,E,Tk,1e18);
       const ion=perUnit*2*(1+ratio)/(ratio*ratio)*logTerm(ratio*1e18/screen)*1e-18;
       const k=Math.sqrt(2*m*q*gamma)/hbar,x=k*R*1e-9;
       const speed=hbar*k/(m*eta),unit=speed*1e-24;
       rows.push({weight:weight*v2,x,phonon,ion,unit,
         ref:unit*well(x,u,R,c.lmax),born:unit*4*pi*R*R*bornForm(x*x)});
     }
     left=right;
   }
 }
 const factor=.01/(theta*norm);
 for(const row of rows)row.weight*=factor;
 return {rows,length};
}
// Validation against the vacancy-only calculation (no phonon rate).
function freeVacancy(T_K,concentration,settings={}){
 valid(T_K,50,500,"T_K");valid(concentration,1,1e21,"vacancy_cm3");
 const c=options(settings),result={};
 for(const hole of [false,true]){
   const suffix=hole?"P":"N";
   const {rows,length}=thermal(c,hole,T_K,1,1e15),u=strength(length,c.radius_nm);
   if(!u)throw RangeError("Vacancy length must be positive");
   result["partial"+suffix]=rows.reduce((m,r)=>m+r.weight/r.ref,0)/concentration;
   result["born"+suffix]=rows.reduce((m,r)=>m+r.weight/(r.born*u**4),0)/concentration;
 }
 return result;
}
// Neutral rates are summed before thermal averaging. The ion-only wave
// correction comes from centres42, and is added to the inverse mobility.
// This deliberately does not pretend to include interference between
// the core and the screened field of one charged centre.
function neutralIncrement(grid,c,s,scale,born=false){
 const u=strength(grid.length*scale,c.radius_nm);
 let before=0,after=0,delta=0;
 const refU=born?strength(grid.length,c.radius_nm)**4:0;
 for(const r of grid.rows){
   const b=r.phonon+(c.nd_cm3+s.ions)*r.ion;
   const scattering=born?r.born*(s.neutral*refU+s.product*u**4):
     s.neutral*r.ref+(s.product?s.product*r.unit*well(r.x,u,c.radius_nm,c.lmax):0);
   const v=r.weight/b;
   before+=v;after+=r.weight/(b+scattering);
   delta+=v*scattering/(b+scattering);
 }
 return delta/(before*after);
}
function critical(grid,c,before,after,ionicChange){
 if(!after.product||!grid.length)return -1;
 const baseline=neutralIncrement(grid,c,before,0);
 const loss=scale=>ionicChange+neutralIncrement(grid,c,after,scale)-baseline;
 const left=loss(0),right=loss(4);
 // A sub-ulp population can leave a zero plateau over the entire interval.
 if(left>0||right<0||right-left<=64*Number.EPSILON*Math.max(baseline,Math.abs(ionicChange)))return -1;
 let lo=0,hi=4;
 for(let j=0;j<28;j++){
   const mid=(lo+hi)/2;
   if(loss(mid)>0)hi=mid;else lo=mid;
 }
 return (lo+hi)/2;
}
function occupancy(n,p,E,sn,sp){
 const n1=2.8e19*Math.exp(-E*q/(300*kB)),p1=1e20/n1;
 return (sn*n+sp*p1)/(sn*(n+n1)+sp*(p+p1));
}
function create(raw={}){
 const c=options(raw),{n_cm3:n,p_cm3:p,nd_cm3:nd}=c;
 const table=T.create({screenBins:0,order:c.order});
 const diag=table.diagnostics(n,p);
 const grids=[thermal(c,false,300,table.phononScaleN,diag.screen_cm3),
              thermal(c,true,300,table.phononScaleP,diag.screen_cm3)];
 const voMinus=occupancy(n,p,c.voAcceptor_eV,c.voN_cm2,c.voP_cm2);
 const vo2StarMinus=occupancy(n,p,c.vo2Star_eV,c.vo2StarN_cm2,c.vo2StarP_cm2);
 function state(vo,vo2,neutral=0,extraNegative=0,positive=0){
   const star=vo2*c.vo2StarFraction*vo2StarMinus;
   const negative=vo*voMinus+star+extraNegative,ions=negative+positive;
   return {ions,star,neutral:neutral+vo*(1-voMinus),product:vo2-star,
     born:table.excessInverse(n,p,nd,ions),wave:C.correction(n+p,nd,negative,positive)};
 }
 return function evaluate(input={}){
   const d=merge(input,empty);
   for(const [k,v] of Object.entries(d))valid(v,0,1e21,k);
   const b=state(d.initial,0),a=state(d.vo,d.vo2,d.extraNeutral,d.extraNegative,d.extraPositive);
   const out={voMinus,vo2StarMinus,vo2StarIons_cm3:a.star,vo2Scale:c.vo2Scale,
     chargedInitial_cm3:b.ions,chargedFinal_cm3:a.ions,chargeMargin_cm3:b.ions-a.ions,
     waveExtrapolated:+(b.wave.waveExtrapolated||a.wave.waveExtrapolated),
     screenClamped:+diag.screenClamped,degenerate:+diag.degenerate};
   for(const [i,suffix] of ["N","P"].entries()){
     const grid=grids[i],mu=c["mu"+suffix];
     const bi=b.born["inv"+suffix],ai=a.born["inv"+suffix];
     const bw=bi*b.wave["factor"+suffix],aw=ai*a.wave["factor"+suffix];
     const bn=neutralIncrement(grid,c,b,0),an=neutralIncrement(grid,c,a,c.vo2Scale);
     const ppm=(x,y)=>1e6*mu*(x-y)/(1+mu*y);
     const threshold=critical(grid,c,b,a,aw-bw);
     out["bornPpm"+suffix]=ppm(bi,ai);
     out["wavePpm"+suffix]=ppm(bw,aw);
     out["wellBornPpm"+suffix]=ppm(bw+neutralIncrement(grid,c,b,0,true),
       aw+neutralIncrement(grid,c,a,c.vo2Scale,true));
     out["corePpm"+suffix]=ppm(bw+bn,aw+an);
     out["initialMu"+suffix]=mu/(1+mu*(bw+bn));
     out["finalMu"+suffix]=mu/(1+mu*(aw+an));
     out["criticalScale"+suffix]=threshold;
     out["critical"+suffix+"_nm"]=threshold<0?-1:threshold*grid.length;
   }
   return out;
 };
}
module.exports={create,defaults,crossSection,freeVacancy,occupancy};
