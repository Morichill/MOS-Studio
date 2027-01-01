"use strict";
// Weak-field, bulk Si. Densities in cm^-3, mobility in cm^2/(V s).
// Ion concentration means sum_j N_j <Z_j^2> for static scattering.
// Free carriers determine screening, independently of this sum.
const {q,kB,e0,h}=require("./physics.js"),V=require("./valleys.js");
const m0=9.1093837015e-31,eps=11.7*e0,reference=1e18,screenFloor=1e12;
const bohr_nm=1e9*4*Math.PI*eps*(h/(2*Math.PI))**2/(m0*q*q);
const channels={acoustic:1,phonons:1,holeRate:1};
function checkTemperature(T){
 if(!Number.isFinite(T)||T<250||T>500)throw RangeError("Si transport: 250 ≤ T ≤ 500 K");
}
function density(N){
 if(!Number.isFinite(N)||N<0||N>1e22)throw RangeError("Si transport density outside [0, 1e22] cm^-3");
 return N;
}

// Arora, Hauser & Roulston (1982), engineering coefficients as tabulated
// in the Xyce 7.6 Reference Guide, table 2-179. Majority-carrier fit.
// The default kinetic model uses ONLY the N -> 0 extrapolation.
function arora(T,N){
 checkTemperature(T);density(N);
 const t=T/300,a=.88*t**(-.146),x=N/t**2.4;
 return {muN:88*t**(-.57)+1252*t**(-2.33)/(1+(x/1.26e17)**a),
         muP:54.3*t**(-.57)+407*t**(-2.23)/(1+(x/2.35e17)**a)};
}

// Gauss-Legendre on (0,1). No endpoints at square-root thresholds.
function gauss(order){
 const nodes=Array(order);
 for(let i=0;i<Math.ceil(order/2);i++){
   let x=Math.cos(Math.PI*(i+.75)/(order+.5)),derivative;
   for(let j=0;j<20;j++){
     let a=1,b=x;
     for(let k=2;k<=order;k++){
       const c=((2*k-1)*x*b-(k-1)*a)/k;
       a=b;b=c;
     }
     derivative=order*(a-x*b)/(1-x*x);
     if(Math.abs(b/derivative)<2e-16)break;
     x-=b/derivative;
   }
   const w=1/((1-x*x)*derivative**2);
   nodes[i]=[(1-x)/2,w];nodes[order-i-1]=[(1+x)/2,w];
 }
 return nodes;
}

// Split at phonon emission thresholds. E = left + (right-left) u^2
// also resolves the low-energy transition between screened and bare ions.
function integrate(theta,events,nodes,visit){
 const edges=new Set([0,1e-6*theta,1e-4*theta,.01*theta,.1*theta,theta,6*theta,16*theta,40*theta]);
 for(const event of events)if(event.delta<0)edges.add(-event.delta);
 let left=0;
 for(const right of [...edges].sort((a,b)=>a-b)){
   if(right===left)continue;
   for(const [u,w] of nodes){
     const E=left+(right-left)*u*u;
     visit(E,w*2*u*(right-left)*Math.exp(-E/theta));
   }
   left=right;
 }
}

// Λ(b) = ln(1+b) - b/(1+b) where b = 4 k² / k_s².
// The series avoids subtracting two almost equal numbers.
function coulomb(b){
 if(b<.001)return b*b*(.5+b*(-2/3+b*(.75+b*(-.8+b*5/6))));
 return Math.log1p(b)-b/(1+b);
}
function scattering(band,E,T){
 const {perUnit,ratio}=V.impurity(band,E,T,reference);
 // Multiply by Λ(4 k²/k_s²) to obtain the transport (not total)
 // frequency in ps^-1 per 10^18 cm^-3, identical to the angular law
 // of flight.js integrated with weight 1-cos(chi).
 return {ratio,amplitude:perUnit*2*(1+ratio)/(ratio*ratio)};
}

function carrier(T,hole,nodes,target){
 const theta=kB*T/q,weight=[],amplitude=[],ratio=[];
 const momentum=[],contact=[],erginsoy=[];
 let normal=0;
 // The six conduction valleys have equal DOS and rates. Average
 // v_x² over the longitudinal and both transverse axes exactly.
 for(const b of hole?[V.bands[6],V.bands[7]]:[V.bands[0]]){
   const events=V.mechanisms(b.id,T,channels);
   const v2=(b.vx*b.vx+b.vy*b.vy+b.vz*b.vz)/3;
   integrate(theta,events,nodes,(E,dE)=>{
     const w=dE*V.dos(b,E),vx2=v2*V.gamma(E,b.alpha)/(3*(1+2*b.alpha*E)**2);
     let ph=0;
     for(const c of events)ph+=c.perDOS*V.dos(V.bands[c.target],E+c.delta);
     const s=scattering(b,E,T);
     normal+=w;
     weight.push(w*vx2/ph);
     ratio.push(s.ratio);
     amplitude.push(s.amplitude/ph);
     // Wave number in nm^-1 and group speed in m/s, on an equal-DOS
     // sphere. Rates use one 10^18 cm^-3 of independent neutral centres.
     const m=b.md*m0,hbar=h/(2*Math.PI);
     const k=Math.sqrt(2*m*q*V.gamma(E,b.alpha))/hbar;
     const v=hbar*k/(m*(1+2*b.alpha*E));
     momentum.push(k*k*1e-18);
     contact.push(4*Math.PI*v*1e-6/ph);
     erginsoy.push(20*(bohr_nm/b.md)*1e-9*hbar*1e12/(m*ph));
   });
 }
 const unit=.01/(theta*normal); // 1 nm²/ps = 0.01 cm²/s
 const raw=unit*weight.reduce((s,v)=>s+v,0);
 const scale=target?raw/target:1;
 return {
   raw,scale,effectiveDOS:normal*q*2*(hole?1:6)*1e-6,
   weight:Float64Array.from(weight,w=>unit*w/scale),
   ratio:Float64Array.from(ratio),
   k2:Float64Array.from(momentum),
   contact:Float64Array.from(contact,a=>a/scale),
   erginsoy:Float64Array.from(erginsoy,a=>a/scale),
   amplitude:Float64Array.from(amplitude,a=>a/scale)
 };
}

// Interpolate the dimensionless transport frequency, never the final μ.
// The derivative of Λ(b) w.r.t. ln(screen) is exactly -(b/(1+b))².
// Each entry contains both value and slope for cubic Hermite interpolation.
function makeLookup(c,bins){
 const {weight,amplitude,ratio}=c;
 const size=weight.length,step=bins?Math.LN10/bins:0;
 const columns=bins?10*bins+1:0;
 const rates=new Float64Array(columns*size),slopes=new Float64Array(columns*size);
 for(let j=0;j<columns;j++){
   const k=reference/screenFloor*Math.exp(-j*step);
   for(let i=0;i<size;i++){
     const x=ratio[i]*k,index=j*size+i;
     rates[index]=amplitude[i]*coulomb(x);
     slopes[index]=-step*amplitude[i]*(x/(1+x))**2;
   }
 }
 // Caller-owned scratch is private to the synchronous kernel.
 const buffer=new Float64Array(size);
 let previous=0;
 return function lookup(screen){
   if(screen===previous)return buffer;
   previous=screen;
   if(!bins||screen>1e22){
     const k=reference/screen;
     for(let i=0;i<size;i++)buffer[i]=amplitude[i]*coulomb(ratio[i]*k);
   }else{
     const u=Math.log(screen/screenFloor)/step;
     const j=Math.min(columns-2,Math.floor(u)),t=u-j,base=j*size;
     const y=t*t*(3-2*t),d=t*(1-t)*(1-t),f=-t*t*(1-t);
     for(let i=0;i<size;i++){
       const a=base+i,b=a+size;
       buffer[i]=(1-y)*rates[a]+y*rates[b]+d*slopes[a]+f*slopes[b];
     }
   }
   return buffer;
 };
}

function mobility(weight,rate,ions){
 const a=ions/reference;
 let sum=0;
 for(let i=0;i<weight.length;i++)sum+=weight[i]/(1+a*rate[i]);
 return sum;
}

// Evaluate Δ(1/μ) without loss of significance as added -> 0.
function inverse(weight,rate,background,added,extra=rate){
 if(!added)return 0;
 const a=background/reference,d=added/reference;
 let before=0,after=0,delta=0;
 for(let i=0;i<weight.length;i++){
   const base=1+a*rate[i],f=extra[i],w=weight[i]/base;
   const b=extra===rate?1+(a+d)*f:base+d*f;
   before+=w;after+=weight[i]/b;delta+=w*f/b;
 }
 return d*delta/(before*after);
}

// Short-range scattering in one elastic s channel:
// σ_tr = 4π/(k² + 1/a²). The unitary limit sends |a| to infinity.
// Erginsoy instead assumes a neutral hydrogen-like centre.
function neutralRates(n,p,options){
 if(!options||typeof options!=="object"||Array.isArray(options))
   throw TypeError("Select a neutral scattering model");
 const {model,length_nm,lengthN_nm,lengthP_nm}=options;
 const size=Object.keys(options).length;
 if(model==="erginsoy"&&size===1)return [n.erginsoy,p.erginsoy];
 if(model==="unitary"&&size===1)return [n,p].map(c=>c.contact.map((v,i)=>v/c.k2[i]));
 const length=a=>Number.isFinite(a)&&a>=1e-8&&a<=1e5;
 if(model!=="contact"||!(size===2&&length(length_nm)||
     size===3&&length(lengthN_nm)&&length(lengthP_nm)))
   throw RangeError("Contact scattering needs positive length_nm or lengthN_nm and lengthP_nm");
 function rate(c,a){
   const inverseSquare=1/(a*a);
   return c.contact.map((v,i)=>v/(c.k2[i]+inverseSquare));
 }
 return [rate(n,lengthN_nm??length_nm),rate(p,lengthP_nm??length_nm)];
}

// For comparison with defect-only calculations at cryogenic temperature.
// Remove phonons exactly from the integrand. No Arora extrapolation.
function neutralLimit(T,neutral,options){
 if(!(Number.isFinite(T)&&T>=50&&T<=500&&density(neutral)>0))
   throw RangeError("Neutral limit needs 50–500 K and a positive concentration");
 const nodes=gauss(20),n=carrier(T,false,nodes),p=carrier(T,true,nodes);
 const [rn,rp]=neutralRates(n,p,options);
 const mu=(c,rate)=>reference/neutral*c.weight.reduce((s,w,i)=>s+w/rate[i],0);
 return {muN:mu(n,rn),muP:mu(p,rp)};
}

// Momentum transfer between two shifted Maxwell gases. Only used for
// the independent bipolar diagnostic, not in the ion-only solver.
function dragKernel(T,nodes){
 const theta=kB*T/q;
 const mn=3/(1/V.bands[0].mx+2/V.bands[0].my);
 const [hh,lh]=V.bands.slice(6).map(b=>b.md);
 const mp=(hh**1.5+lh**1.5)/(Math.sqrt(hh)+Math.sqrt(lh));
 const band={md:mn*mp/(mn+mp),alpha:0};
 const mr=band.md*m0,terms=[];
 integrate(theta,[],nodes,(E,dE)=>{
   const w=2*dE*Math.sqrt(E/theta)/(Math.sqrt(Math.PI)*theta);
   const g2=2*E*q/mr,s=scattering(band,E,T);
   // ν_tr(ps^-1)/10^24 m^-3 -> g σ_tr in m³/s.
   const coefficient=mr*mr/(3*kB*T)*w*g2*s.amplitude*1e-12;
   terms.push({coefficient,ratio:s.ratio});
 });
 return screen=>{
   let force=0;
   for(const term of terms)force+=term.coefficient*coulomb(term.ratio*reference/screen);
   return force;
 };
}

function create(options={}){
 if(!options||typeof options!=="object"||Array.isArray(options)||
    Object.keys(options).some(k=>!["temperature_K","lattice","order","screenBins"].includes(k)))
   throw TypeError("Invalid Si transport options");
 const {temperature_K:T=300,lattice="arora",order=12,screenBins=24}=options;
 checkTemperature(T);
 if(!["arora","raw"].includes(lattice)||!Number.isInteger(order)||order<4||order>48||
    !Number.isInteger(screenBins)||(screenBins!==0&&(screenBins<8||screenBins>96)))
   throw RangeError("Invalid Si transport quadrature or lattice");
 const target=lattice==="arora"?arora(T,0):{};
 const nodes=gauss(order),n=carrier(T,false,nodes,target.muN),p=carrier(T,true,nodes,target.muP);
 const rateN=makeLookup(n,screenBins),rateP=makeLookup(p,screenBins);
 const drag=dragKernel(T,nodes);
 const Nc=n.effectiveDOS,Nv=p.effectiveDOS;
 function state(ne,nh,ions){
   const total=density(ne)+density(nh),screen=Math.max(screenFloor,total);
   density(ions);
   return {
     muN:mobility(n.weight,rateN(screen),ions),
     muP:mobility(p.weight,rateP(screen),ions),
     screen_cm3:screen,screenClamped:total<screenFloor,
     degenerate:ne>.1*Nc||nh>.1*Nv
   };
 }
 function ratios(ne,nh,before,after){
   const a=state(ne,nh,before),b=state(ne,nh,after);
   return {ratioN:b.muN/a.muN,ratioP:b.muP/a.muP};
 }
 function excessInverse(ne,nh,background,added){
   const screen=Math.max(screenFloor,density(ne)+density(nh));
   density(background);density(added);
   return {invN:inverse(n.weight,rateN(screen),background,added),
           invP:inverse(p.weight,rateP(screen),background,added)};
 }
 // Increment from neutral centres only. The ionic term is already
 // included in the denominator of both comparison states.
 function neutralInverse(ne,nh,ions,neutral,options){
   const screen=Math.max(screenFloor,density(ne)+density(nh));
   density(ions);density(neutral);
   const [rn,rp]=neutralRates(n,p,options);
   return {invN:inverse(n.weight,rateN(screen),ions,neutral,rn),
           invP:inverse(p.weight,rateP(screen),ions,neutral,rp)};
 }
 function dragSum(ne,nh,ions){
   const r=state(ne,nh,ions);
   const friction_kg_m3_s=drag(r.screen_cm3);
   // Relative drift / E. Both drag forces are equal and opposite.
   const factor=1/(1+friction_kg_m3_s*(nh*r.muN+ne*r.muP)*1e2/q);
   return {...r,friction_kg_m3_s,factor,withDragSum:(r.muN+r.muP)*factor};
 }
 function diagnostics(ne,nh){
   const screen=Math.max(screenFloor,density(ne)+density(nh));
   const debye_nm=1e9*Math.sqrt(eps*kB*T/(q*q*screen*1e6));
   return {debye_nm,screen_cm3:screen,screenClamped:ne+nh<screenFloor,
     debyePopulation:4*Math.PI/3*(ne+nh)*1e-21*debye_nm**3,
     bornN:2*debye_nm*V.bands[0].md/bohr_nm,
     bornHH:2*debye_nm*V.bands[6].md/bohr_nm,
     bornLH:2*debye_nm*V.bands[7].md/bohr_nm,
     nOverNc:ne/Nc,pOverNv:nh/Nv,degenerate:ne>.1*Nc||nh>.1*Nv};
 }
 return Object.freeze({temperature_K:T,lattice,order,screenBins,muRawN:n.raw,muRawP:p.raw,
   phononScaleN:n.scale,phononScaleP:p.scale,Nc_cm3:Nc,Nv_cm3:Nv,
   mobility:state,ratios,excessInverse,neutralInverse,dragSum,diagnostics});
}
module.exports={create,arora,neutralLimit};
