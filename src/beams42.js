"use strict";
// Uniform incident fluence on bare Si, normal to the emitter. Energies MeV,
// depth in micrometres, concentrations cm^-3, deposited energy J/cm^3.
const star=require("../source/si-radiation.json");
const Z=14,A=28.0855,rho=2.33,atoms=rho*6.02214076e23/A,M=A*931.49410242;
const alpha=1/137.035999084,hc=197.3269804,me=.51099895,mp=938.27208816;
const J_MeV=1.602176634e-13,pair_eV=3.65,refSigma=.333;
const ranges=Object.freeze({electron:Object.freeze([.1,10]),proton:Object.freeze([.1,15])});
function check(c){
 const {kind,energy_MeV:E,fluence_cm2:F}=c;
 if(!Object.hasOwn(ranges,kind)||typeof kind!=="string")throw RangeError("Ожидается electron или proton");
 const [lo,hi]=ranges[kind];
 if(!Number.isFinite(E)||E<lo||E>hi)throw RangeError("Энергия вне диапазона "+kind+" ["+lo+" … "+hi+"] МэВ");
 if(!Number.isFinite(F)||F<0||F>1e16)throw RangeError("Флюенс вне диапазона [0 … 10¹⁶] см⁻²");
}
function table(kind,E,column){
 const a=star[kind];
 if(E<a[0][0])return a[0][column]*(column>=4?E/a[0][0]:1);
 let l=0,h=a.length-1;
 while(l+1<h){const m=(l+h)>>1;if(a[m][0]<=E)l=m;else h=m;}
 const u=a[l],v=a[h],w=Math.log(E/u[0])/Math.log(v[0]/u[0]);
 return u[column]*(v[column]/u[column])**w;
}
function pathLength(kind,E){
 // Projected range for H+, CSDA along the track for electrons.
 return table(kind,E,kind==="proton"?5:4)*1e4/rho;
}
const eps0=86.931*Z**(7/3),k=.1337*Z**(2/3)/Math.sqrt(A);
function damage(T){
 const x=T/eps0;
 return T/(1+k*(3.4008*x**(1/6)+.40244*x**.75+x));
}
function recoilThreshold(energy){
 let lo=energy,hi=4*energy;
 for(let i=0;i<48;i++){
   const t=(lo+hi)/2;
   if(damage(t)<energy)lo=t;else hi=t;
 }
 return hi;
}
// Integrate displacement multiplicity over recoil energies. For protons use
// the screened shape only, normalized to the tabulated PSTAR nuclear loss.
// Electron column 2 is radiative stopping, never a silicon recoil spectrum.
function recoil(kind,E,Ed,t0,t1,steps){
 const proton=kind==="proton",m=proton?mp:me;
 const p=Math.sqrt(E*(E+2*m)),beta=p/(E+m);
 const s=(m+M)**2+2*M*E,tmax=2e6*M*p*p/s;
 if(tmax<=t0)return {yield_eV:0,per_cm:0,recoil_MeV_cm:0};
 const pcm=p*M/Math.sqrt(s);
 const aTF=.88534*52917.72109/Z**(1/3);
 const screen=(hc/(2*aTF*pcm))**2*(1.13+3.76*(alpha*Z/beta)**2);
 const ts=screen*tmax;
 // Two smooth recoil intervals, with the NRT plateau separated explicitly.
 let count=0,energy=0;
 function add(lo,hi,plateau){
   if(!(hi>lo))return;
   const d=Math.log(hi/lo)/steps;
   for(let j=0;j<steps;j++){
     const t=lo*Math.exp((j+.5)*d),y=Math.sqrt(t/tmax);
     const correction=proton?1:1-(beta*y)**2+Math.PI*alpha*Z*beta*y*(1-y);
     const w=correction*t*d/(ts+t)**2;
     count+=w*(plateau?1:.4*damage(t)/Ed);
     energy+=w*t;
   }
 }
 add(t0,Math.min(t1,tmax),true);
 add(t1,tmax,false);
 if(proton){
   const norm=Math.log1p(1/screen)-1/(1+screen);
   return {yield_eV:count/norm,per_cm:0,recoil_MeV_cm:0};
 }
 // hbar c in MeV fm. 1 fm² = 1e-26 cm².
 const factor=atoms*Math.PI*(Z*alpha*hc/(pcm*beta))**2*1e-26*tmax;
 return {yield_eV:0,per_cm:count*factor,recoil_MeV_cm:energy*factor*1e-6};
}
// Variance proxy for constant energy straggling per unit path. Only its
// ratio to the 600 keV value is used, not an absolute Bohr straggling law.
function straggleIntegral(E){
 let sum=0,last=0;
 for(const row of star.proton){
   const end=Math.min(E,row[0]),dr=pathLength("proton",end)-pathLength("proton",last);
   sum+=dr**3/(end-last)**2;
   if(end===E)break;
   last=end;
 }
 return sum;
}
const scale600=straggleIntegral(.6);
function straggle(E){
 return refSigma*Math.sqrt(straggleIntegral(E)/scale600);
}
function cdf(x){
 const y=Math.abs(x);
 if(y>9)return x<0?0:1;
 const phi=Math.exp(-.5*y*y)/Math.sqrt(2*Math.PI);
 let q;
 if(y<3.5){
   let term=y,sum=y;
   for(let n=3;n<141;n+=2){
     term*=y*y/n;sum+=term;
     if(term<1e-16)break;
   }
   q=.5-phi*sum;
 }else{
   let f=0;
   for(let n=26;n>0;n--)f=n/(y+f);
   q=phi/(y+f);
 }
 return x<0?q:1-q;
}
// Mean fraction of a linear cumulative deposition segment at depth z,
// when every depth is multiplied by one positive lognormal range factor.
// The mean factor is one. The range and stopping integrals share this law.
function fraction(z,a,b,s){
 if(z<=0)return 0;
 if(s===0)return Math.max(0,Math.min(1,(z-a)/(b-a)));
 const h=.5*s*s,u=(Math.log(b/z)-h)/s;
 if(u< -9)return 1;
 const l=a===0?-Infinity:(Math.log(a/z)-h)/s;
 if(l>9+s)return 0;
 const mass=cdf(u)-cdf(l),moment=Math.exp(s*s)*(cdf(u-s)-cdf(l-s));
 return Math.max(0,Math.min(1,cdf(-u)+(z*moment-a*mass)/(b-a)));
}
function track(kind,E,Ed,n,steps){
 const proton=kind==="proton",range=pathLength(kind,E);
 const t0=recoilThreshold(Ed),t1=recoilThreshold(2.5*Ed);
 const segments=[];
 let top=E,left=0;
 // Resolve both shallow entrance and low residual energies. In an electron
 // step the traversed path must be the same CSDA difference used for z.
 for(let j=0;j<n;j++){
   const bot=j===n-1?0:E*Math.exp(-Math.log(E/.00001)*((j+1)/n)**2);
   const mid=.5*(top+bot),loss=top-bot,right=range-pathLength(kind,bot);
   const a=table(kind,mid,1),b=table(kind,mid,2);
   const r=recoil(kind,mid,Ed,t0,t1,steps),path=(right-left)*1e-4;
   const nuclear=proton?loss*b/(a+b):path*r.recoil_MeV_cm;
   const rad=proton?0:loss*b/(a+b),ion=loss-rad-nuclear;
   const vacancies=proton?1e6*nuclear*r.yield_eV:path*r.per_cm;
   if(!(right>left&&ion>=0&&vacancies>=0))throw Error("Invalid stopping integral");
   segments.push({left,right,ion,nuclear,rad,vacancies});
   left=right;top=bot;
 }
 return segments;
}
function profile(c,g,options={}){
 check(c);
 const {kind,energy_MeV:E,fluence_cm2:F}=c,proton=kind==="proton";
 const {Ed_eV:Ed=15,segments:n=512,recoilSteps:steps=48,widthFactor=1}=options;
 if(!Number.isFinite(Ed)||Ed<10||Ed>50||!Number.isInteger(n)||n<64||n>8192||
    !Number.isInteger(steps)||steps<8||steps>512||!Number.isFinite(widthFactor)||widthFactor<0||widthFactor>4)
   throw RangeError("Invalid displacement or resolution option");
 const {x,dx}=g,size=x.length;
 if(!size||dx.length!==size)throw Error("Invalid beam grid size");
 const faces=new Float64Array(size+1);
 for(let i=0;i<size;i++){
   if(!Number.isFinite(x[i])||!(dx[i]>0)||!Number.isFinite(dx[i])||
      Math.abs(faces[i]+dx[i]/2-x[i])>1e-7)throw Error("Beam grid must be contiguous from z=0");
   faces[i+1]=faces[i]+dx[i];
 }
 const range=pathLength(kind,E),sig=proton?straggle(E)*widthFactor:0;
 const s=Math.sqrt(Math.log1p((sig/range)**2));
 const pairs=new Float64Array(size),vacancies=new Float64Array(size);
 const implanted=new Float64Array(size),dose=new Float64Array(size);
 let ion=0,nuclear=0,rad=0,displaced=0;
 // Distribute nonnegative increments to finite volumes, never sample the
 // singular end of a deterministic trajectory at a cell centre.
 for(const seg of track(kind,E,Ed,n,steps)){
   const a=seg.left*Math.exp(-9*s-.5*s*s),b=seg.right*Math.exp(9*s-.5*s*s);
   let last=0;
   for(let i=0;i<size;i++){
     if(faces[i+1]<=a)continue;
     const f=faces[i+1]>=b?1:Math.max(last,fraction(faces[i+1],seg.left,seg.right,s));
     const w=f-last;
     if(w>0){
       pairs[i]+=w*seg.ion;
       dose[i]+=w*(seg.ion+seg.nuclear);
       vacancies[i]+=w*seg.vacancies;
     }
     last=f;
     if(last===1)break;
   }
   ion+=last*seg.ion;nuclear+=last*seg.nuclear;rad+=last*seg.rad;displaced+=last*seg.vacancies;
 }
 let stopped=0,peak=0,integral=0;
 for(let i=0;i<size;i++){
   const factor=F*1e4/dx[i];
   if(proton){
     const u=s?cdf((Math.log(faces[i+1]/range)+.5*s*s)/s):+(faces[i+1]>=range);
     implanted[i]=factor*(u-stopped);stopped=u;
   }
   pairs[i]*=factor*1e6/pair_eV;
   dose[i]*=factor*J_MeV;
   vacancies[i]*=factor;
   integral+=dose[i]*dx[i]*1e-4;
   if(vacancies[i]>vacancies[peak])peak=i;
 }
 const flags=["BARE_SI","UNIFORM_FLUENCE","PRIMARY_DISPLACEMENTS","NO_DYNAMIC_ANNEAL"];
 if(proton)flags.push("PSTAR_PROJECTED","MODEL_STRAGGLING","HYDROGEN_UPPER_BOUND");
 else flags.push("ESTAR_STRAIGHT_TRACK","BREMS_ESCAPE","NO_ELECTRON_SCATTERING_PATH");
 if(displaced===0)flags.push("BELOW_DISPLACEMENT_THRESHOLD");
 if(!F)flags.push("ZERO_FLUENCE");
 const out=Math.max(0,E-ion-nuclear-rad),incident=F*E*J_MeV,escaped=F*(out+rad)*J_MeV;
 const summary={range_um:range,straggle_um:sig,peak_um:vacancies[peak]?x[peak]:0,
   peakVacancies_cm3:vacancies[peak],stoppedFraction:stopped,vacanciesPerParticle:displaced,
   pairsPerParticle:ion*1e6/pair_eV,Ed_eV:Ed,ion_MeV:ion,recoil_MeV:nuclear,
   radiation_MeV:rad,exit_MeV:out,incident_Jcm2:incident,deposited_Jcm2:integral,
   escaped_Jcm2:escaped,balance:incident?Math.abs(integral+escaped-incident)/incident:0};
 return {pairs,vacancies,implanted,dose,flags,summary};
}
module.exports={profile,ranges,check,damage,pathLength,straggle};
