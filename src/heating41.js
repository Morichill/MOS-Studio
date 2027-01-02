"use strict";
// Nonlinear crystalline-Si calorimetry for the optical solver in physics.js.
// Temperature in K, stored enthalpy in J/m³. Mobile pairs retain their gap
// energy until recombination; the hot subsystem releases excess energy to H.
const L=require("./physics.js"),K=require("./anneal41.js");
const molar=2329/.0280855;
// Green, Sol. Energy Mater. Sol. Cells 92 (2008), Table 1, eqs. (9–10).
// Normalized temperature derivatives at 300 K in 1e-4/K; 460:10:1070 nm.
const cn=[1.6,1.5,1.4,1.4,1.3,1.3,1.2,1.2,1.2,1.1,1.1,1.1,1.1,1,1,1,1,1,1,0.9,0.9,0.9,0.9,0.9,0.9,0.9,0.9,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.7,0.6,0.6,0.6,0.6];
const ca=[29,29,30,30,31,31,32,33,33,33,34,34,34,34,34,35,35,35,35,35,35,36,36,36,37,37,37,37,37,37,37,37,37,38,40,41,42,44,45,46,47,49,51,52,54,56,57,59,62,65,69,73,78,83,90,97,105,112,120,135,145,155];
function opticalLaw(nm,b,mode){
 if(nm<460||nm>1064)throw Error("Температурная оптика доступна при λ от 460 до 1064 нм.");
 const x=(nm-460)/10,i=Math.floor(x),w=x-i;
 const exponent=v=>.03*(v[i]+w*(v[i+1]-v[i]));
 const bn=exponent(cn),ba=exponent(ca);
 // Alternate correlation for a sensitivity experiment, not a fit to T_m.
 const ratio=mode==="exponential"?T=>Math.exp((T-300)/430):T=>(T/300)**ba;
 function reflect(T,a=ratio(T)){
   const n=b.n*(T/300)**bn,k=b.k*a;
   return ((n-1)**2+k*k)/((n+1)**2+k*k);
 }
 return {bn,ba,ratio,reflect};
}
const temperatures=[300,350,400,500,600,800,1000,1200,1400];
const values=[148,119,98.9,76.2,61.9,42.2,31.2,25.7,23.5];
function conductivity(T){
 let i=1;
 while(i<temperatures.length&&T>temperatures[i])i++;
 if(i===temperatures.length)return values.at(-1);
 return values[i-1]+(values[i]-values[i-1])*(T-temperatures[i-1])/(temperatures[i]-temperatures[i-1]);
}
// NIST WebBook Si(s) Shomate 298–1685 K, enthalpy measured relative to 300 K.
function heatCapacity(T){
 const t=T/1000;
 return molar*(22.81719+3.899510*t-.082885*t*t+.042111*t**3-.354063/(t*t));
}
function enthalpy(T){
 const x=T/1000,a=.3;
 return molar*1000*(22.81719*(x-a)+3.899510*(x*x-a*a)/2-.082885*(x**3-a**3)/3+
   .042111*(x**4-a**4)/4+.354063*(1/x-1/a));
}
const melt=enthalpy(1685);
function rejectHot(){
 throw Object.assign(Error("Достигнута граница твёрдофазной модели Si (1685 К). Расчёт остаточной подвижности остановлен. Уменьшите энергию или увеличьте радиус."),{code:"MELT_LIMIT"});
}
// Invert the monotone H(T) once; interpolation is needed several million times.
function table(species,constant,T0=300){
 const limit=melt-enthalpy(T0);
 const bins=32768,step=limit/bins,t=L.vec(bins+2),k=L.vec(bins+2),rate=L.vec(bins+2);
 const base=K.rates(T0,species).k2;
 let u=T0;
 for(let j=0;j<t.length;j++){
   if(constant)u=T0+j*step/heatCapacity(T0);
   else for(let i=0;i<3;i++)u+=(j*step+enthalpy(T0)-enthalpy(u))/heatCapacity(u);
   t[j]=u-T0;k[j]=constant?148:conductivity(u);
   rate[j]=K.rates(u,species).k2-base;
 }
 return {step,t,k,rate,limit};
}
function factory(c,out,settings){
 const T0=settings.initial_K??300,lut=table(c.species,settings.constant,T0),melt=lut.limit;
 return (p,b,g,time,op)=>{
   const {nr,nz,k,dz}=g,H=L.vec(k),C=L.vec(k),lambda=L.vec(k),tmp=L.vec(k);
   const coefficients={left:L.vec(k),right:L.vec(k),low:L.vec(k),high:L.vec(k),sink:L.vec(nz)};
   const dose=out.dose=L.vec(k),previous=L.vec(k),maxima=out.maxima=L.vec(nz);
   const origin=time.ts[0],target=g.swap(c.center_um*1e-6);
   const [lo,hi,w]=bracket(g.z,target);
   const optics=settings.alphaLaw==="A2"?{ratio:T=>Math.exp((T-300)/430),reflect:()=>.374}
     :c.alphaMode==="thermal"?opticalLaw(c.wavelength_nm,b,settings.alphaLaw):null;
   const surface=0; // propagation coordinate z=0 on the illuminated face
   const observe=settings.observer?.(g,lut,out,T0);
   out.thermal=[{time_ns:0,axis_K:T0,surface_K:T0,mean_K:T0}];
   out.peak=T0;out.axisPeak=T0;
   function advance(v,dt,ps,carriers,pairs){
     // Lag the positive secant heat capacities. Both cells use the same face
     // conductivity. Each split direction conserves the sum of H times volume.
     for(let i=0;i<k;i++){
       // The source is applied before the implicit diffusion solve. A hot
       // intermediate iterate is not a physical threshold crossing. Extend
       // the secant storage coefficient at the endpoint for this solve only.
       const z=Math.min(H[i],melt)/lut.step,j=z|0,f=z-j;
       if(H[i]<0||!Number.isFinite(H[i]))throw Error("Некорректная энтальпия до теплопереноса.");
       const d=lut.t[j]+f*(lut.t[j+1]-lut.t[j]);
       lambda[i]=lut.k[j]+f*(lut.k[j+1]-lut.k[j]);
       C[i]=d>0?Math.min(melt,H[i])/d:heatCapacity(T0);v[i]=H[i]>melt?H[i]/C[i]:d;
     }
     const scale=p.Cvol*1e6/p.K;
     for(let i=0;i<k;i++){
       if(i%nr){
         const q=scale*2*lambda[i]*lambda[i-1]/(lambda[i]+lambda[i-1]);
         coefficients.left[i]=op.left[i]*q/C[i];
         coefficients.right[i-1]=op.right[i-1]*q/C[i-1];
       }
       if(i>=nr){
         const z=(i/nr)|0;
         const q=scale*(dz[z]+dz[z-1])/(dz[z]/lambda[i]+dz[z-1]/lambda[i-nr]);
         coefficients.low[i]=op.low[i]*q/C[i];
         coefficients.high[i-nr]=op.high[i-nr]*q/C[i-nr];
       }
     }
     L.transport(v,g,coefficients,dt,tmp);
     for(let i=0;i<k;i++){
       H[i]=C[i]*v[i];
       if(H[i]<0||!Number.isFinite(H[i]))throw Error("Некорректная энтальпия после теплопереноса.");
       if(H[i]>=melt)rejectHot();
       const z=H[i]/lut.step,j=z|0,f=z-j;
       v[i]=lut.t[j]+f*(lut.t[j+1]-lut.t[j]);
       if(T0+v[i]>=1685)rejectHot();
       const a=lut.rate[j]+f*(lut.rate[j+1]-lut.rate[j]);
       dose[i]+=.5*(previous[i]+a)*dt;
       previous[i]=a;
       if(T0+v[i]>out.peak){out.peak=T0+v[i];out.peakZ=(i/nr)|0;out.peakR=i%nr}
     }
     observe?.(H,dt,carriers,pairs);
     for(let i=0;i<nz;i++)maxima[i]=Math.max(maxima[i],T0+v[i*nr]);
     let mean=0;
     for(let j=0;j<nr;j++)mean+=(v[lo*nr+j]*(1-w)+v[hi*nr+j]*w)*g.fraction[j];
     const axis_K=T0+v[lo*nr]*(1-w)+v[hi*nr]*w;
     if(settings.sampleCarriers){
       const excess=(carriers[lo*nr]*(1-w)+carriers[hi*nr]*w)*1e-6;
       settings.sampleCarriers((ps-origin)*.001,dt,axis_K,excess);
     }
     out.axisPeak=Math.max(out.axisPeak,axis_K);
     let front=v[surface*nr];
     if(settings.wave)for(let j=1;j<nr;j++)front=Math.max(front,v[surface*nr+j]);
     out.thermal.push({time_ns:(ps-origin)*.001,axis_K,mean_K:T0+mean,surface_K:T0+front});
   }
   return {H,advance,optics};
 };
}
function bracket(x,v){
 let i=0;
 if(v<=x[0])return [0,0,0];
 while(i+1<x.length&&x[i+1]<v)i++;
 if(i===x.length-1)return [i,i,0];
 return [i,i+1,(v-x[i])/(x[i+1]-x[i])];
}
function pulse(c,settings={}){
 if(settings.wave)require("./wave.js");
 const p={...L.preset("power"),lambda:c.wavelength_nm,width:c.width_ps,energy:c.energy_nJ,waist:c.waist_um,
   source:c.side,activeR:c.radius_um,focus:c.side==="front"?c.focus_um:351-c.focus_um,
   probeZ:c.side==="front"?c.center_um:351-c.center_um,quality:c.quality,tau:c.tau_ns,
   K:148,Cvol:heatCapacity(300)*1e-6,damage:"off",tail:settings.tail_ps??2e7,
   T0:settings.initial_K??300,propagation:settings.wave?"wave":"rays",
   trans:1,fca:settings.fca_cm2??c.fca_cm2??0,alpha:settings.alpha_cm??-1,
   beta:settings.beta_cmGW??c.beta_cmGW??-1};
 if(settings.alphaLaw==="A2"){
   if(c.wavelength_nm!==532)throw Error("Коэффициенты A2 заданы для 532 нм.");
   p.reflect=.374;p.alpha=5020*Math.exp(300/430);
 }
 const m=c.quality*(settings.axial??1),cuts=[];
 for(let j=0;j<=32*m;j++){
   const x=40*(j/(32*m))**1.4;
   cuts.push(c.side==="front"?x:351-x);
 }
 for(let j=-15*m;j<=15*m;j++){
   const x=c.focus_um+j*c.waist_um/(5*m);
   if(x>0&&x<351)cuts.push(x);
 }
 const out={};
 const marks={annealCuts:cuts,annealRadial:settings.radial??1,annealTime:settings.temporal??1,annealPlane:settings.plane===true};
 if(settings.solidMesh)marks.solidMesh=settings.solidMesh;
 const r=L.simulate(p,marks,null,factory(c,out,settings));
 const end=out.thermal.at(-1);
 out.check={...r.check,absorbed_nJ:r.absorbed*1e9,transmitted_nJ:r.transmitted*1e9,
   one_nJ:r.one*1e9,two_nJ:r.two*1e9,fca_nJ:r.passive*1e9,peakPairs_cm3:r.peaks.nMax.peak,
   maxGenerated_cm3:r.peaks.pairs.peak,kerr_rad:r.phase.kerr,drude_rad:r.phase.drude,
   residualTemperature_K:r.signal.at(-1).Tmax-p.T0,finalTarget_K:end.axis_K,
   ...(settings.wave?r.phase.wave:{}),
   steps:r.signal.length-1,nz:r.g.nz,nr:r.g.nr};
 return {...out,g:r.g,pairs:r.field.pairs,absorbed:r.field.absorbed};
}
// Each shot is followed by cooling to 300 K. Only excess thermal reaction
// above the ambient rate is accumulated. No arbitrary exposure is assigned
// to the unreported interval between shots.
function local(A,O,z,added,count){
 if(added===0||count===0){
   const b=K.reacted(A,O,z*count);
   return [A-b,b];
 }
 let converted=0;
 // Symmetric formation around each thermal interval. For long trains use
 // at most 512 groups. The group-count sensitivity is checked separately.
 const groups=Math.min(512,count);
 for(let j=0;j<groups;j++){
   const n=Math.floor((j+1)*count/groups)-Math.floor(j*count/groups);
   const a=A+.5*n*added,b=K.reacted(a,O,z*n);
   A=a-b+.5*n*added;O-=b;converted+=b;
 }
 return [A,converted];
}
function apply(c,g,heat){
 const h=heat.g,s=K.inventory(c,g),Tmax=L.vec(g.x.length),kinetics=[];
 const at=Array.from(g.x,x=>bracket(h.z,h.swap(x*1e-6)));
 let maxDose=0;
 const weights=h.fraction.reduce((a,b)=>a+b,0);
 if(Math.abs(weights-1)>1e-6)throw Error("Радиус контроля не помещается в оптическое окно.");
 function update(i,count){
   const [l,r,f]=at[i],left=l*h.nr,right=r*h.nr,A=g.initial[i];
   Tmax[i]=heat.maxima[l]*(1-f)+heat.maxima[r]*f;
   let product=0,created=0;
   for(let j=0;j<h.nr;j++){
     const w=h.fraction[j];if(w<=0)continue;
     const dose=heat.dose[left+j]*(1-f)+heat.dose[right+j]*f;
     const add=c.yieldPair*(heat.pairs[left+j]*(1-f)+heat.pairs[right+j]*f);
     maxDose=Math.max(maxDose,dose);
     const [,converted]=local(A,c.oxygen_cm3,dose,add,count);
     product+=w*converted;created+=w*add*count;
   }
   s.created[i]=created/weights;
   s.product[i]=Math.min(A+s.created[i],c.oxygen_cm3,product/weights);
   s.oxygen[i]=c.oxygen_cm3-s.product[i];s.parent[i]=A+s.created[i]-s.product[i];
 }
 const counts=new Set([0,c.pulses]);
 for(let i=1;i<=80;i++)counts.add(Math.round(i*c.pulses/80));
 for(const n of [...counts].sort((a,b)=>a-b)){
   update(g.index,n);
   kinetics.push(K.sample(c,g,s,0,n));
 }
 for(let i=0;i<g.x.length;i++)update(i,c.pulses);
 if(Math.max(...s.created)>1e16)throw Error("Создано более 10¹⁶ см⁻³ центров. Уменьшите выход центров на пару или число импульсов.");
 return {s,kinetics,Tmax,thermal:heat.thermal,peak:heat.peak,axisPeak:heat.axisPeak,
   check:{...heat.check,...K.budget(c,g,s),maxDose_cm3:maxDose,
   migration_um:1e4*Math.sqrt(2*maxDose*c.pulses/K.cap)}};
}
module.exports={pulse,apply,conductivity,enthalpy,heatCapacity,table,bracket,local,opticalLaw};
