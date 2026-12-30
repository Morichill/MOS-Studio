/* Independent forward diagnostic for the Wang geometry. SI internally.
   In the frame tau=t-n*z/c the two identically focused, orthogonally
   polarised envelopes share a spatial propagator (no GVD, no beating).
   This is not a replacement for the time-of-flight scattering solver. */
"use strict";
const L=require("./physics.js"),C=globalThis.CausalPump,Front=globalThis.SiFront;
const {localize}=require("./localization.js");
const screening=require("./screening.js");
const bands=require("./bands.js");
const {vec,pi,q,c,e0}=L;
const defaults={end:380,outer:100,dr:.18,dz:.8,nt:24,tail:15000,
  A:140,B:400,delay:20,fs:200,ps:11,impact:0,vector:true,wide:true,mode:"surface",
  bidirectional:false,returnFs:16,selfConsistent:false};
function options(o={}){
 const x={...defaults,...o};
 for(const [key,value] of Object.entries(x)){
   if(key==="plasma"){x.plasma=screening.settings(value);continue}
   if(key==="bands"){x.bands=bands.settings(value);continue}
   // Optional density-decay control, in cm³/s. Keep historical runs on
   // the preset value so that their metadata remain reproducible.
   if(key==="gammaPair"&&Number.isFinite(value)&&value>=0&&value<=1e-5)continue;
   if(!Object.hasOwn(defaults,key)||typeof value!==typeof defaults[key]||
     (typeof value==="number"&&!Number.isFinite(value)))throw Error("Invalid option "+key);
 }
 if((x.bands&&x.impact)||x.end<310||x.end>550||x.dr<.09||x.dr>.4||x.outer<85||x.outer>160||
    x.dz<.1||x.dz>2||x.nt<6||x.nt>256||!Number.isInteger(x.nt)||x.tail<0||x.tail>50000||
    x.impact<0||x.impact>1||x.A<0||x.B<0||x.A+x.B>2000||!(x.A+x.B)||
    x.fs<150||x.fs>500||x.ps<1||x.ps>25||Math.abs(x.delay)>50||
    x.returnFs<5||x.returnFs>100||(x.selfConsistent&&!x.bidirectional)||
    !["surface","matched"].includes(x.mode))throw Error("Invalid Wang scan");
 return x;
}
function geometry(o,p){
 const edges=[0];
 // Identical axial nodes in the common region of all nested windows.
 for(const [stop,step] of [[220,4*o.dz],[260,2*o.dz],[o.end,o.dz]]){
   const start=edges.at(-1),n=Math.ceil((stop-start)/step-1e-10);
   for(let i=1;i<=n;i++)edges.push(Math.min(stop,start+step*i));
 }
 const nz=edges.length-1,nr=Math.ceil(o.outer/o.dr),k=nz*nr;
 if(k>1800000)throw Error("Mesh too large");
 const R=Float64Array.from({length:nr+1},(_,j)=>j*o.outer*1e-6/nr);
 const Z=Float64Array.from(edges,x=>x*1e-6);
 const area=vec(nr),radius=vec(nr),volume=vec(k),dz=vec(nz),z=vec(nz);
 for(let j=0;j<nr;j++){
   radius[j]=.5*(R[j+1]+R[j]);area[j]=2*pi*radius[j]*(R[j+1]-R[j]);
 }
 for(let i=0;i<nz;i++){
   dz[i]=Z[i+1]-Z[i];z[i]=.5*(Z[i]+Z[i+1]);
   for(let j=0;j<nr;j++)volume[i*nr+j]=area[j]*dz[i];
 }
 return {Z,R,z,dz,radius,nr,nz,area,volume,k,rmax:R[nr],K:vec(nz).fill(p.K),
   cv:vec(nz).fill(p.Cvol*1e6),diff:vec(nz).fill(p.D*1e-4),
   fullRadial:{innerRings:0,outerPitch_um:o.outer/nr}};
}
function clock(o){
 const width=o.fs*.001;
 const begin=Math.min(-2*width,o.delay-2*o.ps),end=Math.max(2*width,o.delay+2*o.ps);
 const ts=[begin];
 // Uniform within each segment, no short remainder steps at their joins.
 for(const [stop,tau] of [[-2*width,o.ps],[2*width,width],[end,o.ps]]){
   const left=ts.at(-1);
   if(stop<=left)continue;
   const n=Math.ceil((stop-left)*o.nt/tau-1e-10);
   for(let i=1;i<=n;i++)ts.push(left+(stop-left)*i/n);
 }
 const last=ts.length-1;
 let t=end;
 for(let h=.2*24/o.nt;t<end+o.tail;h*=1+2/o.nt){
   t=Math.min(t+h,end+o.tail);ts.push(t);
 }
 function pulse(center,fwhm,nJ){
   const power=vec(ts.length);
   let total=0;
   for(let i=1;i<=last;i++){
     const x=((ts[i]+ts[i-1])*.5-center)/fwhm;
     if(Math.abs(x)<2){
       power[i]=Math.exp(-4*Math.LN2*x*x);
       total+=power[i]*(ts[i]-ts[i-1])*1e-12;
     }
   }
   for(let i=1;i<=last;i++)power[i]*=nJ*1e-9/total;
   return power;
 }
 return {ts,last,A:pulse(0,width,o.A),B:pulse(o.delay,o.ps,o.B)};
}
function optical(o,p,b,g,probe,fluence,law=o.bands?bands.make(o.bands,p.gammaPair):null){
 const plasmaLaw=o.plasma?screening.make(o.plasma,p.lambda*1e-9):null;
 const k0=2*pi/(p.lambda*1e-9),k=k0*b.n,w=k0*c,collision=3e14;
 const de=q*q/(e0*.18*9.1093837e-31*(w*w+collision*collision));
 const n2=p.kerr*1e-4;
 const {nz,nr,area,dz,z,radius}=g,modes=o.vector?3:1;
 const cache=new Map();
 function link(h){
   const key=Math.round(h*1e14);
   if(!cache.has(key)){
     const steps=Math.max(1,Math.ceil(Math.abs(h)/2e-6-1e-10));
     const ops=Array.from({length:modes},(_,m)=>C.padeDiffraction(g,m,h/steps,k,true,o.wide));
     cache.set(key,(x,y,offset=0)=>{
       for(let s=0;s<steps;s++)for(let m=0;m<modes;m++)ops[m](x,y,offset+m*nr);
     });
   }
   return cache.get(key);
 }
 const lengths=Float64Array.from(z,(v,i)=>i?v-z[i-1]:v);
 const links=Array.from(lengths,link),focus=p.focus*1e-6;
 const matched=o.mode==="matched";
 const input=C.launch(p,b,g,focus,b.waist,o.vector,matched?focus:0,!o.wide);
 if(matched){
   let i=0;
   while(z[i+1]<focus)i++;
   link(z[i]-focus)(input.re,input.im);
   for(;i>=0;i--)link(-lengths[i])(input.re,input.im);
 }
 const x=vec(input.re.length),y=vec(x.length),beta=b.beta,Eg=b.m.gap*q;
 const damping=Array.from(lengths,h=>Float64Array.from(radius,r=>
   Math.exp(-1.5e5*h*Math.max(0,(r/g.rmax-.82)/.18)**3)));
 const ports={entered:0,out:0,absorbed:0,radial:0,tpa:0,induced:0,born:0,
   maxPhase:0,residual:0,maxAttenuation:0,maxIterations:0};
 function predict(power,dt,n,liquid,dN,dU,coefficients){
   const amplitude=Math.sqrt(power*b.eff),gamma=p.gammaPair*1e-6*dt;
   ports.entered+=dt*power*b.eff;
   for(let h=0;h<x.length;h++){x[h]=input.re[h]*amplitude;y[h]=input.im[h]*amplitude}
   for(let i=0;i<nz;i++){
     links[i](x,y);
     const d=dz[i],sponge=damping[i];
     for(let j=0;j<nr;j++){
       const a=i*nr+j;
       let before=0;
       for(let h=j;h<x.length;h+=nr)before+=x[h]*x[h]+y[h]*y[h];
       const factor=sponge[j],intensity=before*factor*factor/area[j];
       ports.radial+=before*(1-factor*factor)*dt;
       if(intensity===0&&!coefficients)continue;
       const nc=n[a],f=liquid[a],solid=1-f;
       let mid=nc/(1+.5*gamma*nc),mean=intensity,im=0,real=0,drude=0,two=0,
         loss=0,cost=0,born=0,impact=0,residual=0;
       // Fixed point for both intensity in the slab and mid-step density.
       // For constant permittivity the Beer mean is an integral, not I_in.
       let it=0;
       for(;it<12;it++){
         const chi=plasmaLaw?.lookup(mid);
         const plasma=(chi?chi[0]:de*mid)*solid;
         real=b.n*b.n-plasma+f*(7.1**2-7.2**2-b.n**2)+2*b.n*n2*mean;
         drude=chi?chi[1]*solid:plasma*collision/w;
         two=b.n*beta*solid*mean/k0*(law?law.beta(mid):1);
         im=drude+two+f*2*7.1*7.2;
         const mod=Math.sqrt(real*real+im*im);
         const ni=real>=0?im/Math.sqrt(2*(mod+real)):Math.sqrt((mod-real)/2);
         const opticalDepth=2*k0*d*ni;
         loss=-Math.expm1(-opticalDepth);
         cost=intensity*loss*dt/d;
         impact=im?cost*o.impact*(drude/im)*Math.max(0,1-mid/5e28)/(1.5*Eg):0;
         born=im?cost*(two/im)/(2*b.photon)+impact:0;
         const next=law?law.decay(nc,.5*born,.5*dt):globalThis.PulsePair.decay(nc,born*.5,dt*.5,p.gammaPair*1e-6);
         const avg=opticalDepth?intensity*(loss/opticalDepth):intensity;
         const updated=plasmaLaw?.lookup(next);
         const error=updated?Math.abs(updated[0]*solid-plasma)+Math.abs(updated[1]*solid-drude):de*Math.abs(next-mid);
         residual=k0*d*(error/(2*b.n)+
           (n2+beta/k0)*Math.abs(avg-mean))+(law?d*Math.abs(b.n*beta*solid*avg*law.beta(next)-k0*two):0);
         if(residual<1e-7)break;
         mid=next;mean=avg;
       }
       ports.maxIterations=Math.max(ports.maxIterations,it+1);
       if(coefficients)coefficients(a,real,im,two,drude,mid);
       if(probe)probe.fluence[a]+=mean*dt;
       ports.residual=Math.max(ports.residual,residual);
       const nrOpt=Math.sqrt((Math.sqrt(real*real+im*im)+real)*.5);
       const phase=k0*d*(nrOpt-b.n);
       if(intensity>1e10)ports.maxPhase=Math.max(ports.maxPhase,Math.abs(phase));
       ports.maxAttenuation=Math.max(ports.maxAttenuation,loss);
       const atten=factor*Math.sqrt(1-loss);
       const u=atten*Math.cos(phase),v=atten*Math.sin(phase);
       for(let h=j;h<x.length;h+=nr){
         const re=x[h],im0=y[h];
         x[h]=u*re-v*im0;y[h]=v*re+u*im0;
       }
       dN[a]=born;dU[a]=cost;
       const vol=g.volume[a];
       ports.absorbed+=cost*vol;ports.born+=born*vol;ports.induced+=impact*vol;
       if(im)ports.tpa+=cost*(two/im)*vol;
     }
   }
   for(let h=0;h<x.length;h++)ports.out+=(x[h]*x[h]+y[h]*y[h])*dt;
 }
 if(o.bidirectional){
   const coupled=require("./return-wave.js").make({o,p,b,g,input,modes,links,damping,predict,
     ports:{...ports},de,collisionRatio:collision/w,n2,fluence,plasmaLaw,law});
   if(o.selfConsistent)return coupled;
   const finish=coupled.finish;
   coupled.finish=()=>{
     finish();
     for(const key of ["maxPhase","maxAttenuation","residual"])coupled.ports[key]=ports[key];
   };
   return coupled;
 }
 return {pass:(power,dt,n,liquid,dN,dU)=>predict(power,dt,n,liquid,dN,dU),ports};
}
function solve(input,progress,probe){
 const o=options(input);
 const p={...L.preset("wangPupil"),energy:o.A,energyB:o.B,width:o.fs/1000,widthB:o.ps,
   delayB:o.delay,ionShare:o.impact,depth:1000};
 if(o.gammaPair!==undefined)p.gammaPair=o.gammaPair;
 const b=L.beam(p),g=geometry(o,p),{ts,A,B,last}=clock(o),{k,nr,nz,volume}=g;
 const observe=probe?.observe;
 const capture=observe?null:probe;
 if(capture){
   if(o.bidirectional)throw Error("Fluence capture requires a forward single pulse");
   if(o.A*o.B)throw Error("Use a single pulse for the overlap estimate");
   probe.fluence=vec(k);probe.g=g;
 }
 if(observe&&probe.trackFluence){
   if(!o.selfConsistent)throw Error("Mean intensity requires the coupled solver");
   probe.integrated=vec(k);
 }
 const law=o.bands?bands.make(o.bands,p.gammaPair):null;
 const reservoir=law?bands.reservoir(law,g):null;
 const wave=optical(o,p,b,g,capture,probe?.integrated,law),ports=wave.ports;
 const heat=vec(k),hot=vec(k),n=vec(k),tMax=vec(k),absorbed=vec(k);
 const carrier=L.operator(g,false,p),thermal=Front.thermal(p,g,L.operator(g,true,p));
 const bath=globalThis.Kinetics.bath(p,g,thermal),Eg=b.m.gap*q;
 const tmp=vec(k),dN=vec(k),dU=vec(k),tau=p.ep*1e-12;
 let loss=0,nMax=0,peak=0,at=0,tPeak=0;
 for(let s=1;s<ts.length;s++){
   if(progress&&s%24===0)progress(s,ts.length-1);
   const dt=(ts[s]-ts[s-1])*1e-12;
   dN.fill(0);dU.fill(0);
   if(s<=last&&(A[s]+B[s]>0||o.bidirectional))
     wave.pass(A[s]+B[s],dt,n,thermal.liquid,dN,dU,A[s],B[s],.5*(ts[s]+ts[s-1]));
   if(reservoir){
     reservoir.react(n,hot,thermal.H,bath.source,dN,dU,dt,tau);
     for(let a=0;a<k;a++)absorbed[a]+=dU[a];
   }else for(let a=0;a<k;a++){
     const next=globalThis.PulsePair.decay(n[a],dN[a],dt,p.gammaPair*1e-6);
     const recombined=n[a]+dN[a]-next;
     loss+=recombined*volume[a];
     bath.source[a]=dU[a]-Eg*dN[a];
     thermal.H[a]+=recombined*Eg;
     absorbed[a]+=dU[a];n[a]=next;
   }
   L.transport(n,g,carrier,dt,tmp);
   reservoir?.mix(n,thermal.H,carrier,dt,tmp);
   if(capture&&o.B===0&&Math.abs(ts[s]-2*p.width)<1e-10)capture.density=n.slice();
   bath.exchange(hot,n,dt,Math.exp(-dt/tau),-Math.expm1(-dt/tau)*tau/dt,tau);
   thermal.advance(dt,heat,ts[s]);
   bath.advance(dt,heat);
   if(observe)observe({g,p,b,s,dt,time:ts[s],last,light:s<=last,n,hot,H:thermal.H,
     dN,dU,absorbed,heat,volume,Eg,pairEnergy:reservoir?.pair,powerA:A[s],powerB:B[s]});
   for(let a=0;a<k;a++){
     nMax=Math.max(nMax,n[a]);
     if(heat[a]>tMax[a])tMax[a]=heat[a];
     if(heat[a]>peak){peak=heat[a];at=a;tPeak=ts[s]}
   }
 }
 const h=localize(g,tMax),fusion=thermal.finish(),motion=bath.finish();
 let stored=0,left=0;
 for(let a=0;a<k;a++){
   left+=n[a]*volume[a];
   stored+=(thermal.H[a]+hot[a]+(reservoir?reservoir.pair[a]:n[a]*Eg))*volume[a];
 }
 wave.finish?.();
 const ledger=reservoir?.totals();
 if(ledger){
   ports.induced=ledger.impactPairs;ports.born+=ports.induced;loss=ledger.lostPairs;
   Object.assign(ledger,{bornPairs:ports.born,remainingPairs:left});
 }
 const balance=Math.max(Math.abs(ports.entered-ports.radial-ports.out-ports.absorbed-
    (ports.stored??0)-(ports.reflected??0))/ports.entered,
    Math.abs(ports.absorbed-stored)/ports.absorbed,Math.abs(ports.born-left-loss)/ports.born,motion.phaseError);
 const profile=[],zT=g.z[Math.floor(at/nr)]*1e6;
 for(let i=0;i<nz;i++){
   let H=0,T=0,D=0;
   for(let j=0;j<nr;j++){
     const a=i*nr+j;
     H=Math.max(H,fusion.fields.enthalpy[a]);T=Math.max(T,tMax[a]);D=Math.max(D,absorbed[a]);
   }
   profile.push({z_um:g.z[i]*1e6,dz_um:g.dz[i]*1e6,T_K:T+p.T0,onAxis_K:tMax[i*nr]+p.T0,
     H_J_cm3:H,dose_J_cm3:D*1e-6,axisDose_J_cm3:absorbed[i*nr]*1e-6});
 }
 const common=profile.filter(v=>v.z_um>=270&&v.z_um<=330);
 const roi=common.reduce((a,b)=>a.T_K>b.T_K?a:b);
 const H=Math.max(...profile.map(r=>r.H_J_cm3));
 if(!(balance<1e-6&&H>0&&Number.isFinite(peak+H+ports.residual)))throw Error("Invalid march result "+balance);
 return {summary:{...o,...ledger,nz,nr,steps:ts.length-1,entered_nJ:ports.entered*1e9,absorbed_nJ:ports.absorbed*1e9,
   transmitted_nJ:ports.out*1e9,radial_nJ:ports.radial*1e9,TPA_nJ:ports.tpa*1e9,
   reflected_pJ:ports.reflected==null?null:ports.reflected*1e12,stored_pJ:ports.stored==null?null:ports.stored*1e12,
   iterations:ports.maxIter??null,defect:ports.maxDefect??null,
   impactShare:ports.induced/ports.born,nMax_cm3:nMax*1e-6,Tmax_K:p.T0+peak,zT_um:zT,
   rT_um:g.radius[at%nr]*1e6,tPeak_ps:tPeak,center_um:h.center_um,median_um:h.q50_um,
   roiT_K:roi.T_K,roiZ_um:roi.z_um,edgeRatio:(profile.at(-1).T_K-300)/peak,
   Hratio:H/fusion.onset,Vmax_um3:fusion.maxVolume,Va_um3:motion.formed-motion.annealed-motion.remelt,
   phase:ports.maxPhase,residual:ports.residual,maxLoss:ports.maxAttenuation,balance},profile};
}
module.exports={solve,geometry,clock,options,optical};
