/* Silicon nMOS, SI inside the Poisson solve. x is normal to the gate.
   The channel coordinate below is the electron quasi-Fermi potential v.
   Inputs with a surface density in cm^-2 or volume density in cm^-3 are converted once. */
(function(root){
"use strict";
const {q,kB,e0,vec,clip,pi}=root.Laser||require("./physics.js");
const eps=11.7*e0,soft=x=>Math.max(0,x)+Math.log1p(Math.exp(-Math.abs(x)));
const logistic=x=>1/(1+Math.exp(-x));
const enabled=p=>p.type==="mos"&&p.mosModel==="poisson";
// Exact integral of a circle clipped by a rectangle, the beam offset is along L.
function rectWeights(p,g){
 const l=p.L*1e-6,w=p.W*1e-6,d=p.offset*1e-6;
 function disk(r){
   if(r<=0)return 0;
   const h=Math.min(r,w/2),edge=Math.sqrt(Math.max(0,r*r-h*h));
   const arc=x=>.5*(x*Math.sqrt(Math.max(0,r*r-x*x))+r*r*Math.asin(clip(x/r,-1,1)));
   const int=x=>{const a=Math.min(Math.abs(x),r);
     return Math.sign(x)*2*(a<=edge?h*a:edge*h+arc(a)-arc(edge))};
   return clip(int(d+l/2)-int(d-l/2),0,l*w);
 }
 return Float64Array.from(g.radius,(_,j)=>clip((disk(g.R[j+1])-disk(g.R[j]))/(w*l),0,1));
}
function collectionWeights(p,g){
 const a=rectWeights(p,g),w=vec(g.k),d=p.photoDepth*1e-6;
 for(let i=0;i<g.nz;i++){
   if(g.x[i]>=g.back)continue; // No collection across the buried oxide.
   const h=g.dz[i],depth=Math.max(g.x[i]-.5*h,0);
   const prob=p.collection*Math.exp(-depth/d)*(-Math.expm1(-h/d))*d/h;
   for(let j=0;j<g.nr;j++)w[i*g.nr+j]=prob*clip(a[j]*p.L*p.W*1e-12/g.area[j],0,1);
 }
 return w;
}
// Restricted, one-way coupling. The optical populations remain those of the
// unconnected sample. This collection branch has its own exact particle budget.
function kinetics(p,signal){
 let fast=0,holes=0,feed=0,out=0,dead=0,bodyOut=0;
 const inv=1/p.collectionTime+1/(p.tau*1e3),floating=p.bodyMode==="floating"&&p.stack==="soi";
 const step=(N,n,z)=>N*Math.exp(-z)+n*(-Math.expm1(-z))/z;
 for(let i=0;i<signal.length;i++){
   const a=signal[i],n=a.injected;
   if(i){
     const dt=a.t-signal[i-1].t,next=step(fast,n,dt*inv);
     const gone=Math.max(0,fast+n-next);
     out+=gone/(inv*p.collectionTime);dead+=gone/(inv*p.tau*1e3);fast=next;feed+=n;
     if(floating){
       const remain=step(holes,n,dt/p.bodyTime);
       bodyOut+=holes+n-remain;holes=remain;
     }
   }
   a.fastPairs=fast;a.bodyHoles=holes;a.feedPairs=feed;
   a.fastFlux_mA=q*1e15*fast/p.collectionTime;
   a.bodyFlux_mA=q*1e15*holes/p.bodyTime;
   a.collectedPairs=out;a.recombinedPairs=dead;a.releasedHoles=bodyOut;
 }
 return {feed,out,dead,fast,holes,bodyOut,err:Math.max(Math.abs(feed-fast-out-dead),floating?Math.abs(feed-holes-bodyOut):0)/Math.max(feed,1)};
}
function opticalCurrent(p,state,vg,vd){
 const factor=-Math.expm1(-vd/p.collectionBias);
 const gate=logistic((vg-state.Vt)/(.08+2*kB*state.T/q));
 return {primary:factor*(state.fastFlux||0),bipolar:factor*(state.bodyFlux||0)*p.bodyGain*gate};
}
// Half-control volumes at both Si interfaces; no fictitious potential pinning at the BOX.
function make(p,g,profile,after,base){
 const soi=p.stack==="soi",d=g.back,ut=kB*p.T0/q,na=p.NA*1e6;
 const n=[42,78,132][p.quality-1],m=n-1;
 const x=vec(n),dx=vec(n),a=vec(n),b=vec(n),nt=vec(n);
 const oxide=p.qox+(after?p.deltaOx*(1-p.oxidePos):0);
 const dit=(p.dit0+(after?p.deltaDit:0))*1e4;
 const vfb=p.work+p.vtTrim-q*oxide*1e4/base.C;
 const cBack=soi?3.9*e0/(p.box*1e-9):0;
 const ni=base.ni*1e6,p0=.5*na+Math.hypot(.5*na,ni),n0=ni*ni/p0;
 const phi=ut*Math.log(p0/ni);
 const eg=1.17-4.73e-4*p.T0*p.T0/(p.T0+636);
 for(let i=0;i<n;i++){
   const t=i/m;
   x[i]=soi?d*.5*(1-Math.cos(pi*t)):1e-9*Math.expm1(Math.log1p(d/1e-9)*t);
 }
 // Walk optical cells in increasing gate depth. Locate the overlapping
 // interval once, then retain the original accumulation order for back entry.
 const reversed=g.x[0]>g.x[g.nz-1];
 const cellAt=j=>reversed?g.nz-1-j:j;
 let first=0;
 for(let i=0;i<n;i++){
   const left=i?(x[i-1]+x[i])/2:0,right=i<m?(x[i]+x[i+1])/2:d;
   dx[i]=right-left;
   a[i]=i?eps/(x[i]-x[i-1]):0;b[i]=i<m?eps/(x[i+1]-x[i]):0;
   if(!after)continue;
   while(first<g.nz&&g.x[cellAt(first)]+g.dz[cellAt(first)]*.5<=left)first++;
   let end=first;
   while(end<g.nz&&g.x[cellAt(end)]-g.dz[cellAt(end)]*.5<right)end++;
   const start=reversed?g.nz-end:first,stop=reversed?g.nz-first:end;
   for(let k=start;k<stop;k++){
     const l=g.x[k]-g.dz[k]*.5,r=g.x[k]+g.dz[k]*.5;
     nt[i]+=profile[k]*Math.max(0,Math.min(right,r)-Math.max(left,l))/dx[i];
   }
 }
 const chargeSheet=nt.reduce((s,v,i)=>s+v*dx[i]*100,0);
 const u=vec(n),e=vec(n),h=vec(n),delta=vec(n),sup=vec(n),cache=new Map();
 let worst=0,iterations=0,peakN=0;
 function solve(vg,v,full=false,fixed=false){
   const key=vg+"|"+v;
   if(!full&&!fixed&&cache.has(key))return cache.get(key);
   const ef=v+p.vsb;
   const target=2*phi+ef,drive=vg+p.vsb-vfb;
   u.fill(0);if(fixed)u[0]=target;
   let it=0,qi=0,err=0;
   for(;it<110;it++){
     const y=(u[0]-phi-ef)/ut,y2=y-eg/(2*ut);
     qi=-q*dit*ut*(soft(y)-soft(y2));
     const cit=q*dit*(logistic(y)-logistic(y2));
     for(let i=0;i<n;i++){
       h[i]=p0*Math.exp(-u[i]/ut);e[i]=n0*Math.exp((u[i]-ef)/ut);
       const rho=q*(h[i]-e[i]-na+p.charge*nt[i]*1e6);
       let diag=a[i]+b[i]+q*(h[i]+e[i])*dx[i]/ut;
       let res=(i?a[i]*(u[i]-u[i-1]):0)+(i<m?b[i]*(u[i]-u[i+1]):0)-rho*dx[i];
       if(i===0){diag+=base.C+cit;res+=base.C*(u[0]-drive)-qi}
       if(i===m&&soi){diag+=cBack;res+=cBack*(u[i]-p.backBias)}
       if((i===m&&!soi)||(i===0&&fixed)){delta[i]=0;sup[i]=0;continue}
       const den=diag-(i?a[i]*sup[i-1]:0);
       sup[i]=b[i]/den;delta[i]=(-res+(i?a[i]*delta[i-1]:0))/den;
     }
     err=0;
     for(let i=m;i>=0;i--){if(i<m)delta[i]+=sup[i]*delta[i+1];err=Math.max(err,Math.abs(delta[i]))}
     if(err<2e-10)break;
     const step=Math.min(1,.125/err);
     for(let i=0;i<n;i++)u[i]+=step*delta[i];
   }
   if(it===110||!Number.isFinite(err))throw Error("Задача Пуассона не сошлась. Проверьте концентрации, заряд и смещения.");
   if(fixed){
     const rho0=q*(h[0]-e[0]-na+p.charge*nt[0]*1e6);
     return vfb-p.vsb+target+(b[0]*(target-u[1])-rho0*dx[0]-qi)/base.C;
   }
   iterations=Math.max(it,iterations);
   let sheet=0,dep=0,weighted=0,total=0,dopant=0;
   const nBulk=n0*Math.exp(-ef/ut);
   for(let i=0;i<n;i++){
     const dn=Math.max(0,e[i]-nBulk)*dx[i];
     peakN=Math.max(peakN,e[i]*1e-6);
     sheet+=dn;weighted+=dn*nt[i];dep+=Math.max(0,p0-h[i])*dx[i];
     const rho=q*(h[i]-e[i]-na+p.charge*nt[i]*1e6);
     if(soi||i<m)total+=rho*dx[i];
     dopant+=nt[i]*dx[i];
   }
   const qg=base.C*(drive-u[0]),qb=soi?cBack*(p.backBias-u[m]):a[m]*(u[m]-u[m-1]);
   const balance=Math.abs(qg+qi+total+qb);
   worst=Math.max(worst,balance);
   const field=q*(dep+.5*sheet)/eps*1e-8; // MV/cm
   const impact=sheet>0?weighted/sheet:nt[0];
   const mu=p.mu/(1+impact/p.scatter+field/p.fieldScale+dit*eg*.5e-4/p.interfaceScale);
   const value={psi:u[0],back:u[m],ns:sheet*1e-4,Q:q*sheet,mu,field,impact,gate_Cm2:qg,body_Cm2:qb,it_Cm2:qi,si_Cm2:total,residual_Cm2:balance,iterations:it};
   if(full)value.nodes=Array.from(x,(xx,i)=>({x_nm:xx*1e9,psi_V:u[i],n_cm3:e[i]*1e-6,p_cm3:h[i]*1e-6,Nt_cm3:nt[i],
     E_Vcm:((i<m?u[i]-u[i+1]:u[i-1]-u[i])/(i<m?x[i+1]-x[i]:x[i]-x[i-1]))*.01}));
   if(!full){if(cache.size>12000)cache.clear();cache.set(key,value)}
   return value;
 }
 const Vt=solve(0,0,false,true);
 // Gauss-Legendre, integrated in quasi-Fermi potential from source to drain.
 const nodes=[.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363];
 const weights=[.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763];
 function current(vg,vd,thermal=1){
   if(vd<=0)return 0;
   const source=solve(vg,0),cap=p.W*1e-6*source.Q*p.vsat*1e3;
   if(cap<=0)return 0;
   const resistance=p.contact*1e3/p.W;
   function conduct(v){
     const a=solve(vg,v);
     return a.Q*a.mu*1e-4*thermal*p.W/p.L;
   }
   function ideal(drain){
     const max=Math.min(drain,Math.max(0,vg-Vt)+Math.max(.35,16*ut)),knee=clip(vg-Vt,0,max);
     const bounds=Array.from(new Set([0,clip(knee-4*ut,0,max),clip(knee+4*ut,0,max),max])).sort((a,b)=>a-b);
     let integral=0;
     for(let i=1;i<bounds.length;i++){
       const lo=bounds[i-1],hi=bounds[i],parts=p.quality===3?2:1,half=(hi-lo)/(2*parts);
       for(let j=0;j<parts;j++){
         const mid=lo+(2*j+1)*half;
         for(let l=0;l<4;l++){
           const off=nodes[l]*half;
           integral+=half*weights[l]*(conduct(mid-off)+conduct(mid+off));
         }
       }
     }
     const attenuation=Math.hypot(1,integral/cap);
     return {I:integral/attenuation,g:!resistance||max!==drain?0:conduct(drain)/attenuation**3};
   }
   let d=vd,lo=0,hi=vd;
   for(let i=0;i<40;i++){
     const v=ideal(d),err=d+resistance*v.I-vd;
     if(Math.abs(err)<1e-11||!resistance)return v.I*1e3;
     if(err>0)hi=d;else lo=d;
     const guess=d-err/(1+resistance*v.g);
     d=guess>lo&&guess<hi?guess:.5*(lo+hi);
   }
   throw Error("Не удалось согласовать ток и сопротивление стока.");
 }
 return {solve,current,Vt,vfb,dit:dit*1e-4,oxide,phi,chargeSheet,n,diagnostics:()=>({worst,iterations,peakN})};
}
root.MosPhysics={make,enabled,collectionWeights,rectWeights,kinetics,opticalCurrent};
if(typeof module!=="undefined")module.exports=root.MosPhysics;
})(globalThis);
