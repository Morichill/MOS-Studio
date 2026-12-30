"use strict";
// A counterfactual, sub-grid probe. Quasistatic sphere in crystalline Si.
// Its Drude work replaces (never adds to) a homogeneous estimate. It is
// not fed back into the macroscopic solver and is not a nucleation law.
const L=require("./physics.js"),I=require("./incubation.js");
const host=3.4757,lambda=1550e-9,k0=2*Math.PI/lambda,w=k0*L.c;
const nu=3e14,unit=L.q**2*1e6/(L.e0*.18*9.1093837e-31*(w*w+nu*nu));
const zero=host**2/unit,free=L.e0*9.1093837e-31*w*w/(L.q**2)*1e-6;
const alpha=130/globalThis.SiFront.properties(300).solidC;
function drude(n){
 if(!(n>=0&&Number.isFinite(n)))throw Error("Invalid electron density");
 const h=host**2,x=h-unit*n,y=nu/w*unit*n;
 const enhancement=(3*h)**2/((x+2*h)**2+y*y);
 const nIm=y/Math.sqrt(2*(Math.hypot(x,y)+x));
 return {enhancement,alpha_cm:2*k0*nIm*.01,work_cm:k0*y*enhancement/host*.01};
}
// Fraction of the 3-D heat kernel inside a ball of radius a at its centre.
// argument = a / (2 sqrt(integrated diffusivity)).
function ball(x){
 if(x<=0)return 0;
 if(x>=7)return 1;
 const factor=2/Math.sqrt(Math.PI);
 if(x<.3){
   let sum=0,t=1;
   for(let j=0;j<10;j++){sum+=t/(2*j+3);t*=-x*x/(j+1)}
   return 2*factor*x**3*sum;
 }
 const y=1/(1+.3275911*x),e=Math.exp(-x*x);
 const erfc=y*(.254829592+y*(-.284496736+y*(1.421413741+y*(-1.453152027+y*1.061405429))))*e;
 return Math.max(0,1-erfc-factor*x*e);
}
function kernel(time_ps,radius_nm,D,tau_ps=.5,order=48){
 if(!(radius_nm>0&&D>=0&&tau_ps>0&&Number.isInteger(order)&&order>0))throw Error("Invalid kernel");
 if(time_ps<=0)return 0;
 // Integrate in the released fraction v=1-exp(-u/tau) instead of u.
 const h=-Math.expm1(-time_ps/tau_ps)/order;
 let sum=0;
 for(let j=0;j<order;j++){
   const u=-tau_ps*Math.log1p(-(j+.5)*h);
   sum+=ball(radius_nm*.0005/Math.sqrt(D*u+alpha*(time_ps-u)));
 }
 return sum*h;
}
function sampled(a,t,i,frozen){
 if(t<=0&&frozen)return 0;
 if(frozen)return frozen[i];
 if(t<=a[0].time_ps)return a[0].values[i];
 let lo=0,hi=a.length-1;
 if(t>=a[hi].time_ps)return a[hi].values[i];
 while(hi-lo>1){const m=(lo+hi)>>1;if(a[m].time_ps>t)hi=m;else lo=m}
 const u=(t-a[lo].time_ps)/(a[hi].time_ps-a[lo].time_ps);
 return (1-u)*a[lo].values[i]+u*a[hi].values[i];
}
// Top-hat spatial power deposition, but time profile from the independent
// B-only solve. All planes use their own seed and their own probe history.
function probe(a,b,z,delay,{frozen=null,radius=30,step=.125,order=48}={}){
 if(!a.length||!b.length||!z.length||!(radius>0&&radius<=60&&step>=.025&&step<=.5)||
    !Number.isFinite(delay)||[...a,...b].some(v=>v.values.length!==z.length))throw Error("Invalid probe");
 const count=Math.round(40/step),n=count+Math.ceil(5/step);
 const kernels=[0,.01].map(D=>Float64Array.from({length:n},(_,j)=>kernel((j+.5)*step,radius,D,.5,order)));
 const signals=z.map(()=>new Float64Array(count));
 // Exact partition of piecewise constant powers between the finer time bins.
 for(let j=0;j<b.length;j++){
   const prev=j?b[j-1].time_ps:b[0].time_ps-b[0].dt_ps;
   const now=b[j].time_ps;
   for(let t=Math.max(0,Math.floor(prev/step));t<Math.min(count,Math.ceil(now/step));t++){
     const l=Math.max(prev,t*step),r=Math.min(now,(t+1)*step);
     if(r<=l)continue;
     for(let i=0;i<z.length;i++){
       const df=b[j].values[i]-(j?b[j-1].values[i]:0);
       if(!(df>=-1e-12))throw Error("Non-monotone fluence");
       const carriers=sampled(a,delay-20+.5*(l+r),i,frozen);
       signals[i][t]+=Math.max(0,df)*(r-l)/(now-prev)*drude(carriers).work_cm;
     }
   }
 }
 const out={local:0,stationary:0,mobile:0,zLocal:0,zStationary:0,zMobile:0};
 for(let i=0;i<z.length;i++){
   const q=signals[i],total=q.reduce((u,v)=>u+v,0);
   if(total>out.local){out.local=total;out.zLocal=z[i]}
   for(const [k,key] of ["stationary","mobile"].entries()){
     if(total<=out[key])continue;
     let peak=0;
     for(let t=0;t<n;t++){
       let sum=0;
       for(let j=0;j<=Math.min(count-1,t);j++)sum+=q[j]*kernels[k][t-j];
       peak=Math.max(peak,sum);
     }
     if(peak>out[key]){out[key]=peak;out[k?"zMobile":"zStationary"]=z[i]}
   }
 }
 return {delay_ps:delay,radius_nm:radius,step_ps:step,order,ka:k0*host*radius*1e-9,...out,
   localRatio:out.local/I.hM,stationaryRatio:out.stationary/I.hM,mobileRatio:out.mobile/I.hM};
}
module.exports={zero,free,alpha,drude,ball,kernel,sampled,probe};
