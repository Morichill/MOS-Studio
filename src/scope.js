"use strict";
// Forward observation model for a finite window around an isolated pulse.
// The fast exponential and a locally constant slow term approximate Eq. 1
// of Teng et al., SAND2022-4080C, when t_window << tau_npn. No measured
// time constants are supplied to this fit. Time in ps, current in mA.
function check(rows){
 if(!Array.isArray(rows)||rows.length<2||rows.some((r,i)=>
   !Number.isFinite(r.time_ps)||!Number.isFinite(r.read_mA)||i&&r.time_ps<=rows[i-1].time_ps))
   throw Error("Invalid oscilloscope trace");
}
function sample(rows,t){
 const n=rows.length;
 if(t<rows[0].time_ps)return 0;
 if(t>rows[n-1].time_ps)return null;
 let lo=0,hi=n-1;
 while(hi-lo>1){
   const mid=(lo+hi)>>1;
   if(rows[mid].time_ps<=t)lo=mid;else hi=mid;
 }
 const a=rows[lo],b=rows[hi],f=(t-a.time_ps)/(b.time_ps-a.time_ps);
 return a.read_mA+f*(b.read_mA-a.read_mA);
}
function acquisition(rows,period_ps=10,phases=32){
 check(rows);
 if(!Number.isFinite(period_ps)||period_ps<=0||!Number.isInteger(phases)||phases<1||phases>1000||
    (rows.at(-1).time_ps-rows[0].time_ps)/period_ps>1e6)
   throw Error("Invalid sampling interval");
 const result=[];
 const first=rows[0].time_ps,end=rows.at(-1).time_ps;
 for(let j=0;j<phases;j++){
   const shift=j*period_ps/phases;
   let maximum=-Infinity,when=0;
   for(let i=Math.ceil((first-shift)/period_ps);i<=Math.floor((end-shift)/period_ps);i++){
     const t=i*period_ps+shift,v=sample(rows,t);
     if(v!==null&&v>maximum){maximum=v;when=t}
   }
   if(Number.isFinite(maximum))result.push({shift_ps:shift,peak_mA:maximum,peak_ps:when});
 }
 return result;
}
function basis(t,rise,fall){
 if(t<0)return t< -5*rise?0:-Math.expm1(-5-t/rise);
 return Math.exp(-t/fall);
}
// Two nonnegative coefficients. Boundary solutions are evaluated
// explicitly; clipping a negative amplitude would bias the other.
function project(points,center,rise,fall){
 let xx=0,xy=0,yy=0,xz=0,yz=0,zz=0;
 for(const {time_ps,read_mA:z} of points){
   const t=time_ps-center;
   const x=basis(t,rise,fall),y=t<0?x:1;
   xx+=x*x;xy+=x*y;yy+=y*y;xz+=x*z;yz+=y*z;zz+=z*z;
 }
 let fast=0,slow=0,sse=zz;
 function keep(a,b){
   if(!(a>=0&&b>=0))return;
   const loss=zz+a*a*xx+b*b*yy+2*(a*b*xy-a*xz-b*yz);
   if(loss<sse){fast=a;slow=b;sse=Math.max(0,loss)}
 }
 if(xx>0)keep(xz/xx,0);
 if(yy>0)keep(0,yz/yy);
 const det=xx*yy-xy*xy;
 if(det>1e-12*xx*yy)keep((xz*yy-yz*xy)/det,(yz*xx-xz*xy)/det);
 return {center_ps:center,rise_ps:rise,fall_ps:fall,fast_mA:fast,slow_mA:slow,
   peak_mA:fast+slow,sse,condition:det>0?xx*yy/det:null};
}
function fit(rows,options={}){
 check(rows);
 const {after_ps=45,leading_ps=50,spacing_ps=.5}=options;
 if(![after_ps,leading_ps,spacing_ps].every(Number.isFinite)||after_ps<=0||leading_ps<0||
    spacing_ps<=0||(after_ps+leading_ps)/spacing_ps>6000)throw Error("Invalid fitting window");
 const points=[];
 // Before the simulated window the paired light and dark states coincide.
 // For measured data, require the caller to supply the pretrigger samples.
 const peak=rows.reduce((a,b)=>a.read_mA>b.read_mA?a:b);
 if(!(peak.read_mA>0))return {status:"NO_POSITIVE_PULSE"};
 const limit=Math.min(after_ps,rows.at(-1).time_ps);
 for(let i=-Math.floor(leading_ps/spacing_ps);i<=Math.floor(limit/spacing_ps);i++){
   const t=i*spacing_ps;
   points.push({time_ps:t,read_mA:sample(rows,t)});
 }
 if(points.length<12||limit-peak.time_ps<4*spacing_ps)return {status:"SHORT_WINDOW"};
 const lo=.05,ceiling=500,span=Math.max(1,Math.min(18,.4*limit));
 const center=(v)=>Math.max(-leading_ps,Math.min(limit-2*spacing_ps,v));
 let best=project(points,peak.time_ps,2,20);
 function attempt(c,r,f){
   const candidate=project(points,center(c),Math.max(lo,Math.min(40,r)),Math.max(.5,Math.min(ceiling,f)));
   if(candidate.sse<best.sse)best=candidate;
 }
 for(let i=-4;i<=4;i++)for(let j=0;j<9;j++)for(let k=0;k<12;k++)
   attempt(peak.time_ps+i*span/4,.125*2**j,.5*1000**(k/11));
 for(let d=.25;d>=.0001;d*=.5)for(let pass=0;pass<6;pass++){
   const b=best;
   for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=-1;k<=1;k++)
     attempt(b.center_ps+d*i*span,b.rise_ps*Math.exp(j*d),b.fall_ps*Math.exp(k*d));
   if(best===b)break;
 }
 return {...best,points:points.length,rms_mA:Math.sqrt(best.sse/points.length),
    status:best.fast_mA===0?"FLAT":best.fall_ps>.999*ceiling?"CENSORED":"SHORT_FIT"};
}
function observation(rows,options={}){
 const chosen=rows.filter(v=>v.time_ps<= (options.after_ps??45));
 check(chosen);
 const peak=chosen.reduce((a,b)=>a.read_mA>b.read_mA?a:b);
 const sampled=acquisition(chosen);
 const profile=fit(chosen,options);
 const values=sampled.map(v=>v.peak_mA);
 return {raw_mA:peak.read_mA,raw_ps:peak.time_ps,sampleMin_mA:Math.min(...values),
   sampleMax_mA:Math.max(...values),sampleMean_mA:values.reduce((a,b)=>a+b)/values.length,
   fit_mA:profile.peak_mA??null,fit_ps:profile.center_ps??null,rise_ps:profile.rise_ps??null,
   fast_ps:profile.fall_ps??null,plateau_mA:profile.slow_mA??null,rms_mA:profile.rms_mA??null,status:profile.status};
}
module.exports={sample,acquisition,basis,project,fit,observation};
