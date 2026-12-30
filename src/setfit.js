"use strict";
// Closed-form nonnegative amplitudes, profiled over the time constants.
// Experimental surrogate for a source trace. No operation changes the
// parameters of the drift-diffusion calculation.
const {checked}=require("./junction.js");
const bounds={train_ps:[1,1e9],window_ps:[1,1e10],slow_ns:[0,1e6],baseline_mA:[-1e4,1e4]};
function basis(t,rise,fall){
 if(t>=0)return Math.exp(-t/fall);
 return t<=-5*rise?0:Math.expm1(-5-t/rise)/Math.expm1(-5);
}
function area(t,rise,fall){
 if(t<=-5*rise)return 0;
 const pre=5*rise+Math.min(t,0);
 return (pre+rise*Math.expm1(-pre/rise))/(-Math.expm1(-5))
   -(t>0?fall*Math.expm1(-t/fall):0);
}
function fit(raw){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid fit");
 const {points,...options}=raw;
 const a=checked(options,{train_ps:1500,window_ps:10000,slow_ns:0,baseline_mA:0},bounds,{},"fit");
 if(!Array.isArray(points)||points.length<12||points.length>100000||
    points.some((r,i)=>!Array.isArray(r)||r.length!==2||!r.every(Number.isFinite)||
     Math.abs(r[1])>1e5||Math.abs(r[0])>1e12||(i&&r[0]<=points[i-1][0])))throw Error("Invalid time-current pairs");
 const train=points.filter(v=>v[0]<=a.train_ps);
 if(train.length<12||train[2][0]>=0||train.at(-6)[0]<=0)throw Error("Need baseline and decay samples");
 const slow=1e3*a.slow_ns;
 const hi=Math.min(slow ? .25*slow:1e6,a.train_ps),lo=.01;
 if(hi<=lo)throw Error("Slow component overlaps the lower bound");
 function solve(rise,fast){
   let xx=0,yy=0,xy=0,xi=0,yi=0,ii=0;
   for(const [t,i] of train){
     const x=basis(t,rise,fast),y=slow?basis(t,rise,slow):0,j=i-a.baseline_mA;
     xx+=x*x;yy+=y*y;xy+=x*y;xi+=x*j;yi+=y*j;ii+=j*j;
   }
   const det=xx*yy-xy*xy;
   let A=0,B=0;
   if(det>1e-14*xx*yy){
     A=(xi*yy-yi*xy)/det;B=(yi*xx-xi*xy)/det;
   }
   if(!slow||det<=1e-14*xx*yy||A<0||B<0){
     if(slow&&yy&&(!xx||Math.max(0,yi)**2/yy>Math.max(0,xi)**2/xx))B=Math.max(0,yi/yy),A=0;
     else A=xx?Math.max(0,xi/xx):0,B=0;
   }
   const error=Math.max(0,ii-A*xi-B*yi);
   return {rise,fast,A,B,error};
 }
 // A coarse scan avoids local minima at the clipped pre-trigger samples.
 const span=Math.max(.02,Math.min(-train[0][0]/2,a.train_ps));
 let best=solve(lo,lo);
 for(let i=0;i<=16;i++)for(let j=0;j<=24;j++){
   const h=solve(lo*(span/lo)**(i/16),lo*(hi/lo)**(j/24));
   if(h.error<best.error)best=h;
 }
 for(let step=.4;step>1e-7;step*=.5)for(let pass=0;pass<6;pass++){
   const old=best;
   for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++){
     const x=Math.min(span,Math.max(lo,old.rise*Math.exp(i*step)));
     const y=Math.min(hi,Math.max(lo,old.fast*Math.exp(j*step)));
     const h=solve(x,y);
     if(h.error<best.error)best=h;
   }
   if(old===best)break;
 }
 const {rise,fast,A,B}=best;
 const value=t=>A*basis(t,rise,fast)+(slow?B*basis(t,rise,slow):0);
 const charge=t=>A*area(t,rise,fast)+(slow?B*area(t,rise,slow):0);
 let measured=0,loss=0;
 const curve=points.map(([t,i],j)=>{
   if(j)measured+=(i+points[j-1][1]-2*a.baseline_mA)*.5*(t-points[j-1][0]);
   const model=value(t),difference=i-a.baseline_mA-model;
   if(t>a.train_ps)loss+=difference*difference;
   return {time_ps:t,signal_mA:i-a.baseline_mA,fit_mA:model,residual_mA:difference,
     integrated_fC:measured,model_fC:charge(t)-charge(points[0][0])};
 });
 const held=points.length-train.length;
 return {summary:{...a,train:train.length,held,rise_ps:rise,fast_ps:fast,fast_mA:A,slow_mA:B,
   trainRMS_mA:Math.sqrt(best.error/train.length),heldRMS_mA:held?Math.sqrt(loss/held):null,
   window_fC:charge(a.window_ps)-charge(points[0][0]),windowFast_fC:A*(area(a.window_ps,rise,fast)-area(points[0][0],rise,fast)),
   slowFractionObserved:slow?-Math.expm1(-train.at(-1)[0]/slow):null,
   extrapolated:a.window_ps>points.at(-1)[0]},curve};
}
module.exports={basis,area,fit};
