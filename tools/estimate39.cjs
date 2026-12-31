"use strict";
// Paired numerical uncertainty. Fail closed if the denominator's
// interval contains zero. A sampled peak is a per-realisation metric.
const A=require("node:assert/strict");
const {critical}=require("../src/replicas.js");
const {mean,stats}=require("./stat38.cjs");

function fieller(base,trial,margin=.05){
 const n=base.length;
 if(n!==trial.length||!critical[n]||!base.every(Number.isFinite)||
    !trial.every(Number.isFinite)||!(margin>0&&margin<1))throw Error("Invalid paired samples or margin");
 const x=mean(base),y=mean(trial);
 let xx=0,xy=0,yy=0;
 for(let i=0;i<n;i++){
   const a=base[i]-x,b=trial[i]-y;
   xx+=a*a;xy+=a*b;yy+=b*b;
 }
 const scale=critical[n]**2/(n*(n-1));
 // Solve (y-rx)^2 <= t^2 var_mean(Y-rX). Form the discriminant
 // from the residual variance near its minimum to avoid cancellation.
 const a=x*x-scale*xx;
 const bound={ratio:x===0?null:y/x,low:null,high:null,bounded:0,passes:0};
 if(a<=0)return bound;
 const center=(x*y-scale*xy)/a;
 const residual=trial.map((v,i)=>v-center*base[i]);
 const bias=mean(residual);
 const sum=residual.reduce((s,v)=>s+(v-bias)**2,0);
 const radius=Math.sqrt(Math.max(0,scale*sum-bias*bias)/a);
 const low=center-radius,high=center+radius;
 return {...bound,low,high,bounded:1,passes:+(low>1-margin&&high<1+margin)};
}

function compare(rows,kind,base,n){
 const pick=k=>rows.filter(r=>r.kind===k&&r.index<n).sort((a,b)=>a.index-b.index);
 const x=pick(base),y=pick(kind);
 A.equal(x.length,n);A.equal(y.length,n);
 for(let i=0;i<n;i++){
   A.equal(x[i].index,i);A.equal(y[i].index,i);A.equal(x[i].seed,y[i].seed);
   A.equal(x[i].end_ps,y[i].end_ps);
 }
 return ["peak_mA","charge_fC","source_fC","dark_mA","holes"].map(metric=>{
   const a=x.map(r=>r[metric]),b=y.map(r=>r[metric]);
   const values=stats(b),ref=stats(a),delta=stats(b.map((v,i)=>v-a[i]));
   const out=fieller(a,b);
   return {kind,base,n,metric,end_ps:x[0].end_ps,average:values.avg,half:values.half,
     reference:ref.avg,delta:delta.avg,halfDelta:delta.half,
     deltaPct:out.ratio===null?null:100*(out.ratio-1),
     lowPct:out.bounded?100*(out.low-1):null,highPct:out.bounded?100*(out.high-1):null,
     bounded:out.bounded,passes:out.passes};
 });
}

function limits(rows){
 const set=[];
 for(const [kind,base] of [["step1","reference"],["fine","reference"],["joint","reference"],
      ["s2","reference"],["s1","s2"],["s1","step1"]]){
   for(const n of [4,8,12])set.push(...compare(rows,kind,base,n));
 }
 return set;
}

module.exports={fieller,compare,limits};
