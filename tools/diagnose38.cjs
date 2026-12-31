"use strict";
// Diagnostic inequalities for the positive post-peak components of
// Teng et al., Eq. 1. No inference of the slow time from a fast trace.
const A=require("node:assert/strict"),read=require("./study-table.cjs");
const {save,mean,score}=require("./stat38.cjs");
const {sample}=require("../src/scope.js");
const area=(T,tau)=>-tau*Math.expm1(-T/tau);
function integral(trace,a,b){
 if(!(a<b)||a<trace[0].time_ps||b>trace.at(-1).time_ps)throw Error("Outside trace");
 const knots=[a,...trace.map(r=>r.time_ps).filter(x=>x>a&&x<b),b];
 let res=0;
 for(let j=1;j<knots.length;j++){
    const lo=knots[j-1],hi=knots[j];
    res+=.5*(hi-lo)*(sample(trace,lo)+sample(trace,hi));
 }
 return res;
}
function bounds(){
 const rows=[],table=read("transients38"),bias=read("teng38");
 for(const v of bias){
    const {gate_V,drain_V,observed_mA,observed_ps,slow_ns,selected,raw_ps}=v;
    const curve=table.filter(r=>r.gate_V===gate_V&&r.drain_V===drain_V);
    if(slow_ns!==null)A.ok(1000*slow_ns>observed_ps);
    for(const window_ps of [10,20,30]){
       const width=area(window_ps,observed_ps);
       const lower_fC=observed_mA*width;
       const upper_fC=observed_mA*(slow_ns===null?window_ps:area(window_ps,slow_ns*1000));
       const mc_fC=integral(curve,raw_ps,raw_ps+window_ps);
       // Could an unmodelled trigger offset alone satisfy the lower
       // bound? Maximise the integral over the entire trace, not just
       // those placements which start at the simulated maximum.
       const begin=curve[0].time_ps,end=curve.at(-1).time_ps-window_ps;
       const starts=new Set([begin,end]);
       for(const r of curve)for(const t of [r.time_ps,r.time_ps-window_ps])if(t>=begin&&t<=end)starts.add(t);
       const times=Array.from(starts).sort((a,b)=>a-b);
       const integrate=t=>integral(curve,t,Math.min(t+window_ps,curve.at(-1).time_ps));
       const slope=t=>sample(curve,Math.min(t+window_ps,curve.at(-1).time_ps))-sample(curve,t);
       let max_fC=0,max_at=begin;
       function candidate(t){
         const q=integrate(t);
         if(q>max_fC){max_fC=q;max_at=t}
       }
       candidate(begin);
       for(let j=1;j<times.length;j++){
         const l=times[j-1],r=times[j],a=slope(l),b=slope(r);
         candidate(r);
         if(a>0&&b<0)candidate(l+(r-l)*a/(a-b));
       }
       const effective_ps=mc_fC/v.raw_mA;
       const stress=factor=>max_fC/(factor*observed_mA*area(window_ps,observed_ps*factor));
       rows.push({gate_V,drain_V,selected,window_ps,observed_ps,slow_ns,lower_fC,upper_fC,mc_fC,
          percent:100*mc_fC/lower_fC,width_ps:width,effective_ps,
          max_fC,max_at,maxPercent:100*max_fC/lower_fC,
          shapePct:100*effective_ps/width,shapeMaxPct:100*max_fC/(width*v.raw_mA),
          minGain:lower_fC/max_fC,limit:100,relax5:100*stress(.95),relax10:100*stress(.90)});
    }
 }
 save("bounds",rows);
 return rows;
}
function scale(){
 const rows=[],data=read("teng38");
 for(const column of ["raw_mA","fit_mA","dd_mA","dd_rc_mA"]){
   for(const gate of ["all",0,.4,.6,1]){
     const cohort=data.filter(r=>gate==="all"||r.gate_V===gate);
     const anchors=cohort.filter(r=>r.selected),control=cohort.filter(r=>!r.selected);
     for(const source of ["reference","control"]){
       const train=source==="reference"?anchors:control;
       if(train.length===0)continue;
       const ratios=train.map(r=>r.observed_mA/r[column]);
       const lo=Math.min(...ratios),hi=Math.max(...ratios);
       // Optimal scalar for max |scale/ratio - 1| is the harmonic
       // mean of the two extremes. Also report OLS in current units.
       const minimax=2*lo*hi/(lo+hi);
       const ls=mean(train.map(r=>r.observed_mA*r[column]))/mean(train.map(r=>r[column]**2));
       const evalSet=gain=>control.map(r=>({...r,scaled_mA:r[column]*gain}));
       const s=score(evalSet(minimax),"scaled_mA"),o=score(evalSet(ls),"scaled_mA");
       rows.push({model:column,gate:String(gate),source,n:train.length,test:control.length,
          lo,hi,minimax,trainMax:100*(hi-lo)/(hi+lo),testMax:s.maxPercent,testMAPE:s.mape,
          ols:ls,olsMAPE:o.mape,olsRMSE:o.rmse});
     }
   }
 }
 save("gain",rows);
 return rows;
}
function charges(){
 const lab=read("teng-charge37"),current=read("teng-current37"),model=read("long38");
 const list=[];
 for(const gate_V of [0,1]){
   const Q=t=>lab.find(r=>r.time_ps===t)["vg"+gate_V+"_pC"];
   const wave=current.map(r=>({time_ps:r.time_ps,read_mA:r["vg"+gate_V+"_mA"]}));
   for(const [a,b] of [[-100,0],[0,30],[0,100],[100,500],[500,1000],[1000,3000],[1000,10000],[3000,10000]]){
     const delta=Q(b)-Q(a);
     const value=b<=3000?integral(wave,a,b)*.001:null;
     for(const geom of ["base","pd"]){
       const q=t=>model.find(r=>r.geom===geom&&r.gate_V===gate_V&&r.time_ps===t);
       const mc=q(b).model_pC-q(a).model_pC;
       const aligned=q(b).aligned_pC===null?null:q(b).aligned_pC-q(a).aligned_pC;
       list.push({gate_V,geom,from_ps:a,to_ps:b,delta_pC:delta,figure1_pC:value,
          model_pC:mc,aligned_pC:aligned,current_mA:delta*1e3/(b-a),model_mA:mc*1e3/(b-a)});
     }
   }
 }
 save("increments",list);
 return list;
}
function main(){bounds();scale();charges()}
if(require.main===module)main();
module.exports={area,integral,bounds,scale,charges,main};
