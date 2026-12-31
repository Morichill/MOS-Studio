"use strict";
// Cross-check the archived 2.18 study without a particle cache, refitting
// the experimental data, or altering any of the original measurements.
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
const read=require("./study-table.cjs");
const {csv}=require("../src/experiment.js");
const {Q}=require("../src/pic.js"); // fC per elementary charge

// Original Teng acquisition and 2.18 emc settings. Times in ps. The
// transfer function is a model of the instrument, not its calibration.
const bandwidth_GHz=20;
const tau_ps=1000/(2*Math.PI*bandwidth_GHz);
const sameBias=(r,b)=>r.gate_V===b.gate_V&&r.drain_V===b.drain_V;
const near=(x,y)=>assert.ok(Number.isFinite(x)&&Math.abs(x-y)<1e-8, x+" vs "+y);
const mean=x=>x.reduce((s,v)=>s+v,0)/x.length;
const peak=(rows,key)=>rows.reduce((a,b)=>a[key]>=b[key]?a:b);
function timing(records){
 const {pre,steps,dt_fs,max_ps}=records[0];
 for(const r of records){
   assert.deepEqual([r.pre,r.steps,r.dt_fs,r.max_ps],[pre,steps,dt_fs,max_ps]);
 }
 const dt=dt_fs/1000;
 return {dt,pre_ps:pre*dt,start_ps:(Math.round(max_ps/dt)-steps)*dt};
}

// For y_j = a y_(j-1) + (1-a) x, a=exp(-h/tau), return the last
// sample and the mean of samples 1 through N. Current x is held constant
// inside a saved bin. Original 2.18 results applied the filter *before*
// downsampling. Only the original source bins retain that exact answer.
function heldBin(y,x,N,h){
 assert.ok(Number.isInteger(N)&&N>0&&Number.isFinite(h)&&h>0);
 const step=h/tau_ps,weight=-Math.expm1(-N*step);
 return {end:y+(x-y)*weight,avg:x+(y-x)*weight/(N*Math.expm1(step))};
}
function terminals(bins,dt){
 const trace=[],state=[0,0,0,0];
 let maxKcl=0,maxFilteredKcl=0,sum2=0,maxError=0,maxDifference=0;
 let charge=0,duration=0;
 for(const r of bins){
   const N=Math.round(r.step_ps/dt);
   near(N*dt,r.step_ps);
   // All currents positive INTO the device. Compare -S with +D.
   const inputs=[r.deltaS_mA,r.deltaD_mA,r.deltaG_mA,r.deltaB_mA];
   const filtered=inputs.map((x,j)=>{
     const v=heldBin(state[j],x,N,dt);
     state[j]=v.end;
     return v.avg;
   });
   const [s,d,g,b]=filtered;
   const error=-s-r.read_mA;
   maxKcl=Math.max(maxKcl,Math.abs(inputs.reduce((a,b)=>a+b)));
   maxFilteredKcl=Math.max(maxFilteredKcl,Math.abs(s+d+g+b));
   maxError=Math.max(maxError,Math.abs(error));
   maxDifference=Math.max(maxDifference,Math.abs(d+s));
   sum2+=error*error*r.step_ps;
   duration+=r.step_ps;
   charge+=r.step_ps*r.read_mA;
   near(charge,r.read_fC);
   trace.push({time:r.time_ps,source:-s,drain:d,gate:g,back:b});
 }
 const s=peak(trace,"source"),d=peak(trace,"drain"),archived=peak(bins,"read_mA");
 return {
   bandwidth_GHz,tau_ps,dt_fs:dt*1000,bins:bins.length,
   archivedSource_mA:archived.read_mA,heldSource_mA:s.source,heldDrain_mA:d.drain,
   sourceAt_ps:s.time,drainAt_ps:d.time,drainAtSource_mA:s.drain,
   gateAtSource_mA:s.gate,backAtSource_mA:s.back,
   drainMinusSourcePeak_mA:d.drain-s.source,maxTerminalDifference_mA:maxDifference,
   sourcePeakError_mA:s.source-archived.read_mA,
   sourceRmsError_mA:Math.sqrt(sum2/duration),sourceMaxError_mA:maxError,
   maxKcl_mA:maxKcl,maxFilteredKcl_mA:maxFilteredKcl
 };
}

// Eq. (1) with nonnegative amplitudes and a slow time >= the fast
// time. Fig. 7 explicitly omits VGS=0 because just one exponential was
// needed. Missing points on the other curves have no such guarantee.
function fitBounds(b,T){
 const A=b.peak_mA,fast=b.fast_ps,slow=b.slow_ns;
 assert.ok(T>0&&A>0&&fast>0);
 const charge=t=>-A*t*Math.expm1(-T/t);
 const lower_fC=charge(fast);
 if(b.gate_V===0){
   assert.equal(slow,null);
   return {model:"single",lower_fC,upper_fC:lower_fC};
 }
 if(slow===null)return {model:"slowUnknown",lower_fC,upper_fC:A*T};
 assert.ok(1000*slow>=fast);
 return {model:"twoTimes",lower_fC,upper_fC:charge(1000*slow)};
}

// Fixed electrode voltages, unchanged dark trajectories, primary pairs
// born at one location, no multiplication. Terminal current is positive
// into the device. Integrating -delta I_S from before the pulse yields
// q [W_S(h)-W_S(e)] per pair. Extend W_S to 1 after exit at S and 0
// after exit elsewhere: this includes contact crossing as well as metal
// charge. Since 0 <= W_S <= 1, |Q(t)| <= q N. The difference between
// two arbitrary times is bounded by 2 q N even for reversed motion.
// Convolution with a nonnegative kernel of unit area preserves the bound.
// The test concerns the experimental fit conditional on the optical
// model. The coupled simulations can change the dark carrier motion.
function primaryBound(pairsMax,lower_fC){
 assert.ok(Number.isFinite(pairsMax)&&pairsMax>0&&Number.isFinite(lower_fC)&&lower_fC>=0);
 const primary_fC=Q*pairsMax,directWindow_fC=2*primary_fC;
 return {pairsMax,primary_fC,directWindow_fC,lowerPerPrimary:lower_fC/primary_fC,
   beyondDirect_fC:Math.max(0,lower_fC-directWindow_fC),excludesDirect:+(lower_fC>directWindow_fC)};
}

// Integrate the linear interpolant of the saved bin means at their
// centre times. Its primitive is quadratic between centres.
function interpolant(trace){
 const times=trace.map(r=>r.time_ps),values=trace.map(r=>r.read_mA);
 const area=[0],slope=[];
 for(let i=1;i<trace.length;i++){
   const h=times[i]-times[i-1];
   assert.ok(h>0);
   slope.push((values[i]-values[i-1])/h);
   area.push(area[i-1]+h*(values[i]+values[i-1])/2);
 }
 function at(t){
   let lo=0,hi=times.length-1;
   while(hi-lo>1){
     const m=(lo+hi)>>1;
     if(times[m]>t)hi=m;else lo=m;
   }
   const dx=t-times[lo],current=values[lo]+slope[lo]*dx;
   return {current,charge:area[lo]+dx*(current+values[lo])/2};
 }
 return {times,at};
}

// Maximise F(s+T)-F(s) on the complete support, including interior
// stationary points, without assuming a unique positive peak.
function aperture(trace){
 const {times,at}=interpolant(trace);
 return T=>{
   const begin=times[0],end=times.at(-1)-T;
   if(!(T>0&&begin<=end))throw Error("Window outside archived trace");
   const cuts=new Set([begin,end]);
   for(const time of times)for(const x of [time,time-T])if(x>begin&&x<end)cuts.add(x);
   let best=-Infinity,previous;
   for(const s of Array.from(cuts).sort((a,b)=>a-b)){
     const a=at(s),b=at(s+T),q=b.charge-a.charge,v=b.current-a.current;
     best=Math.max(best,q);
     if(previous&&previous.v>0&&v<0){
       const width=(s-previous.s)*previous.v/(previous.v-v);
       best=Math.max(best,previous.q+.5*width*previous.v);
     }
     previous={s,q,v};
   }
   return best;
 };
}
// Test the time dependence independently of an overall positive gain.
// For the post-peak sum of two nonnegative exponentials (Eq. 1), with
// tauSlow >= tauFast, Q2 >= exp(-h/tauFast) Q1 in consecutive windows
// of length h. Shift the simulated peak registration by up to 3 ps.
// Two 13 ps windows fit on every mean and individual archived trace
// throughout that range. No extension or clipping of the trace.
function shape(trace,fast,h=13,radius=3){
 assert.ok(Number.isFinite(fast)&&fast>0&&h>0&&radius>=0);
 const {times,at}=interpolant(trace);
 const {time_ps:t,read_mA:peak_mA}=peak(trace,"read_mA");
 const start=t-radius,stop=t+radius;
 if(!(times[0]<=start&&stop+2*h<=times.at(-1)))throw Error("Incomplete adjacent windows");
 const r=Math.exp(-h/fast);
 // A linear interpolant can reach its minimum only at a knot or end.
 let minSignal_mA=Math.min(at(start).current,at(stop+2*h).current);
 const cuts=new Set([start,t,stop]);
 for(const {time_ps:u,read_mA:y} of trace){
   if(u>=start&&u<=stop+2*h)minSignal_mA=Math.min(minSignal_mA,y);
   for(const s of [u,u-h,u-2*h])if(s>start&&s<stop)cuts.add(s);
 }
 if(!(minSignal_mA>0))throw Error("Nonpositive signal in adjacent windows");
 // Each area and Q2-r*Q1 is piecewise quadratic. Check its extrema
 // at each cut and at interior zeros of its linear derivative.
 let previous,first_fC,second_fC,min1=Infinity,min2=Infinity,best=-Infinity,bestAt;
 function keep(k,s,q){
   if(k===0)min1=Math.min(min1,q);
   if(k===1)min2=Math.min(min2,q);
   if(k===2&&q>best){best=q;bestAt=s}
 }
 for(const s of Array.from(cuts).sort((a,b)=>a-b)){
   const a=at(s),b=at(s+h),c=at(s+2*h);
   const p=b.charge-a.charge,q=c.charge-b.charge;
   const dp=b.current-a.current,dq=c.current-b.current;
   if(s===t){first_fC=p;second_fC=q}
   const value=[p,q,q-r*p],derivative=[dp,dq,dq-r*dp];
   for(let k=0;k<3;k++){
     keep(k,s,value[k]);
     if(!previous)continue;
     const left=previous.derivative[k],right=derivative[k];
     if(left*right<0){
       const d=(s-previous.s)*left/(left-right);
       keep(k,previous.s+d,previous.value[k]+.5*d*left);
     }
   }
   previous={s,value,derivative};
 }
 if(!(min1>0&&min2>0))throw Error("Nonpositive charge in adjacent windows");
 return {fast_ps:fast,h_ps:h,radius_ps:radius,first_ps:times[0],last_ps:times.at(-1),
   peak_ps:t,peak_mA,startMin_ps:start,startMax_ps:stop,minSignal_mA,
   minFirst_fC:min1,minSecond_fC:min2,first_fC,second_fC,ratioAtPeak:second_fC/first_fC,
   ratioLower:r,maxMargin_fC:best,at_ps:bestAt,below:+(best<0)};
}

function individualCurves(bins,seeds){
 const keys=Array.from(new Set(seeds.map(r=>r.seed)));
 const n=keys.length;
 assert.equal(n,4);
 const curves=keys.map(seed=>seeds.filter(r=>r.seed===seed));
 for(const curve of curves){
   assert.equal(curve.length,bins.length);
   for(let j=0;j<bins.length;j++)near(curve[j].time_ps,bins[j].time_ps);
 }
 for(let j=0;j<bins.length;j++)near(mean(curves.map(c=>c[j].read_mA)),bins[j].read_mA);
 return curves;
}

function windows(b,bins,curves){
 const keys=curves.map(c=>c[0].seed),n=curves.length;
 const meanWindow=aperture(bins),individual=curves.map(aperture);
 return [10,20,30].map(T=>{
   const bound=fitBounds(b,T),best=individual.map(f=>f(T)),maxMean_fC=meanWindow(T);
   const meanMax_fC=mean(best),bestSeed_fC=Math.max(...best);
   const sd_fC=Math.sqrt(best.reduce((s,q)=>s+(q-meanMax_fC)**2,0)/(n-1));
   // Pointwise Student interval for E[max Q_i]. This is not an interval
   // for max E[Q_i], a simultaneous band, or measurement uncertainty.
   const half95_fC=3.182446305284263*sd_fC/Math.sqrt(n);
   const pct=v=>100*v/bound.lower_fC;
   return {window_ps:T,n,...bound,maxMean_fC,meanMax_fC,sd_fC,half95_fC,
     bestSeed_fC,bestSeed:keys[best.indexOf(bestSeed_fC)],
     maxMeanPct:pct(maxMean_fC),bestSeedPct:pct(bestSeed_fC),
     upperMeanMaxPct:pct(meanMax_fC+half95_fC),below:best.filter(q=>q<bound.lower_fC).length};
 });
}

// The absolute return monitor starts at zero at start_ps-pre_ps, before
// acquisition, unlike the incremental photoresponse. Divide both returns by
// the accumulated filter weight to obtain conditional historical means.
// A separate diagnostic continues a common stationary prehistory estimated
// by injection minus dark DC. Adding the same history preserves delta I_e.
// Neither correction changes the archived current or bounds total current.
function returns(r,clock){
 const {pre_ps,start_ps}=clock,history_ps=r.at_ps-start_ps+pre_ps;
 assert.ok(history_ps>0);
 const weight=-Math.expm1(-history_ps/tau_ps);
 const missing=(1-weight)*r.meanMargin_mA;
 near(r.limit_mA-r.dc_mA,r.meanMargin_mA);
 near(r.returnDark_mA-r.return_mA,r.electron_mA);
 return {kind:r.kind,gate_V:r.gate_V,drain_V:r.drain_V,n:r.n,at_ps:r.at_ps,
   pre_ps,start_ps,history_ps,bandwidth_GHz,tau_ps,weight,
   injection_mA:r.limit_mA,dc_mA:r.dc_mA,meanMargin_mA:r.meanMargin_mA,
   rawDark_mA:r.returnDark_mA,rawLit_mA:r.return_mA,
   normalizedDark_mA:r.returnDark_mA/weight,normalizedLit_mA:r.return_mA/weight,
   paddedDark_mA:r.returnDark_mA+missing,paddedLit_mA:r.return_mA+missing,
   electron_mA:r.electron_mA};
}

function calculate(){
 const cases=read("cases38",532),raw=read("transients38",4368),seeds=read("seeds38",17472);
 const results={terminals39:[],window39:[],return39:[],shape39:[]};
 for(const target of read("teng-bias37",24)){
   const {gate_V,drain_V,peak_mA}=target;
   const selected=+(drain_V===.6&&(gate_V===0||gate_V===1));
   const id={gate_V,drain_V,selected,observed_mA:peak_mA};
   const subset=r=>sameBias(r,id);
   const runs=cases.filter(r=>r.name.startsWith("t_")&&subset(r));
   assert.equal(runs.length,4);
   assert.ok(runs.every(r=>!r.resistance_ohm&&!r.capacitance_fF));
   const bins=raw.filter(subset);
   results.terminals39.push({...id,...terminals(bins,timing(runs).dt)});
   // Use the largest generated population among runs to make the
   // exclusion conservative in the presence of rounding differences.
   const pairsMax=Math.max(...runs.map(r=>r.pairs));
   const curves=individualCurves(bins,seeds.filter(subset));
   for(const point of windows(target,bins,curves)){
     results.window39.push({...id,...point,...primaryBound(pairsMax,point.lower_fC)});
   }
   // The mean (seed -1) and each realization have their own time origin.
   for(const curve of [bins,...curves]){
     const kind=curve===bins?"mean":"seed",seed=curve===bins?-1:curve[0].seed;
     results.shape39.push({...id,kind,seed,...shape(curve,target.fast_ps)});
   }
 }
 for(const r of read("mechanisms38",48)){
   const runs=cases.filter(c=>c.name.startsWith("m_"+r.kind+"_")&&sameBias(c,r));
   assert.equal(runs.length,r.n);
   results.return39.push(returns(r,timing(runs)));
 }
 return results;
}

if(require.main===module){
 const tables=calculate(),requested=process.argv.slice(2);
 for(const name of requested)assert.ok(Object.hasOwn(tables,name),"Unknown table "+name);
 for(const [name,rows] of Object.entries(tables)){
   if(requested.length&&!requested.includes(name))continue;
   for(const row of rows)for(const value of Object.values(row)){
     assert.ok(typeof value==="string"||Number.isFinite(value),"Invalid "+name+" cell");
   }
   fs.writeFileSync(path.resolve(__dirname,"../data/"+name+".csv"),csv(rows)+"\n");
   console.log(name,rows.length);
 }
}
module.exports={heldBin,fitBounds,primaryBound,aperture,shape,returns,calculate};
