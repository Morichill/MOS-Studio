"use strict";
// Reanalyse the archived 45 ps source-current traces. Each unit of
// resampling is an entire seed, paired across all gate and drain biases.
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
const read=require("./study-table.cjs");
const {csv}=require("../src/experiment.js");
const {sample}=require("../src/scope.js");
const {mean,sd}=require("./stat38.cjs");

const indices=[0,1,2,3],fixed_ps=10;
// Keep all ordered draws, including the multinomial multiplicities.
// Sorting a draw makes summation and ties invariant to its permutation.
const draws=Array.from({length:4**4},(_,code)=>
  indices.map(j=>Math.floor(code/4**j)%4).sort((a,b)=>a-b));
const key=r=>r.gate_V+"/"+r.drain_V;
const near=(x,y)=>assert.ok(Number.isFinite(x)&&Number.isFinite(y)&&
  Math.abs(x-y)<=1e-10*Math.max(1,Math.abs(y)),"Inconsistent archive: "+x+" vs "+y);

// Inverse empirical CDF, without smoothing. With only four original
// seeds these are sensitivity diagnostics, not coverage guarantees.
function span(values){
 const sorted=[...values].sort((a,b)=>a-b);
 const q=p=>sorted[Math.ceil(p*sorted.length)-1];
 return {low:q(.025),high:q(.975)};
}

// Relax every reweighted peak to its enclosing interval [L,U]. This can
// only improve the best possible error. It gives a lower bound, not a fit.
function calibrationBounds(rows){
 assert.ok(rows.length&&rows.every(r=>r.lower_mA>0&&r.upper_mA>=r.lower_mA&&r.observed_mA>0));
 const limits=rows.map(({observed_mA:y,lower_mA:L,upper_mA:U})=>({L:L/y,U:U/y}));
 // For a shared positive gain g the relaxed MAPE is piecewise linear.
 // Its minimum occurs at one of the endpoints 1/U or 1/L.
 const gains=limits.flatMap(({L,U})=>[1/L,1/U]);
 const mape=g=>100*mean(limits.map(({L,U})=>Math.max(0,g*L-1,1-g*U)));
 const a=Math.max(...limits.map(r=>r.L)),b=Math.min(...limits.map(r=>r.U));
 const gainMaxFloor=100*Math.max(0,(a-b)/(a+b));

 // A common nondecreasing remapping of the peak cannot reverse a forced
 // order. If x >= y but the two targets are u < v, at least one relative
 // error must be >= (v-u)/(v+u), even if both predictions can coincide.
 let conflicts=0,monotoneMaxFloor=0,witness=null;
 for(const x of rows)for(const y of rows){
   if(x.lower_mA<y.upper_mA||x.observed_mA>=y.observed_mA)continue;
   conflicts++;
   const gap=100*(y.observed_mA-x.observed_mA)/(y.observed_mA+x.observed_mA);
   if(gap>monotoneMaxFloor){monotoneMaxFloor=gap;witness=[key(x),key(y)]}
 }
 // Integrate disagreements of the indicators 1{prediction > z} and
 // 1{observation > z}, with weights 1/observation. At any output threshold
 // z, positive predictions must lie above a single input cut. Ignore
 // ambiguous intervals that straddle the cut and let every z pick its own
 // cut. Both relaxations preserve a lower bound on absolute relative error.
 const levels=rows.map(r=>r.observed_mA).sort((a,b)=>a-b);
 const cuts=[-Infinity,...rows.flatMap(r=>[r.lower_mA,r.upper_mA])];
 let integral=0;
 for(let j=1;j<levels.length;j++){
   const z=levels[j-1];
   const cost=cut=>mean(rows.map(({observed_mA:y,lower_mA:L,upper_mA:U})=>
     (y>z?U<=cut:L>cut)?1/y:0));
   integral+=(levels[j]-z)*Math.min(...cuts.map(cost));
 }
 return {gainMAPEfloor:Math.min(...gains.map(mape)),gainMaxFloor,
   monotoneMAPEfloor:100*integral,monotoneMaxFloor,conflicts,witness};
}

function peak(waves,ids){
 let best=-Infinity,at=-1;
 for(let t=0;t<waves[0].length;t++){
   let total=0;
   for(const i of ids)total+=waves[i][t];
   if(total>best){best=total;at=t} // earliest maximum on the common time grid
 }
 return {at,value:best/ids.length};
}

function diagnose(traces){
 assert.equal(traces.length,4);
 const time=traces[0].map(r=>r.time_ps);
 assert.ok(time[0]<=fixed_ps&&time.at(-1)>=fixed_ps,"Missing 10 ps sample");
 for(const trace of traces){
   assert.equal(trace.length,time.length);
   for(const [j,r] of trace.entries()){
     assert.ok(Number.isFinite(r.read_mA)&&Number.isFinite(r.time_ps));
     assert.ok(r.time_ps===time[j]&&(!j||time[j]>time[j-1]),"Time grid mismatch");
   }
 }
 const waves=traces.map(rows=>rows.map(r=>r.read_mA));
 const raw=peak(waves,indices),peaks=indices.map(i=>peak(waves,[i]).value);
 const fixed=traces.map(t=>sample(t,fixed_ps));
 // Only training seeds enter the argmax. Folds share training data, so
 // the four held-out scores must not be used as independent replicates.
 const folds=indices.map(i=>{
   const {at}=peak(waves,indices.filter(j=>j!==i));
   return {time_ps:time[at],read_mA:waves[i][at]};
 });
 const loo=mean(folds.map(r=>r.read_mA)),times=folds.map(r=>r.time_ps);
 // For every convex reweighting, max_t min_i I_i(t) <= max_t sum_i
 // w_i I_i(t) <= max_i max_t I_i(t). These bounds refer to this archive.
 const lower=Math.max(...time.map((_,j)=>Math.min(...waves.map(w=>w[j]))));
 const upper=Math.max(...peaks);
 const boot=draws.map(ids=>peak(waves,ids));
 const bootPeaks=boot.map(v=>v.value),p=span(bootPeaks),t=span(boot.map(v=>time[v.at]));
 const row={n:traces.length,raw_mA:raw.value,raw_ps:time[raw.at],
   peakMean_mA:mean(peaks),peakBias_mA:mean(peaks)-raw.value,
   fixed_ps,fixed_mA:mean(fixed),fixedSD_mA:sd(fixed),
   loo_mA:loo,looGap_mA:raw.value-loo,looMin_ps:Math.min(...times),looMax_ps:Math.max(...times),
   nBoot:boot.length,bootBias_mA:mean(bootPeaks)-raw.value,
   bootLow_mA:p.low,bootHigh_mA:p.high,bootLow_ps:t.low,bootHigh_ps:t.high,
   lower_mA:lower,upper_mA:upper};
 return {row,folds,bootPeaks};
}

function analyse(targets,seeds,transients){
 const byBias=new Map();
 for(const target of targets){
   assert.ok(Number.isFinite(target.observed_mA)&&target.observed_mA>0);
   assert.ok(!byBias.has(key(target)),"Duplicate bias");
   byBias.set(key(target),{traces:new Map(),average:[]});
 }
 for(const r of seeds){
   const {traces}=byBias.get(key(r));
   assert.ok(Number.isSafeInteger(r.seed));
   if(!traces.has(r.seed))traces.set(r.seed,[]);
   traces.get(r.seed).push(r);
 }
 for(const r of transients)byBias.get(key(r)).average.push(r);
 const rows=[],errors=draws.map(()=>[]),timeOrder=(a,b)=>a.time_ps-b.time_ps;
 let labels;
 for(const target of targets){
   const {gate_V,drain_V,selected,observed_mA}=target;
   const {traces,average}=byBias.get(key(target));
   const ids=[...traces.keys()].sort((a,b)=>a-b);
   labels??=ids;
   assert.deepEqual(ids,labels,"Different seed labels across biases");
   const sorted=ids.map(id=>traces.get(id).sort(timeOrder));
   const {row,bootPeaks}=diagnose(sorted);
   assert.equal(row.n,target.n);
   assert.equal(average.length,sorted[0].length);
   for(const [j,r] of average.sort(timeOrder).entries()){
     assert.equal(r.time_ps,sorted[0][j].time_ps);
     near(r.read_mA,mean(sorted.map(t=>t[j].read_mA)));
   }
   for(const k of ["raw_mA","raw_ps","peakMean_mA"])near(row[k],target[k]);
   const pct=v=>100*(v/observed_mA-1);
   const minErrorPct=Math.max(0,pct(row.lower_mA),-pct(row.upper_mA));
   rows.push({gate_V,drain_V,selected,observed_mA,...row,rawPct:pct(row.raw_mA),
     peakMeanPct:pct(row.peakMean_mA),looPct:pct(row.loo_mA),minErrorPct});
   if(!selected)bootPeaks.forEach((v,i)=>errors[i].push(Math.abs(pct(v))));
 }
 // Preserve common random numbers: draw i uses the same four labels
 // for every bias. Never average separately sorted pointwise quantiles.
 const valid=rows.filter(r=>!r.selected);
 assert.ok(valid.length>0,"No control biases");
 const mape=field=>mean(valid.map(r=>Math.abs(r[field])));
 const bootMAPE=errors.map(mean);
 const summary={controls:valid.length,rawMAPE:mape("rawPct"),meanPeakMAPE:mape("peakMeanPct"),
   looMAPE:mape("looPct"),pairedBootMAPE:span(bootMAPE),minMAPEbound:mape("minErrorPct"),
   outside:valid.filter(r=>r.minErrorPct>0).length,
   belowObservation:valid.filter(r=>r.observed_mA>r.upper_mA).length,
   aboveObservation:valid.filter(r=>r.observed_mA<r.lower_mA).length};
 return {rows,summary};
}

function study(){
 const result=analyse(read("teng38",24),read("seeds38",17472),read("transients38",4368));
 for(const row of result.rows)assert.ok(Object.values(row).every(Number.isFinite));
 assert.equal(result.summary.controls,22);
 result.summary.calibration=calibrationBounds(result.rows.filter(r=>!r.selected));
 // A constant gain (even if different for each gate) cancels from this
 // high-drain contrast. The endpoints may use different convex weights.
 result.summary.ratios=[0,.4,.6,1].map(gate_V=>{
   const at=v=>result.rows.find(r=>r.gate_V===gate_V&&r.drain_V===v);
   const x=at(.6),y=at(1);
   assert.ok(x.lower_mA>0&&y.lower_mA>0);
   return {gate_V,observed:y.observed_mA/x.observed_mA,raw:y.raw_mA/x.raw_mA,
     lower:y.lower_mA/x.upper_mA,upper:y.upper_mA/x.lower_mA};
 });
 return result;
}
if(require.main===module){
 const {rows,summary}=study();
 fs.writeFileSync(path.resolve(__dirname,"../data/uncertainty39.csv"),csv(rows)+"\r\n");
 console.log(JSON.stringify(summary,null,2));
}
module.exports={diagnose,analyse,study,calibrationBounds};
