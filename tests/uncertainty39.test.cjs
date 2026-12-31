"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {diagnose,analyse,study,calibrationBounds}=require("../tools/uncertainty39.cjs");

const close=(a,b)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<1e-10,a+" vs "+b);
function traces(waves){
 return waves.map(w=>w.map((read_mA,j)=>({time_ps:20*j/(w.length-1),read_mA})));
}

test("A held-out spike cannot choose its own sample; ties choose the earliest bin",()=>{
 const data=traces([[1,4,50],[6,6,0],[6,6,0],[6,6,0]]);
 const {row,folds}=diagnose(data);
 assert.deepEqual(folds.map(r=>r.time_ps),[0,20,20,20]);
 assert.deepEqual(folds.map(r=>r.read_mA),[1,0,0,0]);
 assert.equal(row.loo_mA,.25);
 assert.equal(row.raw_mA,12.5);
 assert.equal(row.peakMean_mA,17);
 assert.equal(row.fixed_mA,5.5);
 assert.equal(row.lower_mA,4);
 assert.equal(row.upper_mA,50);
});

test("The exhaustive bootstrap carries full waves and the exact ordered multiplicities",()=>{
 const data=traces([[4,0],[4,0],[0,4],[0,4]]);
 const {row,bootPeaks}=diagnose(data);
 assert.equal(row.raw_ps,0);
 assert.equal(row.loo_mA,0);
 assert.equal(row.fixed_mA,2);
 assert.equal(row.fixedSD_mA,0);
 assert.equal(bootPeaks.length,256);
 // Four draws from two equiprobable wave types give Binomial(4,1/2).
 assert.deepEqual([2,3,4].map(y=>bootPeaks.filter(z=>z===y).length),[96,128,32]);
 assert.equal(row.bootBias_mA,.75);
 assert.equal(row.bootLow_mA,2);
 assert.equal(row.bootHigh_mA,4);
 assert.equal(row.bootLow_ps,0);
 assert.equal(row.bootHigh_ps,20);
});

test("Seed pairing across biases survives shuffled rows and cancels opposite fluctuations",()=>{
 const targets=[],seeds=[],average=[];
 // At successive biases the two currents for any fixed seed sum to 5.
 for(let j=0;j<2;j++){
   const bias={gate_V:0,drain_V:(j+1)/2};
   targets.push({...bias,selected:0,n:4,observed_mA:4,raw_mA:2.5,raw_ps:0,peakMean_mA:2.5});
   for(const time_ps of [0,20]){
     average.push({...bias,time_ps,read_mA:2.5});
     for(let seed=1;seed<=4;seed++)seeds.push({...bias,time_ps,seed,read_mA:j%2?5-seed:seed});
   }
 }
 const {summary}=analyse(targets,seeds.reverse(),average.reverse());
 assert.deepEqual(summary.pairedBootMAPE,{low:37.5,high:37.5});
 for(const r of seeds)if(r.drain_V===1&&r.seed===1)r.seed=9;
 assert.throws(()=>analyse(targets,seeds,average),/Different seed labels/);
});

test("Incomplete or corrupt seed time grids fail before resampling",()=>{
 const curves=traces([[4,0],[4,0],[0,4],[0,4]]);
 assert.throws(()=>diagnose(curves.slice(1)));
 curves[1][1].time_ps=21;
 assert.throws(()=>diagnose(curves),/Time grid/);
 curves[1][1].time_ps=20;
 curves[0][1].read_mA=NaN;
 assert.throws(()=>diagnose(curves));
});

test("A forced order reversal bounds even a nonlinear static detector correction",()=>{
 const pair=[{gate_V:0,drain_V:.2,observed_mA:1,lower_mA:2,upper_mA:2},
   {gate_V:1,drain_V:1,observed_mA:3,lower_mA:1,upper_mA:1}];
 const bounds=calibrationBounds(pair);
 assert.equal(bounds.conflicts,1);
 close(bounds.gainMaxFloor,100*5/7);
 close(bounds.gainMAPEfloor,100*5/12);
 close(bounds.monotoneMaxFloor,50);
 close(bounds.monotoneMAPEfloor,100/3);
 // Keeping the first model current fixed and enlarging the second
 // interval to 6 allows an exact match with a common gain of 1/2.
 pair[1].upper_mA=6;
 const open=calibrationBounds(pair);
 assert.equal(open.gainMAPEfloor,0);
 assert.equal(open.monotoneMAPEfloor,0);
 assert.equal(open.conflicts,0);
});

test("Published sensitivities are reproducible and bound every convex reweighting",()=>{
 const {rows,summary}=study();
 assert.deepEqual(rows,read("uncertainty39",24));
 assert.equal(summary.controls,22);
 assert.equal(summary.outside,20);
 assert.equal(summary.belowObservation,15);
 assert.equal(summary.aboveObservation,5);
 close(summary.rawMAPE,40.7886435232058);
 close(summary.meanPeakMAPE,41.3115069116971);
 close(summary.looMAPE,40.4523992519141);
 close(summary.minMAPEbound,39.245507201376306);
 close(summary.pairedBootMAPE.low,40.702315566733425);
 close(summary.pairedBootMAPE.high,41.33258245803011);
 const bounds=summary.calibration;
 assert.equal(bounds.conflicts,20);
 assert.deepEqual(bounds.witness,["0/0.2","1/1"]);
 close(bounds.gainMAPEfloor,39.136030306993256);
 close(bounds.gainMaxFloor,69.72481207749611);
 close(bounds.monotoneMAPEfloor,9.83827836569094);
 close(bounds.monotoneMaxFloor,35.15981735159817);
 for(const r of summary.ratios){
   assert.ok(r.lower<=r.raw&&r.raw<=r.upper);
   assert.ok(r.upper<r.observed);
 }
 for(const r of rows){
   assert.equal(r.nBoot,256);
   assert.equal(r.fixed_ps,10);
   assert.ok(r.loo_mA<=r.raw_mA+1e-12&&r.raw_mA<=r.peakMean_mA+1e-12);
   assert.ok(r.lower_mA<=r.bootLow_mA&&r.bootHigh_mA<=r.upper_mA);
   assert.ok(r.minErrorPct<=Math.abs(r.rawPct)+1e-12);
 }
});
