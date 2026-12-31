"use strict";
const test=require("node:test");
const A=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const D=require("../src/decay.js");
const {fieller}=require("../tools/estimate39.cjs");
const primary=require("../examples/decay39.json");
const near=(actual,expected,tol=1e-10)=>A.ok(Math.abs(actual-expected)<tol,actual+" vs "+expected);
const config={...primary,peak_mA:3,fast_ps:40,slow_ns:200,baseline_uA:-3};
function sample(t){
 // Integrate an independent three-exponential signal in pC.
 const q=(a,tau)=>a*tau*.001*(1-Math.exp(-t/tau));
 return {time_ps:t,charge_pC:7+q(1.7,40)+q(.8,2e5)+q(.5,2000)-3e-6*t};
}
const example=Array.from({length:100},(_,i)=>sample((i+1)*100));

test("charge fitting recovers all three amplitudes, time and the future integral",()=>{
 const d=D.evaluate(config,example),[fixed,free]=d.metrics;
 A.equal(d.profile.length,201);
 A.equal(d.trace.length,198);
 near(free.fast_mA,1.7);near(free.slow_mA,.8);near(free.extra_mA,.5);
 near(free.extra_ps,2000);near(free.residual_pC,0);near(free.testRMSE_mA,0);
 A.ok(fixed.testRMSE_mA>.01);
 near(free.predicted_pC,sample(1e4).charge_pC-sample(3000).charge_pC+.021);
});

test("future samples cannot select the extra relaxation time or weights",()=>{
 const a=D.evaluate(config,example);
 const b=D.evaluate(config,example.map(r=>r.time_ps<=3000?r:{...r,charge_pC:r.charge_pC+1}));
 A.deepEqual(a.profile,b.profile);
 for(let j=0;j<2;j++){
   const x=a.metrics[j],y=b.metrics[j];
   for(const k of ["fast_mA","slow_mA","extra_mA","extra_ps","trainRMSE_mA","predicted_pC"])A.equal(x[k],y[k]);
   near(y.observed_pC-x.observed_pC,1);
 }
 A.throws(()=>D.evaluate(config,example.filter(r=>r.time_ps!==3000)),/3000/);
});

test("simplex projection covers degenerate, single and edge minima",()=>{
 const s=D.project([.5,.5],[[0,0],[1,1],[1,1]]);
 near(s.loss,0);near(s.weights.reduce((a,b)=>a+b),1);
 A.deepEqual(D.project([8],[[1],[2]]).weights,[0,1]);
 A.deepEqual(D.project([8],[[2]]),{weights:[1],loss:36});
 const base=D.evaluate({...config,slow_ns:null},example).metrics[0];
 A.equal(base.extra_ps,null);A.equal(base.fast_mA,3);A.equal(base.slow_mA,0);
});

test("charge input rejects duplicates, invalid grids, missing limits and malformed numbers",()=>{
 A.deepEqual(D.parse("\ufefftime_ps,charge_pC\r\n0,-2e-6\n"),[{time_ps:0,charge_pC:-2e-6}]);
 for(const text of ["time_ps,charge_pC\n0,","wrong\n0,1","time_ps,charge_pC\n1,0x1"])A.throws(()=>D.parse(text));
 for(const opt of [{peak_mA:0},{grid:1e6},{min_ps:1},{slow_ns:4},{split_ps:3001},{origin_ps:200},{extra:true},{bin_ps:0}]){
   A.throws(()=>D.evaluate({...config,...opt},example));
 }
 for(const rows of [[example[0],...example],example.slice(1),[...example].reverse(),[...example,{time_ps:11000,charge_pC:Infinity}]]){
   A.throws(()=>D.evaluate(config,rows));
 }
});

test("Teng Fig. 2 held-out open-gate windows penalise the extra exponent",()=>{
 const text=fs.readFileSync(path.join(__dirname,"../examples/decay39.csv"),"utf8");
 const d=D.evaluate(primary,D.parse(text));
 const [fixed,extended]=d.metrics;
 near(fixed.observed_pC,2.19864,1e-5);
 near(fixed.testRMSE_mA,.06416,1e-5);
 near(extended.testRMSE_mA,.07142,1e-5);
 A.ok(extended.trainRMSE_mA<fixed.trainRMSE_mA);
 A.ok(extended.testRMSE_mA>fixed.testRMSE_mA);
});

test("paired ratio interval preserves common noise, rejects a weak denominator",()=>{
 const x=[1,2,3,4,5,6,7,8,9,10,11,12];
 const v=fieller(x,x.map(t=>t*1.03));
 near(v.low,1.03);near(v.high,1.03);A.equal(v.passes,1);
 A.equal(fieller(x,x.map(t=>t*1.06)).passes,0);
 const missing=fieller([-1,1,-1,1],[1,1,1,1]);
 A.equal(missing.bounded,0);A.equal(missing.low,null);A.equal(missing.passes,0);
 A.throws(()=>fieller(x,x.slice(1)));
 A.throws(()=>fieller(x,[NaN,...x.slice(1)]));
});
