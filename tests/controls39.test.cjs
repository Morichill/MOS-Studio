"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {heldBin,fitBounds,primaryBound,aperture,shape,returns,calculate}=require("../tools/controls39.cjs");

function close(a,b,tol=1e-10){
 assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),a+" vs "+b);
}

test("A held bin reproduces the discrete 20 GHz filter, including the short last bin",()=>{
 let y=0;
 for(const [x,N] of [[-1.2,125],[3.3,125],[0,1],[.55,100]]){
   const b=heldBin(y,x,N,.002);
   let sum=0;
   for(let j=0;j<N;j++){
     y+=-Math.expm1(-.002*2*Math.PI*.020)*(x-y);
     sum+=y;
   }
   close(b.end,y);close(b.avg,sum/N);
 }
 assert.throws(()=>heldBin(1,1,1.5,.002));
});

test("The post-peak bound distinguishes one exponential from a missing slow time",()=>{
 const b={gate_V:0,peak_mA:2,fast_ps:10,slow_ns:null};
 const exact=20*(1-Math.exp(-3));
 const single=fitBounds(b,30);
 close(single.lower_fC,exact);close(single.upper_fC,exact);
 const unknown=fitBounds({...b,gate_V:1},30);
 close(unknown.lower_fC,exact);close(unknown.upper_fC,60);
 const dual=fitBounds({...b,gate_V:1,slow_ns:.1},30);
 close(dual.upper_fC,200*(1-Math.exp(-.3)));
 assert.throws(()=>fitBounds({...b,gate_V:1,slow_ns:.001},30));
});

test("One primary pair induces W_S(h) minus W_S(e) on integrating the negative source current",()=>{
 const PIC=require("../src/pic.js"),J=require("../src/junction.js");
 const p=J.settings(require("../examples/teng38.json").device);
 const g=PIC.grid(p),zero=new Float64Array(g.k);
 const field=PIC.poisson(p,g,{f:zero},zero),w=field.weights[0];
 const dark=field.update(zero)[0],left=0,right=(g.nx-1)*g.nz;
 for(const x of w)assert.ok(x>=-1e-12&&x<=1+1e-12);
 const weight=i=>i==="S"?1:i==="D"?0:w[i];
 function integral(e,h){
   // Inject a neutral pair, displace it and optionally let either sign
   // cross a contact. Use the actual metal charge from the Poisson solve.
   const mobile=new Float64Array(g.k);
   if(Number.isInteger(e))mobile[e]--;
   if(Number.isInteger(h))mobile[h]++;
   const crossing=Number(e==="S")-Number(h==="S");
   const measured=-(field.update(mobile)[0]-dark+crossing);
   close(measured,weight(h)-weight(e),1e-8);
   return measured;
 }
 close(integral(left,left),0);
 close(integral("D","S"),1);
 close(integral("S","D"),-1);
 close(integral("D",left),w[left],1e-8);
 const difference=integral(right,left)-integral(left,right);
 assert.ok(difference>1&&difference<=2);
});

test("Allow twice the primary charge for arbitrary windows and retain the conditional exclusions",()=>{
 const rows=read("window39",72);
 for(const r of rows){
   close(r.primary_fC,1.602176634e-4*r.pairsMax);
   close(r.directWindow_fC,2*r.primary_fC);
   close(r.lowerPerPrimary,r.lower_fC/r.primary_fC);
   assert.equal(r.excludesDirect,+(r.lowerPerPrimary>2));
   close(r.beyondDirect_fC,Math.max(0,r.lower_fC-2*r.primary_fC));
 }
 assert.equal(rows.filter(r=>!r.selected&&r.window_ps===30&&r.excludesDirect).length,16);
 assert.throws(()=>primaryBound(0,1));
});

test("The sliding aperture handles unequal spacing, interior extrema, boundaries and signed currents",()=>{
 const curve=points=>aperture(points.map(([time_ps,read_mA])=>({time_ps,read_mA})));
 // Endpoints at 2/3 and 5/3 have equal heights on this asymmetric triangle.
 const triangle=curve([[0,0],[1,1],[3,0]]);
 close(triangle(1),5/6);close(triangle(3),1.5);
 close(curve([[0,3],[1,1],[2,0]])(1),2);
 close(curve([[0,-2],[2,-1]])(1),-1.25);
 assert.throws(()=>triangle(3.1));
 assert.throws(()=>curve([[0,0],[0,1]]));
});

test("Adjacent windows find an interior margin maximum and preserve the sign under gain",()=>{
 const trace=values=>values.map((read_mA,i)=>({time_ps:i-1,read_mA}));
 const signal=[1,5,3.5,4,1],args=[1/Math.log(2),1,.375];
 const s=shape(trace(signal),...args);
 close(s.first_fC,4.25);close(s.second_fC,3.75);
 close(s.ratioLower,.5);close(s.minSecond_fC,3.6875);
 // On (0, 3/8) the derivative of Q2-0.5Q1 is 1.25-4.5*s.
 close(s.at_ps,5/18);close(s.maxMargin_fC,1.625+.5*1.25*(5/18));
 const amplified=shape(trace(signal.map(y=>3*y)),...args);
 close(amplified.ratioAtPeak,s.ratioAtPeak);
 close(amplified.at_ps,s.at_ps);close(amplified.maxMargin_fC,3*s.maxMargin_fC);
 close(shape(trace([4,2,1]),args[0],1,0).maxMargin_fC,0);
 assert.equal(shape(trace([4,1,.25]),args[0],1,0).below,1);
 assert.throws(()=>shape(trace(signal),args[0],1,1.01),/Incomplete/);
 assert.throws(()=>shape(trace([1,5,0,4,1]),...args),/Nonpositive/);
 assert.throws(()=>shape(trace([1,5,3,4,-10]),...args),/Nonpositive/);
});

test("Every full 13+13 ps window stays positive and misses the shape condition over ±3 ps",()=>{
 const rows=read("shape39",120),means=read("transients38",4368),individual=read("seeds38",17472);
 assert.equal(rows.filter(r=>!r.selected&&r.kind==="mean").length,22);
 assert.equal(rows.filter(r=>!r.selected&&r.kind==="seed").length,88);
 // Independent clipped segment quadrature, without a cumulative primitive.
 function integral(curve,start,end){
   let q=0;
   for(let i=1;i<curve.length;i++){
     const a=curve[i-1],b=curve[i];
     const lo=Math.max(start,a.time_ps),hi=Math.min(end,b.time_ps);
     if(hi<=lo)continue;
     const f=((lo+hi)/2-a.time_ps)/(b.time_ps-a.time_ps);
     q+=(hi-lo)*((1-f)*a.read_mA+f*b.read_mA);
   }
   return q;
 }
 for(const r of rows){
   const avg=r.kind==="mean",h=r.h_ps;
   const curve=(avg?means:individual).filter(p=>p.gate_V===r.gate_V&&p.drain_V===r.drain_V&&(avg||r.seed===p.seed));
   assert.equal(curve.length,182);assert.equal(avg,r.seed===-1);
   close(h,13);close(r.radius_ps,3);
   close(r.first_ps,curve[0].time_ps);close(r.last_ps,curve.at(-1).time_ps);
   close(r.startMin_ps,r.peak_ps-3);close(r.startMax_ps,r.peak_ps+3);
   assert.ok(r.first_ps<=r.startMin_ps&&r.startMax_ps+2*h<=r.last_ps);
   assert.ok(r.at_ps>=r.startMin_ps&&r.at_ps<=r.startMax_ps);
   assert.ok(r.minSignal_mA>0&&r.minFirst_fC>0&&r.minSecond_fC>0);
   close(r.ratioLower,Math.exp(-h/r.fast_ps));
   close(r.ratioAtPeak,r.second_fC/r.first_fC);
   for(const s of [r.at_ps,r.startMin_ps,r.peak_ps,r.startMax_ps]){
     const p=integral(curve,s,s+h),q=integral(curve,s+h,s+2*h);
     assert.ok(p>=r.minFirst_fC-1e-8&&q>=r.minSecond_fC-1e-8);
     const margin=q-r.ratioLower*p;
     assert.ok(margin<=r.maxMargin_fC+1e-8);
     if(s===r.at_ps)close(margin,r.maxMargin_fC);
     if(s===r.peak_ps){close(p,r.first_fC);close(q,r.second_fC)}
   }
   assert.equal(r.below,1);assert.ok(r.maxMargin_fC<0);
 }
});

test("A 20% shorter fast lifetime cannot reconcile the held-out waveforms with Eq. 1",()=>{
 const controls=read("shape39",120).filter(r=>!r.selected);
 for(const [kind,floorPct] of [["mean",23.36865],["seed",21.30149]]){
   const reductions=controls.filter(r=>r.kind===kind).map(r=>{
     // M(s) <= Mmax < 0 and 0 < Q1 <= h Ipeak imply
     // Q2/Q1 <= r + Mmax/(h Ipeak) for *all* allowed shifts.
     const upper=r.ratioLower+r.maxMargin_fC/(r.h_ps*r.peak_mA);
     assert.ok(upper>0&&upper<Math.exp(-r.h_ps/(.8*r.fast_ps)));
     const maxCompatible=-r.h_ps/Math.log(upper);
     return 100*(1-maxCompatible/r.fast_ps);
   });
   close(Math.min(...reductions),floorPct,1e-6);
 }
});

test("Normalizing a finite history and adding a common prehistory are distinct operations",()=>{
 const t=1000*Math.log(2)/(2*Math.PI*20);
 const result=returns({at_ps:t/2,returnDark_mA:4,return_mA:3,electron_mA:1,
   meanMargin_mA:8,limit_mA:10,dc_mA:2},{start_ps:0,pre_ps:t/2});
 close(result.weight,.5);
 close(result.normalizedDark_mA,8);close(result.normalizedLit_mA,6);
 close(result.paddedDark_mA,8);close(result.paddedLit_mA,7);
 close(result.paddedDark_mA-result.paddedLit_mA,result.electron_mA);
});

test("The archive can be rebuilt from saved tables alone",()=>{
 for(const [name,rows] of Object.entries(calculate())){
   const saved=read(name,rows.length);
   for(const [i,row] of rows.entries()){
     assert.deepEqual(Object.keys(saved[i]),Object.keys(row));
     for(const [key,value] of Object.entries(row)){
       if(typeof value==="number")close(value,saved[i][key]);
       else assert.equal(value,saved[i][key]);
     }
   }
 }
});

test("Compare both signed terminal currents under the same binning and audit the residual",()=>{
 const rows=read("terminals39",24),controls=rows.filter(r=>!r.selected);
 assert.equal(controls.length,22);
 for(const r of rows){
   close(r.drainAtSource_mA-r.heldSource_mA+r.gateAtSource_mA+r.backAtSource_mA,0,1e-8);
   close(r.sourcePeakError_mA,r.heldSource_mA-r.archivedSource_mA);
   assert.ok(r.maxKcl_mA<1e-8&&r.maxFilteredKcl_mA<1e-8);
   assert.ok(Math.abs(r.drainMinusSourcePeak_mA)<=r.maxTerminalDifference_mA+1e-10);
   assert.ok(Math.abs(r.sourcePeakError_mA)<=r.sourceMaxError_mA+1e-10);
   assert.ok(r.sourceRmsError_mA>0&&r.sourceRmsError_mA<=r.sourceMaxError_mA);
 }
 const score=k=>100*controls.reduce((s,r)=>s+Math.abs(r[k]/r.observed_mA-1),0)/controls.length;
 close(score("archivedSource_mA"),40.78864352,1e-8);
 assert.ok(Math.abs(score("heldSource_mA")-score("heldDrain_mA"))<.2);
});

test("All four independently aligned realizations miss the 30 ps lower bound in 17 controls",()=>{
 const rows=read("window39",72),prior=read("bounds38",72);
 const same=(a,b)=>a.gate_V===b.gate_V&&a.drain_V===b.drain_V&&a.window_ps===b.window_ps;
 for(const r of rows){
   const old=prior.find(v=>same(v,r));
   close(r.lower_fC,old.lower_fC);close(r.maxMean_fC,old.max_fC);
   if(r.gate_V===0)close(r.upper_fC,r.lower_fC);
   else close(r.upper_fC,old.upper_fC);
   assert.ok(r.maxMean_fC<=r.meanMax_fC+1e-8&&r.meanMax_fC<=r.bestSeed_fC+1e-8);
   assert.equal(r.bestSeedPct<100,r.below===4);
   close(r.upperMeanMaxPct,100*(r.meanMax_fC+r.half95_fC)/r.lower_fC);
 }
 const short=rows.filter(r=>r.window_ps===30);
 assert.equal(short.filter(r=>r.model==="single").length,6);
 assert.equal(short.filter(r=>r.model==="slowUnknown").length,2);
 assert.equal(short.filter(r=>r.model==="twoTimes").length,16);
 for(const key of ["maxMeanPct","bestSeedPct","upperMeanMaxPct"])
   assert.equal(short.filter(r=>!r.selected&&r[key]<100).length,17);
});

test("The return monitor includes 4 ps of relaxation before the acquisition starts",()=>{
 const rows=read("return39",48),samples=read("partition38");
 for(const r of rows){
   const point=samples.find(p=>p.kind===r.kind&&p.gate_V===r.gate_V&&p.drain_V===r.drain_V&&p.end_ps===r.at_ps);
   close(r.rawLit_mA,point.return_mA);close(r.electron_mA,point.electron_mA);
   close(r.pre_ps,4);close(r.start_ps,-.45);close(r.history_ps,r.at_ps+4.45);
   close(r.weight,1-Math.exp(-2*Math.PI*.020*r.history_ps));
   close(r.normalizedDark_mA*r.weight,r.rawDark_mA);
   close(r.normalizedLit_mA*r.weight,r.rawLit_mA);
   close(r.paddedDark_mA-r.paddedLit_mA,r.electron_mA);
   close(r.paddedDark_mA-r.rawDark_mA,(1-r.weight)*(r.injection_mA-r.dc_mA));
 }
});
