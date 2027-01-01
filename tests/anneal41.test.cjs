"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {analyze,coordinate,resistance,twoLayers,hydrogenReach}=require("../tools/anneal41.cjs");
const source=read("anneal41",70),results=read("annealChecks41",147);

function close(a,b,rtol=3e-12){
 assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=rtol*Math.max(1e-30,Math.abs(b)),a+" vs "+b);
}
function pick(rows,id,obs,point="main"){
 const r=rows.find(t=>t.caseId===id&&t.observable===obs&&t.point===point);
 assert.ok(r,[id,obs,point].join("/"));
 return r;
}
function result(id,metric,obs,point="main",rows=results){
 return pick(rows.filter(t=>t.metric===metric),id,obs,point);
}

test("Ten primary sources rebuild all ratios and bounds without a solver or network",()=>{
 const rebuilt=analyze();
 assert.equal(new Set(source.map(r=>r.DOI)).size,10);
 assert.equal(rebuilt.length,results.length);
 const seen=new Set();
 for(const [i,r] of rebuilt.entries()){
   const key=[r.caseId,r.observable,r.point,r.metric].join("/");
   assert.ok(!seen.has(key),key);seen.add(key);
   assert.deepEqual(Object.keys(r),Object.keys(results[i]));
   for(const [k,v] of Object.entries(r)){
     if(typeof v==="number")close(v,results[i][k]);
     else assert.equal(v,results[i][k]);
   }
 }
 for(const s of source){
   const ratio=result(s.caseId,"ratio",s.observable,s.point);
   close(ratio.value,s.processed/s.control,s.scale ? .001 : 1e-12);
   assert.equal(ratio.relation,s.relation);
   if(s.scale)assert.ok(ratio.lo<ratio.value&&ratio.hi>ratio.value);
   else assert.equal(ratio.lo,null);
 }
 assert.equal(source.filter(r=>r.depth_um!==null).length,11);
 assert.ok(source.every(r=>r.depth_um===null||r.observable==="nCV"));
});

test("The 6 um profile is a lower bound on dopant activation, never a Hall observation",()=>{
 const bounds=results.filter(r=>r.relation==="at_least");
 assert.deepEqual(bounds.map(r=>r.caseId),["liuMix","liuIR"]);
 for(const r of bounds){
   assert.equal(r.value,12);assert.equal(r.observable,"extent");assert.equal(r.hi,null);
 }
 close(result("kudoP","ratio","activation").value,82/48);
 close(result("kudoOverlap","ratio","activation").value,1);
 close(result("kudoOverlap","ratio","extent").value,1.9/1.8);
});

test("Logarithmic axes, concentration change and series resistance at fixed mobility",()=>{
 close(coordinate("cv",397),Math.sqrt(5*7)*1e13);
 close(coordinate("mos",457.5),Math.sqrt(1e5));
 const cv=result("cv80","ratio","nCV");
 close(cv.value,Math.exp(Math.log(7/5)*(643-613.5)/430));
 assert.ok(cv.lo>1.015&&cv.hi<1.032);
 assert.ok(result("cv40","ratio","nCV").hi<.92);
 for(const step of [.5,1]){
   const complete=result("cv4to9","resistanceRatioStep"+step+"um","nCV");
   const deep=result("cv6to9","resistanceRatioStep"+step+"um","nCV");
   assert.ok(complete.lo<1&&complete.hi>1);
   assert.ok(deep.lo>.96&&deep.hi<.99);
   for(const [start,expected] of [[4,complete],[6,deep]]){
     const nodes=source.filter(r=>r.depth_um>=start&&r.depth_um%step===0);
     const integral=k=>nodes.reduce((sum,r,i)=>sum+(i&&i<nodes.length-1?2:1)/r[k],0);
     close(expected.value,integral("processed")/integral("control"),1e-4);
   }
 }
 // Analytic control, conductivity triples on a non-uniform mesh.
 const grid=[1,2.1,4,8].map(x=>({depth_um:x,a:{v:x,lo:x,hi:x},b:{v:3*x,lo:3*x,hi:3*x}}));
 close(resistance(grid).v,1/3);
 assert.throws(()=>resistance([]));assert.throws(()=>resistance(grid.reverse()));
});

test("At fixed background the calibration constrains all nonnegative combinations of defects",()=>{
 const exact=analyze(source,0);
 const m=(id,field,obs="muHallN")=>result(id,field,obs,"main",exact);
 const anchor="sos15p2",d0=m(anchor,"inverseDrop").value;
 close(m(anchor,"ratio").value,(967-389.5)/(967-671));
 const drop=(id,obs)=>1-m(id,"ratio",obs).value;
 const envelope=m(anchor,"initialFraction");
 close(envelope.lo,d0/drop(anchor,"sf"));
 close(envelope.hi,d0/drop(anchor,"ep"));
 for(const r of exact.filter(t=>t.metric==="predictedInverseDrop")){
   assert.notEqual(r.caseId,anchor);assert.notEqual(r.caseId,"sos15p4");
   for(const x of [0,.01,.25,.5,.75,.99,1]){
     const a=x*envelope.lo,b=(1-x)*envelope.hi;
     assert.ok(1-a-b>=0);
     close(a*drop(anchor,"sf")+b*drop(anchor,"ep"),d0);
     const d=a*drop(r.caseId,"sf")+b*drop(r.caseId,"ep");
     assert.ok(r.lo<=d+1e-14&&r.hi>=d-1e-14);
   }
 }
});

test("Withheld points bound a density-only explanation without averaging separate markers",()=>{
 for(const [px,n] of [[5,5],[10,4]]){
   const rows=analyze(source,px),gaps=rows.filter(t=>t.metric==="inverseGap");
   assert.equal(gaps.length,9);
   assert.equal(gaps.filter(t=>t.value!==0).length,n);
   for(const r of gaps){
     const obs=result(r.caseId,"inverseDrop",r.observable,r.point,rows);
     const model=result(r.caseId,"predictedInverseDrop",r.observable,r.point,rows);
     if(r.value===0)assert.ok(obs.lo<=model.hi&&obs.hi>=model.lo);
     else assert.ok(obs.hi<model.lo||obs.lo>model.hi);
   }
 }
 assert.ok(result("sos15p5","inverseGap","muHallN","second").value<-.2);
 assert.ok(result("mosA","ratio","muFE").lo>1.25);
 const high=result("mosE","ratio","muFE");
 assert.ok(high.lo<1&&high.hi>1);
});

test("Reweighting fixed local mobilities reproduces both sheet resistance and Hall observations",()=>{
 for(const id of ["earles4","earles5","earles6"]){
   const mu=pick(source,id,"muHallP"),rs=pick(source,id,"Rs");
   for(const [k,s] of [["control","0"],["processed","1"]]){
     const a=result(id,"twoLayersSlow"+s,"muHallP").value,b=result(id,"twoLayersFast"+s,"muHallP").value;
     assert.ok(a>0&&b>0&&a+b<1e15);
     const G=1.602176634e-19*(25*a+70*b)/.9;
     close(1/G,rs[k]);close((25**2*a+70**2*b)/(25*a+70*b),mu[k]);
   }
 }
 assert.equal(twoLayers(25,1).fast_cm2,0);
 assert.equal(twoLayers(70,1).slow_cm2,0);
 assert.throws(()=>twoLayers(20,1));assert.throws(()=>twoLayers(70,0));
 assert.throws(()=>twoLayers(55,1,55,55));assert.throws(()=>twoLayers(55,1,25,70,NaN));
});

test("Conductivity, effective Hall mobility, lifetime and diffusion length remain distinct",()=>{
 assert.ok(result("epi","ratio","muHallN").hi<.63);
 const g=result("epi","conductivityRatio","muHallN").value;
 close(g,result("epi","ratio","muHallN").value*result("epi","ratio","nActive").value);
 assert.ok(g>1.65&&g<1.68);
 const f=result("fz","effectiveMediumFraction","muHallN").value;
 close((1+3*f)/(1-6*f),4500/1400);
 close(result("song","DtauRatio","Leff").value,(746/459)**2);
 for(const i of [0,1])assert.ok(Math.abs(result("song","etaResidual"+i,"eta").value)<.02);
 for(const id of ["H1","H2"]){
   const t=result("coh",id+"LowInjection","sigmaP").value;
   assert.ok(t>1.49&&t<1.87);
 }
 close(result("lifed","inverseLifetimeDrop","tau").value,1e6*32/(85*117));
 assert.ok(results.filter(r=>r.metric==="inverseDrop").every(r=>r.observable.startsWith("muHall")));
});

test("A shallow sheet cannot explain a signal at 8 um by free H diffusion on this schedule",()=>{
 const steps=[325,350,375,383],budget=hydrogenReach(steps);
 const variance=steps.reduce((s,t)=>s+2e8*900*.005*Math.exp(-.8/(8.617333262145e-5*t)),0);
 close(budget.rms_um**2,variance);
 close(budget.diffusivityFactor,7.8**2/variance);
 close(hydrogenReach(steps,3600).rms_um,2*budget.rms_um);
 assert.ok(budget.log10FractionUpper< -290&&budget.log10FractionUpper> -291);
 const z=7.8/budget.rms_um;
 // Independent quadratic-exponential tail bound.
 assert.ok(budget.log10FractionUpper < -(z**2)/(2*Math.LN10));
 assert.throws(()=>hydrogenReach([]));assert.throws(()=>hydrogenReach([325,0]));
 assert.throws(()=>hydrogenReach(steps,-1));assert.throws(()=>hydrogenReach(steps,900,0));
});

test("Malformed or ambiguous inputs fail closed",()=>{
 const mutate=(id,fields)=>source.map(r=>r.caseId===id?{...r,...fields}:r);
 assert.throws(()=>analyze([...source,source[0]]),/Duplicate/);
 assert.throws(()=>analyze(source.filter(r=>r.caseId!=="cv80")),/profile/);
 assert.throws(()=>analyze(source.filter(r=>r.caseId!=="sos15p2")),/Missing/);
 assert.throws(()=>analyze(mutate("epi",{processed:NaN})));
 assert.throws(()=>analyze(mutate("cv80",{scale:"mos"})),/axis/);
 assert.throws(()=>analyze(mutate("cv80",{y1_px:600})),/digitized/);
 assert.throws(()=>analyze(mutate("epi",{depth_um:8})),/depth/);
 assert.throws(()=>analyze(mutate("epi",{relation:"at_least"})),/comparison/);
 assert.throws(()=>analyze(source,-1));assert.throws(()=>analyze(source,Infinity));
});
