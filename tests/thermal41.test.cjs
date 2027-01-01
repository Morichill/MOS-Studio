"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const read=require("../tools/study-table.cjs"),H=require("../src/heating41.js");
test("the 8 um slice contains far below one expected thermal conversion in the pulse control",()=>{
 const {estimate}=require("../tools/counts41.cjs"),a=estimate("pulse41");
 A.ok(a.product>.03&&a.product<.05&&a.independentPoisson<a.bound);
 A.ok(estimate("pulse41",1,2).product>30);
 near(estimate("pulse41",1,16).product,estimate("pulse41",1,8).product+estimate("pulse41",8,16).product,1e-10);
 A.throws(()=>estimate("pulse41",8,1));
});
const map=a=>Object.fromEntries(a.map(r=>[r.name,r]));
const near=(x,y,r)=>A.ok(Math.abs(x-y)<=r*Math.abs(y),x+" vs "+y);
test("published laser budget and heating location, including a rejected melt",()=>{
 const a=map(read("optics41",12));
 for(const r of Object.values(a)){
   if(r.status==="MELT_LIMIT"){A.equal(r.peak_K,null);continue}
   A.ok(r.peak_K>=r.target_K&&r.target_K>=300);
   A.ok(r.optical<1e-8&&r.thermal<1e-8&&r.carriers<1e-8);
   near(r.absorbed_nJ+r.transmitted_nJ+r.reflected_nJ,r.energy_nJ,1e-8);
   near(r.one_nJ+r.two_nJ+r.fca_nJ,r.absorbed_nJ,1e-8);
 }
 A.equal(a.thermal.status,"MELT_LIMIT");
 A.ok(a.standard.peak_um<.01&&a.ir.peak_um>5);
 A.ok(a.hot6.peak_K>a.cold6.peak_K&&a.hot6.target_K<a.cold6.target_K);
 A.ok(a.fca4.fca_nJ>0&&a.ir.target_pct<1e-22);
});
test("radial discretization dominates the resolved 808 nm thermal dose",()=>{
 const {standard:s,r,z,t,fine}=map(read("optics41"));
 const d=x=>Math.abs(x.target_pct/s.target_pct-1);
 A.ok(d(r)>d(t)&&d(t)>d(z)&&d(r)>.05);
 near(s.target_K,fine.target_K,.005);
 near(s.target_pct,fine.target_pct,.10);
});
test("melt bracket separates numerical tolerance from time-step sensitivity",()=>{
 const rows=read("melting41",7);
 for(const r of rows){
   A.ok(r.lo_mJcm2<r.hi_mJcm2&&r.hi_mJcm2-r.lo_mJcm2<.6);
   A.ok(r.Tmax_K<1685&&r.Tmax_K>1660);
 }
 A.ok(rows[0].lo_mJcm2>rows[1].hi_mJcm2);
 A.ok(rows.at(-1).lo_mJcm2>rows.at(-2).hi_mJcm2);
 A.ok(rows.at(-1).lo_mJcm2>rows.at(-1).observedHi);
});
test("finite oxygen and competing formation maintain the local vacancy inventory",()=>{
 for(const shots of [1,11,512,1001,1e6]){
   const A0=2e14,O=2e17,add=1e8,[A1,B]=H.local(A0,O,2e-22,add,shots);
   near(A1+B,A0+shots*add,1e-12);A.ok(B>=0&&B<=O&&A1>=0);
 }
});
test("device sensitivity controls keep the carrier and scattering mechanisms distinct",()=>{
 const v=map(read("electric41",19));
 near(v.standard.delta_mV,v.fine.delta_mV,.002);
 near(v.standard.deltaFixedN_pct,v.lookup.deltaFixedN_pct,1e-6);
 A.equal(v.noScatter.deltaFixedN_pct,0);
 A.ok(Math.abs(v.noScatter.delta_mV/v.standard.delta_mV)>.99);
 A.ok(v.noCapture.delta_mV<0&&v.chargeOnly.delta_mV<0);
 A.ok(v.H.tau1>0&&v.standard.tau1>v.standard.tau0);
});
test("measured and modelled series preserve VO uncertainty and the no-H control",()=>{
 const errs=read("voResiduals41",16);
 for(const [a,b] of [[0,2],[1,3]]){
   A.ok(errs[b].rmseVO>errs[a].rmseVO*4);
   A.ok(errs[a].rmseVO>.045);
 }
 const t=read("voProfiles41",36);
 A.ok(t.every(a=>a.VOH_DLTS_cm3>0&&a.VOH_model_cm3>0));
});
