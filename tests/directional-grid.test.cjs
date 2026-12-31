"use strict";
const A=require("node:assert/strict"),test=require("node:test");
const read=require("../tools/study-table.cjs");
const D=require("../tools/directional39.cjs");
const {cases,seeds}=require("../tools/cases38.cjs");
const {settings}=require("../src/emc.js");
const rows=(k,count)=>read("directional/"+k,count);
const near=(x,y,tol=1e-8)=>A.ok(Math.abs(x-y)<tol,x+" differs from "+y);

test("exact donor inventory agrees with independent numerical integration, including the central cell",()=>{
 function sample(x0,x1,b,a){
   const count=16384,h=(x1-x0)/count;
   let y=0;
   for(let i=0;i<count;i++)y+=.5*(1+Math.tanh((x0+(i+.5)*h-b)/a));
   return y*h;
 }
 for(const [lo,hi,b,a] of [[0,87.5,22.5,4],[0,22.5,22.5,4],[-60,0,-24,4],[-5,5,0,.001]]){
   near(D.integral(lo,hi,b,a),sample(lo,hi,b,a),1e-7);
 }
 const members=rows("members",16);
 for(const r of rows("grids",4)){
    const row=members.find(t=>t.kind===r.kind);
    const cfg=settings(cases[row.name]);
    const v=D.inventory(r.kind,cfg);
    near(v.exact,r.exact,1e-6);near(v.underExact,r.underExact,1e-6);
    near(v.midDC_mA,row.dd_mA,1e-7);near(v.volumeDC_mA,r.volumeDC_mA,1e-7);
    near(v.underPct,r.underPct);near(v.totalPct,r.totalPct);
    A.ok(Math.abs(v.totalPct)<1&&Math.abs(v.underPct)>3);
 }
});
test("directional grid contrast compares all four geometries for every seed",()=>{
 const data=rows("members",16),ref=read("members39",72).concat(read("axesMembers39",8));
 for(const seed of seeds.slice(0,4)){
   const t=data.filter(r=>r.seed===seed);
   A.deepEqual(t.map(r=>r.nx+"x"+r.nz).sort(),["22x14","22x20","35x14","35x20"]);
   for(const r of t){
     const cfg=settings(cases[r.name]);
     A.equal(r.seed,cfg.emc.seed);A.equal(cfg.emc.integrator,"split");
     A.equal(cfg.emc.dt_fs,1);A.equal(cfg.emc.weight,6);
     A.equal(r.upper,0);A.equal(r.end_ps,19.8);A.ok(r.kcl_mA<1e-6&&r.kinetic_eV<1e-3);
     if(["base","both"].includes(r.kind)){
       const prior=ref.find(v=>v.name===r.name);
       for(const k of ["peak_mA","charge_fC","source_fC","dark_mA","holes"])near(r[k],prior[k]);
     }
   }
 }
 const {intervals,summary}=D.evaluate(data);
 A.deepEqual(intervals,rows("intervals",20));A.deepEqual(summary,rows("summary",5));
 for(const r of summary)near(r.x+r.z,r.net);
 A.throws(()=>D.evaluate(data.slice(1)));
});
test("mean transients recover the final current integral and excess holes",()=>{
 const members=rows("members",16),time=rows("evolution",324);
 for(const kind of ["base","length","depth","both"]){
   const curve=time.filter(t=>t.kind===kind);
   const mean=key=>members.filter(r=>r.kind===kind).reduce((s,r)=>s+r[key]/4,0);
   A.equal(curve.length,81);
   for(let i=0;i<81;i++)near(curve[i].end_ps,(i+1)*.25-.45);
   near(curve.at(-1).deltaH,mean("holes"));
   near(curve.at(-1).read_fC,mean("charge_fC"));
   near(curve.at(-1).pairs,mean("pairs"),1e-5);
   near(curve.reduce((s,t)=>s+.25*t.read_mA,0),mean("charge_fC"),1e-6);
 }
});
