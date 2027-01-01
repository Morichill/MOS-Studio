"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const X=require("../src/compare.js");
const M=require("../tools/matched42.cjs");
const read=require("../tools/study-table.cjs");
const rows=read("matched42",12);
function near(a,b,relative=1e-10,absolute=0){
  assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=absolute+relative*Math.abs(b),a+" vs "+b);
}

test("matched42: integrate cell averages over partial end cells in cm",()=>{
  const grid={faces:[0,7.8,8.2,10],dx:[7.8,.4,1.8]},values=[1,10,3];
  near(M.integrate(grid,values,7.5,8.5),(.3+4+.9)*1e-4);
  near(M.integrate(grid,values,0,10),(7.8+4+5.4)*1e-4);
  assert.throws(()=>M.integrate(grid,values,8,7));
  assert.throws(()=>M.integrate(grid,values,0,11));
  assert.throws(()=>M.integrate(grid,[1],7,8));
});

test("matched42: independent fluence and loss closure for three different normalizations",()=>{
  const jobs=M.plan();
  assert.deepEqual(jobs.map(j=>j.match),["layerNRT_cm2","layerIon_Jcm2","totalNRT_cm2"]);
  assert.equal(new Set(jobs.map(j=>j.proton_cm2)).size,3);
  for(const job of jobs){
    const {g,e,p,parameters:c}=X.setup({proton_cm2:job.proton_cm2});
    assert.ok(g.faces.includes(7.5)&&g.faces.includes(8.5));
    near(g.faces.at(-1),351);
    const group=rows.filter(r=>r.match===job.match);
    assert.deepEqual(group.map(r=>r.state),["electron","eLaser","proton","pLaser"]);
    for(const r of group){
      for(const v of Object.values(r))assert.ok(typeof v==="string"||Number.isFinite(v));
      const beam=r.kind==="electron"?e:p;
      near(r.energy_MeV,c[r.kind+"_MeV"]);
      near(r.fluence_cm2,c[r.kind+"_cm2"]);
      near(r.current_Acm2,100);near(r.survival,.001);near(r.mobile,.1);near(r.hydrogen_cm3,5e17);
      // These faces coincide with the target limits. Sum the full enclosed
      // cells without reusing the fractional-overlap implementation.
      const sum=v=>v.reduce((z,x,i)=>g.x[i]>7.5&&g.x[i]<8.5?z+x*g.dx[i]*1e-4:z,0);
      near(r.layerNRT_cm2,sum(beam.vacancies));
      near(r.layerIon_Jcm2,sum(beam.pairs)*3.65*1.602176634e-19);
      near(r.layerImplant_cm2,sum(beam.implanted));
      near(r.layerDeposit_Jcm2,sum(beam.dose));
      assert.ok(r.layerDeposit_Jcm2>=r.layerIon_Jcm2);
      near(r.totalNRT_cm2,beam.summary.vacanciesPerParticle*r.fluence_cm2);
      near(r.totalIon_Jcm2,beam.summary.ion_MeV*1.602176634e-13*r.fluence_cm2);
      near(r.reference,job.reference);near(r[job.match],job.reference);
      assert.ok(Math.abs(r.mismatch)<1e-10);
    }
  }
});

test("matched42: matched controls, original n,p, and voltage sign",()=>{
  const metrics=read("compare42-metrics",7);
  const micro=read("compare42-micro",7);
  for(const r of rows){
    assert.equal(r.control,r.state.endsWith("Laser")?"laser":"dark");
    const control=metrics.find(m=>m.state===r.control);
    const ref=micro.find(m=>m.state===r.control);
    near(r.control_mV,control.delta_mV,1e-6);
    near(r.extra_mV,r.delta_mV-r.control_mV,1e-9,1e-12);
    near(r.Vce_V,control.Vce_V+1e-3*r.extra_mV,1e-8);
    near(r.extraRemoved_pp,r.removed_pct-control.removed_pct,1e-6,1e-8);
    for(const suffix of ["N","P"]){
      near(r["controlPpm"+suffix],control["ppm"+suffix],1e-6);
      const diff=r["ppm"+suffix]-r["controlPpm"+suffix];
      near(r["extraPpm"+suffix],diff);
      near(r["relativePpm"+suffix],diff/(1+r["controlPpm"+suffix]*1e-6),1e-6,1e-9);
      near(r["deltaFixed"+suffix],r["relativePpm"+suffix]*ref["mu"+suffix]*1e-6,1e-6,1e-12);
    }
    if(r.kind==="electron"){
      const base=metrics.find(m=>m.state===r.state);
      for(const key of ["ppmN","ppmP","Vce_V","delta_mV","targetCount","removed_pct"])near(r[key],base[key],1e-6);
    }
  }
});
