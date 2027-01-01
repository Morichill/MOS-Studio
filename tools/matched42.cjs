"use strict";
// node tools/matched42.cjs. Three independent paired runs, serial on CPU.
// Match primary displacements before applying survival, or the energy lost
// to electronic excitation. dose includes nuclear loss and is not that energy.
const X=require("../src/compare.js");
const {csv}=require("../src/experiment.js");
const fs=require("node:fs"),path=require("node:path");
const pair_J=3.65*1.602176634e-19;
const criteria=["layerNRT_cm2","layerIon_Jcm2","totalNRT_cm2"];

function integrate(g,values,lo,hi){
  if(!(lo>=0&&hi>lo&&hi<=g.faces.at(-1))||values.length!==g.dx.length)
    throw RangeError("Invalid depth window or grid");
  let sum=0;
  for(let i=0;i<values.length;i++){
    const width=Math.min(hi,g.faces[i+1])-Math.max(lo,g.faces[i]);
    if(width>0)sum+=values[i]*width;
  }
  return sum*1e-4; // micrometres to cm
}

function inventory(g,beam){
  const layer=a=>integrate(g,a,7.5,8.5),full=a=>integrate(g,a,0,g.faces.at(-1));
  return {layerNRT_cm2:layer(beam.vacancies),layerIon_Jcm2:pair_J*layer(beam.pairs),
    totalNRT_cm2:full(beam.vacancies),totalIon_Jcm2:pair_J*full(beam.pairs),
    layerImplant_cm2:layer(beam.implanted),layerDeposit_Jcm2:layer(beam.dose)};
}

function plan(){
  const {g,e,p,parameters:c}=X.setup({});
  const target=inventory(g,e),baseline=inventory(g,p);
  return criteria.map(match=>{
    const reference=target[match],proton_cm2=c.proton_cm2*(reference/baseline[match]);
    if(!(reference>0&&proton_cm2>0&&proton_cm2<=1e16))throw RangeError("No matching proton fluence for "+match);
    return {match,reference,proton_cm2};
  });
}

function run(){
  const rows=[];
  for(const {match,reference,proton_cm2} of plan()){
    const {summary,tables}=X.simulate({proton_cm2});
    const c=summary.parameters,{metrics,micro,depth}=tables;
    // Measure the match again on the actual solver output. Use the same
    // boundaries for electrons and protons, including partial end cells.
    const g={faces:[0,...depth.map(d=>d.x_um+.5*d.dx_um)],dx:depth.map(d=>d.dx_um)};
    for(const [kind,id] of [["electron","e"],["proton","p"]]){
      const field=key=>depth.map(d=>d[id+key]);
      const inventoryNow=inventory(g,{vacancies:field("Vac_cm3"),pairs:field("Pairs_cm3"),
        dose:field("Dose_Jcm3"),implanted:depth.map(d=>kind==="proton"?d.implant_cm3:0)});
      const mismatch=(inventoryNow[match]-reference)/reference;
      if(!(Math.abs(mismatch)<1e-10))throw Error("Match failed: "+match+" "+kind);
      for(const control of ["dark","laser"]){
        const state=control==="dark"?kind:id+"Laser";
        const r=metrics.find(m=>m.state===state),b=metrics.find(m=>m.state===control);
        const m=micro.find(m=>m.state===state),a=micro.find(m=>m.state===control);
        // ppmN/P use the common pre-treatment denominator. relativePpmN/P
        // refer to the matched control at the SAME original n,p instead.
        rows.push({match,kind,state,control,energy_MeV:c[kind+"_MeV"],fluence_cm2:c[kind+"_cm2"],
          reference,mismatch,...inventoryNow,current_Acm2:c.current_Acm2,survival:c.survival,mobile:c.mobile,
          hydrogen_cm3:c.hydrogen_cm3,removed_pct:r.removed_pct,targetCount:r.targetCount,share_pct:r.share_pct,
          peak_um:r.peak_um,selective:r.selective,muN:r.muN,muP:r.muP,tauLocal_ns:r.tauLocal_ns,
          Vce_V:r.Vce_V,delta_mV:r.delta_mV,ppmN:r.ppmN,ppmP:r.ppmP,
          control_mV:b.delta_mV,controlPpmN:b.ppmN,controlPpmP:b.ppmP,
          extra_mV:1000*(r.Vce_V-b.Vce_V),extraPpmN:r.ppmN-b.ppmN,extraPpmP:r.ppmP-b.ppmP,
          deltaFixedN:m.muN-a.muN,deltaFixedP:m.muP-a.muP,
          relativePpmN:1e6*(m.muN-a.muN)/a.muN,relativePpmP:1e6*(m.muP-a.muP)/a.muP,
          extraRemoved_pp:r.removed_pct-b.removed_pct});
      }
    }
  }
  return rows;
}

if(require.main===module){
  const rows=run();
  fs.writeFileSync(path.join(__dirname,"..","data","matched42.csv"),csv(rows)+"\r\n");
  for(const r of rows)console.log(r.match,r.state,r.fluence_cm2,r.relativePpmN,r.relativePpmP,r.extra_mV);
}
module.exports={integrate,inventory,plan,run};
