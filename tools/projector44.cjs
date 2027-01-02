"use strict";
// Replace only delta_0 by the s-projected separable GTH solution.
// A second local solver at the same k values is retained as a cross-check.
const M=require("../src/mobility44.js");
const read=require("./study-table.cjs"),{write}=require("./study41.cjs");
function study(){
 const rows=[];
 const cases=[...read("meshDetails44",11).slice(0,4),...read("hot44",5)];
 const warm=read("searchWarm44",3);
 const input=require("../examples/oxygen44-axis.json");
 const {g}=require("../src/oxygen.js").setup(input);
 const axis=read("axis44").filter(r=>r.energy_nJ===input.energy_nJ&&r.pulses===input.pulses&&r.radius_um===input.radius_um)
   .map(r=>({...input,...r}));
 if(axis.length!==4)throw Error("Expected four axis controls");
 for(const [name,phase] of [["atomPotential44","atomPhase44"],["atomDouble44","atomPhaseDouble44"],
       ["atomFine44","atomPhaseFine44"],["atomLarge44","atomPhaseLarge44"]]){
   const potential=read(name),phases=read(phase,288);
   const models=[["local",M.create(potential,{step:.00025})],["check",M.create(potential,{step:.00025,phases,local:true})],
     ["projectors",M.create(potential,{step:.00025,phases})]];
   for(const r of [...cases,...warm,...axis]){
     const initial=g.initial[g.index];
     if(r.center_um!==input.center_um||r.sigma_um!==input.sigma_um||r.density_cm3!==input.density_cm3)
       throw Error("Inconsistent initial profile");
     for(const [model,solver] of models){
       const z=solver.evaluate(r,initial,r);
       rows.push({basis:name,model,energy_nJ:r.energy_nJ,refinement:r.refinement,removed_pct:r.removed_pct,...z});
     }
   }
 }
 write("projector44",rows);
 for(const r of rows.filter(x=>x.refinement===4))console.log(r.basis,r.model,r.energy_nJ,r.atomPpmN,r.atomPpmP);
}
if(require.main===module)study();
module.exports={study};
