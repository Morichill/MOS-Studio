"use strict";
// Sweep deposited fields independently. Each field is computed only once.
// Changing the observation disk after preparation leaves the mesh unchanged.
const fs=require("node:fs"),path=require("node:path");
const {execFile}=require("node:child_process"),{promisify}=require("node:util");
const {setup}=require("./grid43.cjs"),{write}=require("./study41.cjs");
const {prepare,integrate}=require("../src/oxide43.js");
const {locality}=require("../src/compare.js"),{population}=require("../src/oxygen.js");
const {evaluate}=require("../src/mobility44.js");
const base=require("../examples/oxygen44-hot.json");
const energies=[334,338,341],doses=[600000,750000,900000];
function job(energy_nJ,pulses,refinement){
 return {...base,energy_nJ,pulses,refinement,seconds:pulses/10000};
}
function field(energy,level,counts){
 if(!counts.length)throw Error("Specify at least one dose");
 const {c,g,h,u:first}=setup(job(energy,counts[0],level));
 const out=[];
 for(const pulses of counts){
   const p={...c,pulses,seconds:pulses/10000};
   // The pulse field can be reused at fixed repetition rate. Exposure,
   // defect production and the integrated time must follow the actual dose.
   const u=pulses===c.pulses?first:prepare(p,g,h);
   // The innermost annulus is a finite-volume estimate of the axis.
   for(const [axis,radius_um] of [[1,u.edges[1]],[0,.1],[0,.2]]){
     const area=radius_um**2;
     const weight=u.volume.map((v,j)=>Math.max(0,Math.min(v,area-u.edges[j]**2))/area);
     if(Math.abs(weight.reduce((a,b)=>a+b)-1)>1e-10||axis&&Math.abs(weight[0]-1)>1e-10)
       throw Error("Invalid observation disk");
     const {s,check}=integrate(p,g,{...u,weight});
     const pop=population(s,g.index),mob=evaluate(p,g.initial[g.index],pop);
     const center_pct=100*(1-(pop.VO+p.vo2StarFraction*pop.VO2)/g.initial[g.index]);
     out.push({energy_nJ:energy,pulses,seconds:p.seconds,refinement:level,axis,radius_um,
       center_pct,...locality({...p,radius_um},g,s),...pop,
       atomPpmN:mob.atomPpmN,atomPpmP:mob.atomPpmP,atomSPpmN:mob.atomSPpmN,atomSPpmP:mob.atomSPpmP,
       peak_K:h.peak,surface_K:Math.max(...h.thermal.map(x=>x.surface_K)),target_K:h.axisPeak,
       nz:h.check.nz,nr:h.check.nr,nt:h.check.steps,chemR:u.rings,chemZ:g.x.length,
       Verror:check.V,Oerror:check.O,energyResidual:h.check.thermal});
   }
 }
 return out;
}
// Selection uses the smallest percentage across the three apertures and
// all three criteria. The one-center test applies to physical disks only.
function score(rows){
 if(rows.length!==3||!rows.every(r=>Math.abs(r.peak_um-base.center_um)<=.5&&
     (r.axis||r.selective)&&r.atomSPpmN>0&&r.atomSPpmP>0&&r.atomPpmN>0&&r.atomPpmP>0))return -Infinity;
 return Math.min(...rows.flatMap(r=>[r.center_pct,r.removed_pct,r.share_pct]));
}
async function worker(energy,level,counts){
 const args=[__filename,"field",energy,level,...counts].map(String);
 const {stdout}=await promisify(execFile)(process.execPath,args,{windowsHide:true});
 const rows=JSON.parse(stdout);
 for(const n of counts){
   const set=rows.filter(r=>r.pulses===n);
   console.log(level,energy,n,"center",set.map(r=>r.center_pct),"layer",set[2].removed_pct,"min",score(set));
 }
 return rows;
}
async function sweep(){
 const runs=await Promise.all(energies.map(e=>worker(e,2,doses)));
 const rows=runs.flat(),rank=runs.flatMap(run=>doses.map(n=>run.filter(r=>r.pulses===n)));
 rank.sort((a,b)=>score(b)-score(a));
 for(const set of rank){
   if(!(score(set)>50))break;
   const {energy_nJ,pulses}=set[0];
   // The search and acceptance thresholds are defined on L2 and L3.
   // Additional coarse and fine controls quantify the discretization error.
   console.log("Checking L1, L3, L4",energy_nJ,pulses);
   const [coarse,fine,finest]=await Promise.all([1,3,4].map(level=>worker(energy_nJ,level,[pulses])));
   rows.push(...coarse,...fine,...finest);
   if(score(fine)>50){
     write("axis44",rows);
     fs.writeFileSync(path.join(__dirname,"../examples/oxygen44-axis.json"),JSON.stringify(job(energy_nJ,pulses,3),null,2)+"\n");
     return;
   }
 }
 write("axis44",rows);
 console.warn("No candidate passed both meshes");
}
if(require.main===module){
 if(process.argv[2]==="field")console.log(JSON.stringify(field(+process.argv[3],+process.argv[4],process.argv.slice(5).map(Number))));
 else sweep().catch(e=>{console.error(e);process.exitCode=1;});
}
module.exports={field,score,sweep};
