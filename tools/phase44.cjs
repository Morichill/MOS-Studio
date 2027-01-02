"use strict";
// Different spherical projections of the same SCF solutions. The reference
// populations are taken at 8 µm, *not* refitted to recover a mobility sign.
const M=require("../src/mobility44.js"),R=require("../src/radial44.js");
const read=require("./study-table.cjs"),{write}=require("./study41.cjs");
const example=require("../examples/oxygen44.json");
const metrics=read("oxygen44-metrics",6),initial=metrics[0].VO;
function study(names=["atomPotential44","atomAngular44","atomDouble44","atomFine44","atomLarge44"]){
 const outcomes=[],transport=[],radial=[];
 for(const name of names){
   const rows=read(name);
   const options=[...([.26,.30,.34,.38,.42,.46,.50].map(cut=>({cut}))),
     {align:false},{taper:.03},{taper:.12},{lmax:3},{lmax:7},{step:.0005},{step:.00025}];
   for(const args of options){
     const settings={cut:.38,align:true,taper:.065,step:.001,lmax:5,...args};
     const m=M.create(rows,settings),r=metrics.at(-1),delta=m.evaluate(example,initial,r);
     const offsets=Object.fromEntries(R.species.map(k=>[k+"offset_eV",m.potentials.V[k].offset]));
     outcomes.push({name,...settings,align:+settings.align,...offsets,...delta});
     console.log(name,settings.cut,settings.step,settings.lmax,delta.atomPpmN,delta.atomPpmP);
     if(args.cut===.38){
       for(const kernel of m.kernels)for(const s of kernel.nodes){
         const {id,k,energy_eV,vo,vo2,oi,negative}=s;
         transport.push({name,band:id,k_nm:k,energy_eV,VO_nm2:vo,VO2_nm2:vo2,Oi_nm2:oi,negative_nm2:negative});
       }
       for(const {r_nm:r} of rows){
         const t={name,r_nm:r};
         for(const k of R.species)t[k+"_eV"]=m.potentials.V[k].value(r);
         radial.push(t);
       }
     }
   }
 }
 write("projection44",outcomes);write("cross44",transport);write("potential44",radial);
}
if(require.main===module)study(process.argv.length>2?process.argv.slice(2):undefined);
module.exports={study};
