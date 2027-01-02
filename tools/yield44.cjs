"use strict";
// Keep the field and the oxygen and VO inventories fixed. Change the
// fraction that survives prompt recombination in BOTH source terms.
const {setup}=require("./grid43.cjs"),{augment}=require("./mesh44.cjs");
const base=require("../examples/oxygen44.json"),{write}=require("./study41.cjs");
function series(input=base,name="yield44"){
 const {run}=setup(input);
 const rows=[];
 const levels=name==="yieldAxis44"?[0,.5,1,1.05,1.1,1.15,1.2,1.25,1.5,2,3]:[0,.25,.5,.75,1,1.25,1.5,2,3,5,10];
 for(const a of levels){
   const z=augment({...input,...run(input.survival*a,undefined,true)});
   rows.push(z);
   console.log(a,z.removed_pct,z.selective,z.atomSPpmN,z.atomSPpmP,z.delta_mV);
 }
 write(name,rows);
 return rows;
}
if(require.main===module){
 if(!process.argv[2])series();
 if(process.argv[2]!=="axis")series(require("../examples/oxygen44-hot.json"),"yieldHot44");
 if(process.argv[2]!=="hot")series(require("../examples/oxygen44-axis.json"),"yieldAxis44");
}
module.exports={series};
