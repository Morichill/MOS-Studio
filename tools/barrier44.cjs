"use strict";
// Change only VO migration. Recapture and release both use the same
// temperature-dependent capture constant; binding energy stays at 1 eV.
const {execFile}=require("node:child_process"),exec=require("node:util").promisify(execFile);
const {setup}=require("./grid43.cjs"),{augment}=require("./mesh44.cjs"),{write}=require("./study41.cjs");
function calc(barrierVO_eV){
 const c={...require("../examples/oxygen44-axis.json"),refinement:2,barrierVO_eV};
 const {run}=setup(c);
 return augment({...c,...run(c.survival,undefined,true)});
}
async function series(){
 const data=await Promise.all([1.7,1.8,1.9,2].map(async value=>{
   const r=await exec(process.execPath,[__filename,String(value)],{windowsHide:true});
   return JSON.parse(r.stdout);
 }));
 write("barrier44",data);
 for(const r of data)console.log(r.barrierVO_eV,r.removed_pct,r.share_pct,r.atomSPpmN,r.delta_mV);
}
if(require.main===module){
 if(process.argv[2])console.log(JSON.stringify(calc(+process.argv[2])));
 else series().catch(error=>{console.error(error);process.exitCode=1;});
}
module.exports={calc,series};
