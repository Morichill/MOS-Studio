"use strict";
// Continue in surviving yield at fixed optical history. Only the voltage and
// the layer mean need an additional nonlinear solve at every trial point.
const {setup}=require("./grid43.cjs"),read=require("./study-table.cjs");
const {write}=require("./study41.cjs");
function threshold(grid,run,key,target){
 const i=grid.findIndex((r,i)=>i>0&&(grid[i-1][key]-target)*(r[key]-target)<=0);
 if(i<1)throw Error("No sign change for "+key);
 let lo=grid[i-1],hi=grid[i],trial;
 for(let pass=1;pass<=4;pass++){
   const t=(target-lo[key])/(hi[key]-lo[key]);
   const s=lo.survival+t*(hi.survival-lo.survival);
   const p=run(s,undefined,key==="delta_mV"||key==="layerNppm");
   const residual=p[key]-target;
   trial={q:lo.q,metric:key,target,pass,low:lo.effectiveYield,high:hi.effectiveYield,
     lowValue:lo[key],highValue:hi[key],yield:p.effectiveYield,survival:s,residual,
     removed_pct:p.removed_pct,corePpmN:p.corePpmN,corePpmP:p.corePpmP};
   if(Math.abs(residual)<1e-4)return trial;
   if(residual*(lo[key]-target)>0)lo=p;else hi=p;
 }
 throw Error("Did not converge for "+key);
}
if(require.main===module){
 const full=read("grid43",12),out=[];
 for(const quality of [1,2,3]){
   const {run}=setup({quality}),grid=full.filter(r=>r.q===quality);
   for(const key of ["removed_pct","corePpmN","corePpmP","layerNppm","delta_mV"]){
     const t=threshold(grid,run,key,key==="removed_pct"?50:0);
     console.log(quality,key,t.yield,t.residual);out.push(t);
   }
 }
 write("threshold43",out);
}
module.exports={threshold};
