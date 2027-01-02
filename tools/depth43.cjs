"use strict";
// Compare depth maxima on *the same* fine chemical grid. Reuse 50.07 nJ
// history between source-free and nominal cases, never across energies.
const A=require("../src/oxide43.js"),X=require("../src/oxygen.js"),C=require("../src/compare.js");
const {write}=require("./study41.cjs"),read=require("./study-table.cjs");
function profiles(){
 const ref=read("oxygen43-metrics",6)[0],out=[];
 for(const energy_nJ of [50.07,50.75]){
   const {c,g}=X.setup({...require("../examples/oxygen43-rich.json"),quality:3,energy_nJ});
   const h=A.heat(c),u=A.prepare(c,g,h),calc=X.microscopic(c,ref);
   for(const survival of [0,.001,.01]){
     const {s}=A.integrate({...c,survival},g,u);
     const local=C.locality(c,g,s);
     console.log(energy_nJ,survival,local.removed_pct,local.peak_um);
     for(const [i,x_um] of g.x.entries()){
       if(x_um<3||x_um>13)continue;
       const v=X.population(s,i),change=calc({initial:g.initial[i],vo:v.VO,vo2:v.VO2});
       out.push({energy_nJ,survival,x_um,dx_um:g.dx[i],Tmax_K:u.Tmax[i],initial:g.initial[i],...v,
         removed_cm3:g.initial[i]-v.VO,constantNppm:change.corePpmN,constantPppm:change.corePpmP});
     }
   }
 }
 write("fineDepth43",out);
}
if(require.main===module)profiles();
module.exports={profiles};
