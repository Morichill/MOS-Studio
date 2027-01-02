"use strict";
// Binding of the second O_i, Pesola et al. PRB 60, 11449 (1999), table VI, row 5.
// Full device response at baseline energy, including the zero-damage control.
const {setup}=require("./grid43.cjs"),{write}=require("./study41.cjs");
const {sweep}=require("./sweep43.cjs");
const input=require("../examples/oxygen43-pesola.json");
function study(){
 const a=[];
 for(const quality of [1,2,3]){
   const {run}=setup({...input,quality});
   for(const survival of [0,.001,.01,.1]){
     const z=run(survival,undefined,true,survival?"both":"ideal");a.push(z);
     console.log(z.q,z.effectiveYield,z.removed_pct,z.corePpmN,z.corePpmP,z.delta_mV);
   }
 }
 write("pesola43",a);
 const items=[];
 for(const reverseScale of [.01,.1,1,10,100]){
   for(const oxygen_cm3 of [5e16,2e17,7e17,1e18]){
     items.push([reverseScale+"-"+oxygen_cm3,{bind_eV:1,reverseScale,oxygen_cm3}]);
   }
 }
 write("entropy43",sweep(items));
}
if(require.main===module)study();
module.exports={study};
