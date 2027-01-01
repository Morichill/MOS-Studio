"use strict";
const P=require("../src/passivate.js"),K=require("../src/anneal41.js"),{write}=require("./study41.cjs");
function experiment(name,params={},options={}){
 const c=P.parse(params),ctx=P.context(c),{g}=ctx;
 const r=P.treatment(c,g);
 const a=P.solve(ctx,K.inventory(c,g),"before",null,options),b=P.solve(ctx,r.s,"after",a,options);
 return {name,quality:c.quality,depth_um:c.center_um,sigma_um:c.sigma_um,hydrogen_cm3:c.hydrogen_cm3,
   density_cm3:c.density_cm3,temperature_K:c.bath_K,current:c.current_Acm2,
   converted_pct:r.kinetics.at(-1).converted_pct,activeRatio:b.m.Nt_cm3/a.m.Nt_cm3,initialZ2:a.m.charged_cm3,
   finalZ2:b.m.charged_cm3,tau0:a.m.tauLocal_ns,tau1:b.m.tauLocal_ns,V0:a.m.Vce_V,V1:b.m.Vce_V,
   delta_mV:1000*(b.m.Vce_V-a.m.Vce_V),...P.changes(b.m,a.m),residual:Math.max(a.m.residual,b.m.residual),
   neutrality:Math.max(a.m.neutrality,b.m.neutrality)};
}
function main(){
 const runs=[["standard"],["noScatter",{},{noScatter:true}],["noCapture",{},{noCapture:true}],
   ["chargeOnly",{},{noCapture:true,noScatter:true}],["coarse",{quality:1}],["fine",{quality:3}],
   ["lookup",{},{divisions:80}],["narrow",{sigma_um:1}],["deep",{center_um:150}],["mild",{bath_K:523.15}],
   ["lowO",{oxygen_cm3:2e15}],["lowJ",{current_Acm2:20}],["highJ",{current_Acm2:200}],
   ["H",{hydrogen_cm3:1e16}],["lowH",{hydrogen_cm3:4.5e14}],["equal",{sigmaP_cm2:2e-16}],
   ["sym",{sigmaP_cm2:1e-15,sigmaN_cm2:1e-15}],["lowN",{density_cm3:2e12}],["highN",{density_cm3:1e15}]];
 const data=[];
 for(const a of runs){const r=experiment(...a);console.log(a[0],r.delta_mV,r.deltaFixedN_pct);data.push(r);write("electric41",data)}
}
if(require.main===module)main();
module.exports={experiment};
