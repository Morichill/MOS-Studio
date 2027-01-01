"use strict";
// Convert local concentration means into an expected count in a finite
// cylindrical slice. A Poisson law is a scenario, not a requirement on
// the mean-count bound. Integrate clipped cell volumes, never point samples.
const read=require("./study-table.cjs");
function estimate(name,lower=7.5,upper=8.5){
 const c=require("../examples/"+name+".json");
 if(!(Number.isFinite(lower)&&Number.isFinite(upper)&&lower>=1&&upper<=351&&lower<upper))
   throw Error("Slice must lie in the base.");
 const data=read(name+"-depth"),area=Math.PI*c.radius_um**2;
 const sheet=key=>data.reduce((sum,r)=>{
   const dx=Math.max(0,Math.min(upper,r.x_um+.5*r.dx_um)-Math.max(lower,r.x_um-.5*r.dx_um));
   return sum+dx*area*1e-12*r[key];
 },0);
 const initial=sheet("initial_cm3"),product=sheet("product_cm3"),z2=sheet("beforeZ2_cm3");
 return {name,lower,upper,radius:c.radius_um,initial,product,z2,
   bound:Math.min(product,1),independentPoisson:-Math.expm1(-product)};
}
if(require.main===module)for(const name of ["passivate41","pulse41","infrared41"]){
 for(const [a,b] of [[7.5,8.5],[1,2],[1,16]])console.log(JSON.stringify(estimate(name,a,b)));
}
module.exports={estimate};
