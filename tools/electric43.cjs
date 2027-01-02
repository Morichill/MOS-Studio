"use strict";
// Paired transport ablations with *the same* initial and final chemistry.
// Neither switch removes the trap charge from the neutrality equation.
const X=require("../src/oxygen.js"),A=require("../src/oxide43.js"),P=require("../src/passivate.js");
const {write}=require("./study41.cjs");
function study(){
 const a=[];
 for(const raw of [{},{bind_eV:1.1},{survival:.1},{vo2StarFraction:.1167}]){
   const {c,g,ctx,initial}=X.setup(raw);
   const {s}=A.integrate(c,g,A.prepare(c,g,A.heat(c)));
   for(const noScatter of [false,true])for(const noCapture of [false,true]){
     const opts={noScatter,noCapture};
     const b=P.solve(ctx,initial,"before",null,opts),v=P.solve(ctx,s,"after",b,opts);
     const z={bind_eV:c.bind_eV,survival:c.survival,star:c.vo2StarFraction,
       SRH:+!noCapture,scatter:+!noScatter,before_V:b.m.Vce_V,after_V:v.m.Vce_V,
       delta_mV:1e3*(v.m.Vce_V-b.m.Vce_V),ppmN:1e6*(v.m.muFixedN/b.m.muFixedN-1),
       beforeTau_ns:b.m.tauLocal_ns,afterTau_ns:v.m.tauLocal_ns,
       deltaQ_nCcm2:1e3*(v.m.Q_uCcm2-b.m.Q_uCcm2),residual:Math.max(v.m.residual,b.m.residual)};
     console.log(z.bind_eV,z.survival,z.star,z.SRH,z.scatter,z.delta_mV);a.push(z);
   }
 }
 write("electric43",a);
}
if(require.main===module)study();
module.exports={study};
