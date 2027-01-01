"use strict";
// Repeat the cooled bipolar device solution on each grid, without using
// reference concentrations from the coarse run or reusing its interpolation.
const X=require("../src/compare.js"),A=require("../src/hydrogen42.js");
const P=require("../src/passivate.js"),{write}=require("./study41.cjs");
function solve(settings){
 const {c,g,ctx,initial}=X.setup(settings),h=A.heat(c);
 const {s,check}=A.integrate(c,g,A.prepare(c,g,h),null);
 const b=P.solve(ctx,initial,"before"),y=P.solve(ctx,s,"laser",b);
 const calc=X.microscopic(c,b.m),before=calc(X.population(initial,g.index)),after=calc(X.population(s,g.index));
 return {hMode:c.hMode,quality:c.quality,energy_nJ:c.energy_nJ,pulses:c.pulses,seconds:c.seconds,
   cells:g.x.length,peak_K:h.peak,surface_K:Math.max(...h.thermal.map(r=>r.surface_K)),
   ...X.locality(c,g,s),ppmN:1e6*(after.muN-before.muN)/before.muN,
   ppmP:1e6*(after.muP-before.muP)/before.muP,...X.layer(c,g,y,b),
   before_V:b.m.Vce_V,laser_V:y.m.Vce_V,delta_mV:1000*(y.m.Vce_V-b.m.Vce_V),
   chargedBefore_cm3:before.charged_cm3,chargedAfter_cm3:after.charged_cm3,closure:Math.max(check.VO,check.H,check.O),
   neutrality:y.m.neutrality,lookupError:y.m.lookupError};
}
function run(){
 const rows=[];
 for(const quality of [1,2,3])for(const options of [{quality},{quality,energy_nJ:54,pulses:200000,seconds:20,hMode:"none"}]){
   const row=solve(options);rows.push(row);
   console.log(quality,row.hMode,row.ppmN,row.layerNppm,row.delta_mV);
 }
 write("layer42",rows);
}
if(require.main===module)run();
module.exports={run,solve};
