"use strict";
// Compare different observation disks on the SAME FV mesh and the same
// thermal history. Partial overlap of an annulus uses its actual area.
const {setup}=require("./grid43.cjs"),{write}=require("./study41.cjs");
const {integrate}=require("../src/oxide43.js"),{locality}=require("../src/compare.js");
function disk(input){
 const {g,u}=setup(input);
 const result=[];
 for(const radius_um of [.05,.1,.15,.2,.25,.3,.4,.5,.75,1,1.5,2,3.2]){
   const weight=u.volume.map((v,j)=>Math.max(0,Math.min(v,radius_um**2-u.edges[j]**2))/radius_um**2);
   if(Math.abs(weight.reduce((a,b)=>a+b)-1)>1e-10)throw Error("Observation outside FV domain");
   const {s}=integrate(input,g,{...u,weight});
   const center_pct=100*(1-s.parent[g.index]/g.initial[g.index]);
   const r={energy_nJ:input.energy_nJ,radius_um,center_pct,...locality({...input,radius_um},g,s)};
   result.push(r);
   console.log(r.energy_nJ,r.radius_um,r.center_pct,r.removed_pct,r.share_pct,r.peak_um);
 }
 return result;
}
if(require.main===module){
 write("disk44",[...disk(require("../examples/oxygen44.json")),...disk(require("../examples/oxygen44-hot.json"))]);
}
module.exports={disk};
