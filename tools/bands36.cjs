"use strict";
const path=require("node:path"),D=require("./dense35.cjs");
const dir=path.resolve(__dirname,"../.build/bands36");
const base=(name,bands={})=>({...D.runs[name],bands});
const positive=bands=>base("positive",bands);
const runs={
 seed:base("seed"),positive:positive(),single:base("single"),reference:base("reference"),
 ...Object.fromEntries(Array.from({length:11},(_,i)=>{
   const key="site"+(2*i-10);
   return [key,base(key)];
 })),
 noGap:positive({narrow:false}),noPauli:positive({pauli:false}),noImpact:positive({ionize:false}),
 wang:positive({recombination:"wang"}),auger:positive({recombination:"auger"}),
 low:positive({crossover_cm3:3e18}),high:positive({crossover_cm3:3e19}),
 seedWang:base("seed",{recombination:"wang"}),seedAuger:base("seed",{recombination:"auger"}),
 time:{...positive(),nt:D.runs.positive.nt*2},
 single700:{...base("single"),B:700},
 axial:{...positive(),dz:D.runs.reference.dz},
 radial:{...positive(),dr:D.runs.reference.dr},
 spatial:{...positive(),dz:D.runs.reference.dz,dr:D.runs.reference.dr}
};
module.exports={runs,dir};
if(require.main===module)D.run(module.exports,__filename);
