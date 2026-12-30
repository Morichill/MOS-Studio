"use strict";
const path=require("node:path"),fs=require("node:fs");
const S=require("../src/screening.js"),{csv}=require("../src/experiment.js");
function save(file,rows){
 const target=path.resolve(__dirname,"../data",file+".csv");
 if(!rows.length||rows.some(r=>Object.values(r).some(x=>typeof x==="number"&&!Number.isFinite(x))))
   throw Error("Invalid coefficients "+file);
 fs.writeFileSync(target+".tmp",csv(rows)+"\r\n");
 fs.renameSync(target+".tmp",target);
}
// Select the first crossing on the physical branch used in the audit.
function root(value,lo=1e15,hi=1e23){
 if(!(value(lo)<=0&&value(hi)>=0))throw Error("No crossing in density interval");
 for(let i=0;i<60;i++){
   const mid=Math.sqrt(lo*hi);
   if(value(mid)>0)hi=mid;else lo=mid;
 }
 return Math.sqrt(lo*hi);
}
function convergence(){
 const result=[],reference=S.calculator({},64);
 const test=Array.from({length:240},(_,i)=>{
   const n=10**(22+(i+.31)/40),s=reference.at(n);
   return {n,s,...S.dielectric(n,s.mass,s.nu)};
 });
 for(const order of [12,20,32,48])for(const knots of [12,24,48,96]){
   const law=S.make({},1550e-9,order,knots);
   let dragError=0,totalError=0,realError=0,imagError=0;
   for(const v of test){
     const x=law.at(v.n),chi=law.lookup(v.n);
     dragError=Math.max(dragError,Math.abs(x.drag/v.s.drag-1));
     totalError=Math.max(totalError,Math.abs(x.nu/v.s.nu-1));
     realError=Math.max(realError,Math.abs(chi[0]/v.shift-1));
     imagError=Math.max(imagError,Math.abs(chi[1]/v.im-1));
   }
   result.push({order,knots,dragError,totalError,realError,imagError});
 }
 return result;
}
function inversion(){
 const result=[];
 const refT=.03,approx=2.85e20;
 const inferred=-1e4*Math.log(refT)/S.state(S.calculator({mode:"wang"}),approx).alpha_cm;
 for(const mode of S.modes){
   const law=S.calculator({mode});
   const zero=root(n=>-S.state(law,n).epsRe);
   for(const length_um of [1,2,3,inferred,4,5]){
     const density=root(n=>Math.log(refT)+S.state(law,n,length_um).alpha_cm*length_um*1e-4);
     const state=S.state(law,density,length_um);
     result.push({...state,zero_cm3:zero,target:refT,fromWang:+(length_um===inferred)});
   }
 }
 return result;
}
function main(){
 const curves=S.modes.flatMap(mode=>S.curve(S.calculator({mode})));
 save("optics35",curves);
 const inv=inversion(),errors=convergence();
 save("inverse35",inv);save("quadrature35",errors);
 console.log(inv.filter(x=>x.fromWang).map(v=>[v.mode,v.length_um,v.density_cm3,v.zero_cm3]));
 console.log(errors.filter(r=>r.knots===48&&r.order===20));
}
if(require.main===module)main();
module.exports={root,inversion,convergence,save};
