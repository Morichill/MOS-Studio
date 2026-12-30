"use strict";
// Optical shot noise. Draw points of a unit-rate Poisson process on
// cumulative expected counts. Order = time bin, absorption path, cell.
// Events in distinct bins are independent. No threshold rounding.
function stream(seed){
 let x=seed>>>0;
 return function(){
   x=(x+0x6d2b79f5)>>>0;
   let y=x;
   y=Math.imul(y^(y>>>15),y|1);
   y^=y+Math.imul(y^(y>>>7),y|61);
   const v=((y^(y>>>14))>>>0)+.5;
   return -Math.log(v/4294967296);
 };
}
function sampler(seed,p,g,opt){
 if(!Number.isInteger(seed)||seed<1||seed>4294967295)throw Error("Invalid shot seed");
 if(opt.report.born>1e6)throw Error("More than 1e6 expected events in one shot");
 const next=stream(seed),counts=g.area.map(v=>v*p.width_um);
 const density=opt.density.map(v=>new Float64Array(v.length));
 const realized=new Float64Array(g.k),dose=new Float64Array(g.k);
 const report={seed,expected:opt.report.born,opa:0,tpa:0,mixed:0,born:0,expectedIntegral:0,absorbed_fJ:0};
 let target=next(),cum=0;
 function step(weights,added){
   for(let j=0;j<5;j++){
     const v=density[j],mean=opt.density[j],w=weights[j];
     v.fill(0);
     if(!w)continue;
     for(let i=0;i<g.k;i++){
       cum+=mean[i]*w*counts[i];
       if(cum<target)continue;
       let n=0;
       do{n++;target+=next()}while(target<=cum);
       v[i]=n/counts[i];added[i]+=v[i];realized[i]+=v[i];
       const perPair=opt.report.photon*(j<2?1:2);
       dose[i]+=perPair*v[i]*1e18;
       report.absorbed_fJ+=perPair*n*1e15;
       report.born+=n;
       if(j<2)report.opa+=n;
       else report.tpa+=n;
       if(j===4)report.mixed+=n;
     }
   }
   report.expectedIntegral=cum;
 }
 return {step,density,report,realized,dose};
}
module.exports={stream,sampler};
