"use strict";
require("../src/experiment.js");
const L=globalThis.Laser,C=globalThis.CausalPump;
module.exports=function linearPupil(caseName,change,grid){
 const p={...L.preset("wangPupil"),...change},b=L.beam(p),g=grid||L.mesh(p,b);
 const k=2*Math.PI*b.n/(p.lambda*1e-9),focus=p.focus*1e-6,{sizes,quantum,start:first}=g.pump;
 const field=C.launch(p,b,g,focus,b.waist,p.vectorPump,g.z[first],true);
 const forward=sizes.slice(1).map((size,i)=>sizes[i]+size);
 const longest=Math.max(...forward)*quantum/2;
 const links=new Map([...new Set(forward)].map(d=>[d,[0,1,2].map(m=>C.radialLink(p,g,m,d*quantum/2,k,longest))]));
 function axisPower(v){
   let total=0;
   for(let m=0;m<3;m++)total+=v.re[m*g.nr]**2+v.im[m*g.nr]**2;
   return total/g.area[0];
 }
 let at=0,peak=axisPower(field),ref=0,goal=null,overlap=null;
 for(let i=1;i<sizes.length;i++)if(Math.abs(g.z[i]-focus)<Math.abs(g.z[ref]-focus))ref=i;
 const expected=C.launch(p,b,g,focus,b.waist,p.vectorPump,g.z[ref],true);
 const ideal=C.launch({...p,collarA:1,sphericalA:0},b,g,focus,b.waist,p.vectorPump,g.z[ref],true);
 for(let i=0;i<sizes.length;i++){
   const flux=axisPower(field);
   if(flux>peak){peak=flux;at=i}
   if(i===ref){
     goal=flux;
     let re=0,im=0;
     for(let j=0;j<field.re.length;j++){
       re+=field.re[j]*expected.re[j]+field.im[j]*expected.im[j];
       im+=field.im[j]*expected.re[j]-field.re[j]*expected.im[j];
     }
     overlap=re**2+im**2;
   }
   if(i<forward.length)for(let m=0;m<3;m++)links.get(forward[i])[m](field.re,field.im,m*g.nr);
 }
 return {caseName,gridZ:p.gridZ,gridR:p.gridR,collarA:p.collarA,radial4:+p.pumpRadial4,pumpDiffraction:p.pumpDiffraction,axial:sizes.length,radial:g.nr,
   focalZ_um:g.z[ref]*1e6,peakZ_um:g.z[at]*1e6,overlap,axisRelative:goal/axisPower(ideal),
   analyticAxisRelative:axisPower(expected)/axisPower(ideal),bestAxisRelative:peak/axisPower(ideal)};
};
