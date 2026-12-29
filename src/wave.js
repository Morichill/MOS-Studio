/* Scalar paraxial propagation in co-moving Gaussian coordinates.
   u_j includes sqrt(annular area), so sum |u_j|² is optical power.
   H = (1/4) laplacian_rho - rho² is real symmetric after this change.
   One Strang slab is CN(ds/2), local loss + phase, CN(ds/2). */
(function(root){
"use strict";
function lens(p,b,g){
 const n=g.rays,h=b.uMax/n,array=()=>new Float64Array(n);
 const re=array(),im=array(),wr=array(),wi=array(),off=array(),diag=array();
 const zeta=z=>Math.atan((z-p.focus*1e-6)/b.zr);
 const stats={maxPhaseStep:0,edgeFraction:0,peakTransmission:0};
 for(let j=0;j<n;j++){
   const r=j+.5;
   diag[j]=-(j+(j+1<n?j+1:0))/(4*h*h*r)-(r*h)**2;
   if(j+1<n)off[j]=(j+1)/(4*h*h*Math.sqrt(r*(r+1)));
 }
 const factors=Array.from(g.z,(_,i)=>{
   const step=(zeta(g.Z[i+1])-zeta(g.Z[i]))*.25;
   const dr=array(),di=array(),cr=array(),ci=array();
   for(let j=0;j<n;j++){
     const a=j?step*off[j-1]:0,c=step*off[j];
     const x=1-(j?a*ci[j-1]:0),y=-step*diag[j]+(j?a*cr[j-1]:0);
     const norm=x*x+y*y;dr[j]=x/norm;di[j]=-y/norm;
     cr[j]=c*di[j];ci[j]=-c*dr[j];
   }
   return {step,dr,di,cr,ci};
 });
 let incident=0;
 function start(power){
   incident=0;
   if(p.emWave==="iterated"&&p.frontModel==="kinetic"){stats.edgeFraction=0;stats.maxPhaseStep=0;stats.peakTransmission=0;}
   for(let j=0;j<n;j++){re[j]=Math.sqrt(power[j]);im[j]=0;incident+=power[j]}
 }
 function half(layer,power){
   const {step,dr,di,cr,ci}=factors[layer];
   for(let j=0;j<n;j++){
     const t=j?step*off[j-1]:0;
     const x=re[j]-(j?t*wi[j-1]:0),y=im[j]+(j?t*wr[j-1]:0);
     wr[j]=x*dr[j]-y*di[j];wi[j]=y*dr[j]+x*di[j];
   }
   let edge=0,total=0;
   for(let j=n-1;j>=0;j--){
     if(j<n-1){
       wr[j]-=cr[j]*wr[j+1]-ci[j]*wi[j+1];
       wi[j]-=cr[j]*wi[j+1]+ci[j]*wr[j+1];
     }
     re[j]=2*wr[j]-re[j];im[j]=2*wi[j]-im[j];
     power[j]=re[j]**2+im[j]**2;
     total+=power[j];if(j>=.88*n)edge+=power[j];
   }
   if(incident>1e-60){
     stats.edgeFraction=Math.max(stats.edgeFraction,edge/incident);
     stats.peakTransmission=Math.max(stats.peakTransmission,total/incident);
   }
 }
 function update(j,fraction,angle){
   const t=Math.sqrt(Math.max(0,fraction)),x=re[j],y=im[j],c=Math.cos(angle),s=Math.sin(angle);
   re[j]=t*(c*x-s*y);im[j]=t*(s*x+c*y);
   stats.maxPhaseStep=Math.max(stats.maxPhaseStep,Math.abs(angle));
 }
 return {start,half,update,stats};
}
root.Wave={lens};
if(typeof module!=="undefined")module.exports=root.Wave;
})(globalThis);
