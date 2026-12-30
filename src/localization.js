/* Cumulative volume integral inside the cylinder, clipped on cell faces.
   Temperature is the time envelope at each cell, not a simultaneous image. */
(function(root){
"use strict";
function localize(g,values,radius_um=1){
 const radius=radius_um*1e-6;
 if(!(radius>0&&radius<=g.rmax)||values.length!==g.k)throw Error("Проверьте радиус и размер поля.");
 const areas=[];
 for(let j=0;j<g.nr&&g.R[j]<radius;j++){
   areas.push(Math.PI*(Math.min(radius,g.R[j+1])**2-g.R[j]**2));
 }
 let total=0,moment=0;
 const weights=new Float64Array(g.nz);
 for(let i=0;i<g.nz;i++){
   let integral=0;
   for(let j=0;j<areas.length;j++)integral+=areas[j]*Math.max(0,values[i*g.nr+j]);
   weights[i]=integral*g.dz[i];
   total+=weights[i];
   moment+=g.z[i]*weights[i];
 }
 function quantile(fraction){
   let cumulative=0;
   for(let i=0;i<weights.length;i++){
     if(weights[i]>0&&cumulative+weights[i]>=total*fraction){
       return (g.Z[i]+g.dz[i]*(total*fraction-cumulative)/weights[i])*1e6;
     }
     cumulative+=weights[i];
   }
   return null;
 }
 return {integral:total,center_um:total?1e6*moment/total:null,
   q10_um:quantile(.1),q50_um:quantile(.5),q90_um:quantile(.9)};
}
// A matched optical port removes the transmitted field from the mesh.
// Downstream carrier/heat cells do not extend the optical window.
function windowCheck(g,rise){
 const {start,sizes,right}=g.pump;
 if(!sizes.length||rise.length!==g.k)throw Error("Некорректная сетка нагрева");
 const last=start+sizes.length-1;
 let max=0,edge=0,index=0;
 for(let i=start;i<=last;i++)for(let j=0;j<g.nr;j++){
   const y=rise[i*g.nr+j];
   if(y>max){max=y;index=i}
   if(i===last)edge=Math.max(edge,y);
 }
 const fraction=max?edge/max:0;
 const physical=right>=g.depth-1e-12;
 return {fraction,margin_um:max?(right-g.z[index])*1e6:null,physical,
    truncated:!physical&&max>0&&(index===last||fraction>.8)};
}
root.Localization={localize,windowCheck};
if(typeof module!=="undefined")module.exports=root.Localization;
})(globalThis);
