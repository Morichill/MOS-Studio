"use strict";
// Independent thermal channels for a prescribed optical source. U = hot
// excitation energy density, H = lattice energy density in J/cm³. Neither
// channel adds the work of external sources to the local deposition.
const L=require("./physics.js"),J=require("./junction.js");
const defaults={source:"excess",diffusion_cm2_s:15,relax_ps:.5,conductivity:130,capacity:1.63,
  oxideConductivity:1.4,interface_m2K_GW:5,gate:"sink",back:"sink",contacts:"sink",
  mobilityExponent:0};
function settings(raw={}){
 if(raw&&Object.hasOwn(raw,"fca")){
   const {fca,...rest}=raw;
   return {...settings(rest),fca:require("./intraband.js").settings(fca)};
 }
 return J.checked(raw,defaults,{diffusion_cm2_s:[0,200],relax_ps:[.01,1000],
   conductivity:[1,600],capacity:[.1,10],oxideConductivity:[.1,50],interface_m2K_GW:[0,1e5],
   mobilityExponent:[0,5]}, {source:["excess","total"],gate:["sink","adiabatic"],
     back:["sink","adiabatic"],contacts:["sink","adiabatic"]},"heat");
}
function make(p,g,opt,h){
 const {nx,nz,k,x,z,dx,dz,area}=g,band=2*nz+1;
 const M=L.vec(k*band),b=L.vec(k),cold=L.vec(k*band),hot=L.vec(k*band);
 const U=L.vec(k),H=L.vec(k),injection=L.vec(k),leak=L.vec(k),highest=L.vec(k);
 const photon=opt.report.photon,t=p.temperature_K,Eg=L.q*(1.17-4.73e-4*t*t/(t+636));
 const e1=1e18*(h.source==="total"?photon:Math.max(0,photon-Eg));
 const e2=1e18*(h.source==="total"?2*photon:Math.max(0,2*photon-Eg));
 const D=h.conductivity/h.capacity,Dhot=h.diffusion_cm2_s*100,scale=p.width_um*1e-3;
 // D in nm²/ps: 1 W/(m K) divided by 1 J/(cm³ K) is 1 nm²/ps.
 const stats={injected_fJ:0,hot_fJ:0,lattice_fJ:0,escaped_fJ:0,peak_K:0,peak_ps:null,
   x_nm:null,z_nm:null,peakChannel_K:0,maxError_fJ:0};
 function neighbour(a,c,v){
   for(const [m,d] of [[cold,D],[hot,Dhot]]){
     const idx=a*band+nz;
     m[idx]+=d*v;m[idx+c-a]-=d*v;
   }
 }
 function sink(size,span,oxide){
   return D*span/(size+h.conductivity*(oxide/h.oxideConductivity+h.interface_m2K_GW));
 }
 for(let i=0;i<nx;i++)for(let j=0;j<nz;j++){
   const a=i*nz+j;
   if(i)neighbour(a,a-nz,dz[j]/(x[i]-x[i-1]));
   if(i+1<nx)neighbour(a,a+nz,dz[j]/(x[i+1]-x[i]));
   if(j)neighbour(a,a-1,dx[i]/(z[j]-z[j-1]));
   if(j+1<nz)neighbour(a,a+1,dx[i]/(z[j+1]-z[j]));
   if(!j&&i>=p.access&&i<nx-p.access&&h.gate==="sink")leak[a]+=sink(.5*dz[j],dx[i],p.oxide_nm);
   if(j===nz-1&&h.back==="sink")leak[a]+=sink(.5*dz[j],dx[i],p.stack==="soi"?p.box_nm:0);
   if((!i||i===nx-1)&&j<g.j0&&h.contacts==="sink")leak[a]+=sink(.5*dx[i],dz[j],0);
   cold[a*band+nz]+=leak[a];
 }
 function advance(time,dt,weights,density=opt.density,intraband=null){
   if(intraband)injection.set(intraband);else injection.fill(0);
   for(let j=0;j<5;j++)if(weights[j]){
     const w=weights[j]*(j<2?e1:e2),n=density[j];
     for(let a=0;a<k;a++)injection[a]+=w*n[a];
   }
   M.set(hot);
   for(let a=0;a<k;a++){
     const v=area[a];
     M[a*band+nz]+=v*(1/dt+1/h.relax_ps);
     b[a]=v*(U[a]+injection[a])/dt;
     stats.injected_fJ+=scale*v*injection[a];
   }
   U.set(J.solveBand(M,b,nz));
   M.set(cold);
   for(let a=0;a<k;a++){
     M[a*band+nz]+=area[a]/dt;
     b[a]=area[a]*(H[a]/dt+U[a]/h.relax_ps);
   }
   H.set(J.solveBand(M,b,nz));
   let peak=0,channel=0,hotEnergy=0,lattice=0,out=0;
   for(let a=0;a<k;a++){
     const v=H[a]/h.capacity,i=(a/nz)|0;
     highest[a]=Math.max(highest[a],v);peak=Math.max(peak,v);
     if(v>stats.peak_K){
       stats.peak_K=v;stats.peak_ps=time;stats.x_nm=x[i];stats.z_nm=z[a%nz];
     }
     if(a%nz===0&&i>=p.access&&i<nx-p.access)channel+=v*dx[i]/p.gate_nm;
     hotEnergy+=area[a]*U[a];lattice+=area[a]*H[a];out+=leak[a]*H[a]*dt;
   }
   stats.peakChannel_K=Math.max(channel,stats.peakChannel_K);
   stats.hot_fJ=hotEnergy*scale;stats.lattice_fJ=lattice*scale;stats.escaped_fJ+=out*scale;
   stats.maxError_fJ=Math.max(stats.maxError_fJ,Math.abs(stats.injected_fJ-stats.hot_fJ-stats.lattice_fJ-stats.escaped_fJ));
   return {dT_K:peak,channel_K:channel,hot_fJ:stats.hot_fJ,lattice_fJ:stats.lattice_fJ,outHeat_fJ:stats.escaped_fJ};
 }
 return {advance,stats,H,highest};
}
module.exports={settings,make};
