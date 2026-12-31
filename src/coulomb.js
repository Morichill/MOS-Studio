"use strict";
// Optional direct simulation Monte Carlo (DSMC) binary collisions.
// The geometry remains 2D; pair kinematics and the cross section are 3D.
// Momenta are relative to valley extrema. Only intravalley transitions.
const {q,e0,kB,h}=require("./physics.js");
const V=require("./valleys.js"),{stream,hash}=require("./inject.js");
const m0=9.1093837015e-31,hbar=h/(2*Math.PI),epsilon=11.7*e0;
const A=q*q/(4*Math.PI*epsilon);
const root=V.bands.map(b=>[Math.sqrt(b.mx),Math.sqrt(b.my),Math.sqrt(b.mz)]);
const reduced=(a,b)=>a*b/(a+b);
const maxReduced=m0*.49/2;
const leading=4*Math.PI*maxReduced*A*A/(hbar**3)*1e12;
// g in m/s and kappa in 1/m. The rate coefficient is in units of
// 10^-12 m^3/s, so multiplication by density/10^24 gives 1/ps.
// For a screened potential A exp(-kappa r)/r, sigma*g is maximal
// when 2 mu g / hbar = kappa. The heaviest DOS mass is 0.49 m0.
function kernel(g,mu,kappa){
 const x=2*mu*g/(hbar*kappa);
 return (mu/maxReduced)*2*x/(1+x*x);
}
const majorant=kappa=>leading/(kappa*kappa*kappa);
function turn(x,y,z,cos,phi){
 const r2=x*x+y*y,l=Math.sqrt(r2+z*z);
 const sin=Math.sqrt(Math.max(0,1-cos*cos)),a=sin*Math.cos(phi),b=sin*Math.sin(phi);
 if(r2<1e-20*l*l||!l)return [l*a,l*b,z*cos];
 const r=Math.sqrt(r2),f=z*a/r,t=l*b/r;
 return [x*(cos+f)-y*t,y*(cos+f)+x*t,z*cos-r*a];
}
// In the parabolic limit the rotated relative momentum is exact.
// With non-parabolic bands rotate in the local dynamic-mass metric,
// then rescale the equal and opposite momentum transfers to enforce
// the two exact Kane energies. No interpolation between valleys.
function rescale(e1,e2,a1,a2,x1,x2,y1,y2){
 if(!a1&&!a2)return 1;
 const g1=V.gamma(e1,a1),g2=V.gamma(e2,a2);
 // Divide the energy residual by the trivial root at zero. Use the
 // rationalized difference to retain accuracy for small deflections.
 function ratio(t){
   const f1=V.energy(Math.max(0,g1+t*(x1+t*y1)),a1);
   const f2=V.energy(Math.max(0,g2+t*(x2+t*y2)),a2);
   const d1=1+a1*(e1+f1),d2=1+a2*(e2+f2);
   return -(x1*d2+x2*d1)/(y1*d2+y2*d1);
 }
 let t=1;
 for(let j=0;j<12;j++){
   const next=ratio(t);
   if(Math.abs(t-next)<1e-13)return next;
   t=next;
 }
 let lo=0,hi=2;
 while(hi<256&&hi<ratio(hi))hi*=2;
 if(hi<ratio(hi))throw Error("Energy bracket lost in binary scattering");
 for(let j=0;j<54;j++){
   const mid=.5*(lo+hi);
   if(mid<ratio(mid))lo=mid;else hi=mid;
 }
 return .5*(lo+hi);
}
function scatter(bank,i,j,cos,phi){
 const {band,PX,PY,PZ}=bank;
 const b=band[i],c=band[j],a1=V.bands[b].alpha,a2=V.bands[c].alpha;
 const e1=V.energy(PX[i]**2+PY[i]**2+PZ[i]**2,a1);
 const e2=V.energy(PX[j]**2+PY[j]**2+PZ[j]**2,a2);
 const d1=1+2*a1*e1,d2=1+2*a2*e2;
 const arrays=[PX,PY,PZ],r=[],mu=[];
 for(let u=0;u<3;u++){
   const m=root[b][u],n=root[c][u],v=arrays[u];
   const k=Math.sqrt(reduced(m*m*d1,n*n*d2));
   mu[u]=k;r[u]=k*(v[i]/(m*d1)-v[j]/(n*d2));
 }
 const rotated=turn(r[0],r[1],r[2],cos,phi);
 let x1=0,x2=0,y1=0,y2=0;
 const delta=[];
 for(let u=0;u<3;u++){
   const k=mu[u]*(rotated[u]-r[u]);
   delta[u]=k;
   const a=k/root[b][u],z=-k/root[c][u];
   x1+=2*arrays[u][i]*a;x2+=2*arrays[u][j]*z;
   y1+=a*a;y2+=z*z;
 }
 if(y1+y2<1e-27)return 0;
 const t=rescale(e1,e2,a1,a2,x1,x2,y1,y2);
 if(!(t>0&&Number.isFinite(t)))throw Error("Invalid pair momentum transfer");
 for(let u=0;u<3;u++){
   arrays[u][i]+=t*delta[u]/root[b][u];
   arrays[u][j]-=t*delta[u]/root[c][u];
 }
 const after1=V.energy(PX[i]**2+PY[i]**2+PZ[i]**2,a1);
 const after2=V.energy(PX[j]**2+PY[j]**2+PZ[j]**2,a2);
 return Math.abs(after1+after2-e1-e2);
}
function gas(bank,device,cfg,log){
 const {band,PX,PY,PZ,cell,W}=bank,{g,p}=device;
 const rand=stream(hash(cfg.seed^0x9fe18761));
 const number=new Int32Array(g.k),end=new Int32Array(g.k),indices=new Int32Array(cfg.capacity);
 const density=new Float64Array(g.k),weight=cfg.weight;
 const screening=q*q*1e24/(epsilon*kB*p.temperature_K);
 const all=cfg.pairs==="mobile";
 const fields=["ee","eh","hh"];
 Object.assign(log,{ee:0,eh:0,hh:0,pairTrials:0,pairError_eV:0,omittedWeight:0,mobileWeight:0});
 function prepare(count){
   density.fill(0);number.fill(0);
   for(let i=0;i<count;i++){
     density[cell[i]]+=W[i];
     if(!all&&band[i]>=6)continue;
     log.mobileWeight+=W[i];
     if(W[i]!==weight){log.omittedWeight+=W[i];continue}
     number[cell[i]]++;
   }
   let total=0;
   for(let a=0;a<g.k;a++){end[a]=total;total+=number[a]}
   for(let i=0;i<count;i++){
     if((all||band[i]<6)&&W[i]===weight)indices[end[cell[i]]++]=i;
   }
 }
 const speed=Math.sqrt(2*q/m0);
 function candidate(i,j,kappa){
   const b=band[i],c=band[j],mu=m0*reduced(V.bands[b].md,V.bands[c].md);
   const u=b<6?1/Math.sqrt(1+2*(PX[i]**2+PY[i]**2+PZ[i]**2)):1;
   const v=c<6?1/Math.sqrt(1+2*(PX[j]**2+PY[j]**2+PZ[j]**2)):1;
   const x=u*PX[i]/root[b][0]-v*PX[j]/root[c][0];
   const y=u*PY[i]/root[b][1]-v*PY[j]/root[c][1];
   const z=u*PZ[i]/root[b][2]-v*PZ[j]/root[c][2];
   const relative=speed*Math.sqrt(x*x+y*y+z*z);
   if(rand()>=kernel(relative,mu,kappa))return;
   const r=(2*mu*relative/(hbar*kappa))**2,s=rand();
   const cos=1-2*s/(1+r*(1-s));
   const error=scatter(bank,i,j,cos,2*Math.PI*rand());
   log.pairError_eV=Math.max(log.pairError_eV,error);
   log[fields[+(b>=6)+ +(c>=6)]]++;
 }
 return function update(count,dt){
   prepare(count);
   for(let a=0;a<g.k;a++){
     const n=number[a];
     if(n<2)continue;
     const volume=g.area[a]*p.width_um;
     const kappa=Math.sqrt(screening*Math.max(cfg.screen_cm3/1e18,density[a]/volume));
     const mean=.5*n*(n-1)*weight/volume*majorant(kappa)*dt;
     const first=end[a]-n;
     let trials=0;
     for(let time=-Math.log(rand());time<mean;time-=Math.log(rand())){
       if(++trials>1000*n)throw Error("Excessive number of pair events. Increase screening or reduce time step");
       const j=Math.floor(rand()*n),l=Math.floor(rand()*(n-1));
       candidate(indices[first+j],indices[first+(l>=j?l+1:l)],kappa);
     }
     log.pairTrials+=trials;
   }
 };
}
module.exports={kernel,majorant,scatter,gas,maxReduced};
