"use strict";
// Vector angular spectrum for an ideal corrected Gaussian pupil.
// The incident electric field is normalized by normal Poynting flux.
// Lengths for Bessel kernels are in µm. Transfer-matrix distances are nm.
const L=require("./physics.js"),{rule}=require("./screening.js"),{bessel}=require("./causal.js");
const {pi,vec}=L;
function frequencies(l,v){
 if(l.spectralNodes===1)return [{wavelength:l.lambda_nm,weight:1}];
 const center=L.c*1e-3/l.lambda_nm;
 const width=2*Math.LN2/(pi*v.fwhm_ps);
 const samples=rule(l.spectralNodes,4).map(({x,weight})=>{
   const wavelength=L.c*1e-3/(center+(x-2)*width);
   if(wavelength<400||wavelength>2100)throw Error("Pulse spectrum outside optical data");
   return {wavelength,weight:weight*Math.exp(-4*Math.LN2*(x-2)**2)};
 });
 const total=samples.reduce((s,v)=>s+v.weight,0);
 for(const v of samples)v.weight/=total;
 return samples;
}
function interpolate(v,x){
 const i=Math.floor(x),u=x-i;
 const a=v[i?i-1:1],b=v[i],c=v[i+1],d=v[i+2];
 return b+.5*u*(c-a+u*(2*a-5*b+4*c-d+u*(3*(b-c)+d-a)));
}
function pupil(p,g,l,v,o,transfer){
 if(v.shape!=="gauss")throw Error("Vector pupil needs a Gaussian beam");
 const front=l.side==="front";
 const reach=Math.hypot(.001*g.X[g.nx]+Math.abs(v.offset_um),.5*p.width_um);
 const dr=l.lambda_nm*.001/(l.radialSamples*l.pupilNA);
 const nr=Math.ceil(reach/dr)+4;
 if(nr>1500)throw Error("Vector pupil requires a smaller cross-section");
 const fill=2*pi*l.pupilNA*v.waist_um/(l.lambda_nm*.001);
 const arm=front?v.focus_um*1e3:g.thickness-v.focus_um*1e3;
 const spectra=frequencies(l,v);
 let reflection=0,transmission=0,orders=0;
 const setup=spectra.map(({wavelength,weight})=>{
   const k=2*pi*1e3/wavelength;
   const source=L.optical({...L.preset("mos1550"),lambda:wavelength,alpha:l.alpha_cm,beta:l.beta_cm_GW});
   const info={n:source.n,alpha:source.alpha/100};
   const na=l.pupilNA;
   const maxFrequency=k*na*reach+k*Math.abs(arm)*.001*na*na/source.n;
   const nodes=Math.max(l.angleOrder,Math.ceil(maxFrequency*.7),Math.ceil(k*na*v.waist_um));
   if(nodes>128)throw Error("Vector pupil angular quadrature out of range");
   orders=Math.max(nodes,orders);
   let norm=0,R=0,T=0;
   const modes=rule(nodes,na).map(({x:u,weight:w})=>{
     const angle={...l,lambda_nm:wavelength};
     const s=transfer(p,g,angle,info,u,false),m=transfer(p,g,angle,info,u,true);
     const ct=Math.sqrt(1-(u/s.n0)**2),q=k*u;
     const env=Math.exp(-.25*(q*v.waist_um)**2);
     const dq=k*w*q/(2*pi);
     const energy=dq*ct*env*env;
     norm+=energy;R+=energy*(m.R+s.R)*.5;T+=energy*(m.T+s.T)*.5;
     const phase=-k*.001*(s.kz*arm+s.pre)+2*pi*l.sphericalWaves*(u/na)**4;
     const amp=dq*env;
     const basis=vec(3*nr);
     for(let j=0;j<nr;j++)basis.set(bessel(q*dr*j),3*j);
     return {s,m,ct,basis,a:amp*Math.cos(phase),b:amp*Math.sin(phase)};
   });
   reflection+=weight*R/norm;transmission+=weight*T/norm;
   return {modes,scale:weight*source.n/((front?1:source.n)*norm)};
 });
 const factor=v.energy_pJ*1e-4*o.eff;
 const pol=l.polarization==="x"?1:l.polarization==="y"?-1:0;
 const average=vec(nr),difference=vec(nr),sum=vec(6*nr);
 function slice(z){
   average.fill(0);difference.fill(0);
   for(const {modes,scale} of setup){
     sum.fill(0);
     for(const {s,m,ct,basis,a,b} of modes){
       const S=s.components(z).horizontal,M=m.components(z),P=M.horizontal,Z=M.vertical;
       const real0=.5*(S[0]+ct*P[0]),imag0=.5*(S[1]+ct*P[1]);
       const real2=.5*(S[0]-ct*P[0]),imag2=.5*(S[1]-ct*P[1]);
       const ar=a*real0-b*imag0,ai=a*imag0+b*real0;
       const br=a*real2-b*imag2,bi=a*imag2+b*real2;
       // The common phase i of the longitudinal component cancels in |E|².
       const cr=ct*(a*Z[0]-b*Z[1]),ci=ct*(a*Z[1]+b*Z[0]);
       for(let j=0;j<nr;j++){
         const h=3*j,r=6*j;
         sum[r]+=ar*basis[h];sum[r+1]+=ai*basis[h];
         sum[r+2]+=br*basis[h+2];sum[r+3]+=bi*basis[h+2];
         sum[r+4]+=cr*basis[h+1];sum[r+5]+=ci*basis[h+1];
       }
     }
     for(let j=0;j<nr;j++){
       const i=6*j;
       const long=.5*(sum[i+4]**2+sum[i+5]**2);
       average[j]+=scale*(sum[i]**2+sum[i+1]**2+sum[i+2]**2+sum[i+3]**2+long);
       difference[j]+=pol*scale*(2*(sum[i]*sum[i+2]+sum[i+1]*sum[i+3])+long);
     }
   }
   let bound=0;
   for(let j=0;j<nr;j++)bound=Math.max(bound,average[j]+Math.abs(difference[j]));
   function at(x,y){
     const u=x*x+y*y,index=Math.sqrt(u)/dr;
     return factor*Math.max(0,interpolate(average,index)+(u&&pol?(x*x-y*y)/u*interpolate(difference,index):0));
   }
   return {extent:reach+dr,w:v.waist_um,f:factor*bound,at};
 }
 return {slice,fluence:factor,limit:reach/v.waist_um,disk:false,na:l.pupilNA,
   zr:pi*o.n*v.waist_um**2/(l.lambda_nm*.001),
   optics:{reflection,transmission,orders,nr,dr_um:dr,edgeAmplitude:Math.exp(-fill*fill/4),spectralNodes:spectra.length}};
}
module.exports={frequencies,pupil,interpolate};
