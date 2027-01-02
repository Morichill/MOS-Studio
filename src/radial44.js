"use strict";
// Effective-mass scattering in the spherical part of a *local* defect
// potential. Length in nm, energy in eV, mass in units of the free mass.
// The cluster is not periodically repeated. Its boundary is a sensitivity
// parameter, not the radius of an assumed hard scattering sphere.
const kinetic=0.0380998212; // hbar^2 / 2m0 in eV nm^2
const species=["VO","VO2","Oi"];
function profiles(rows,{cut=.38,taper=.065,align=true}={}){
 if(!Array.isArray(rows)||rows.length<4||!(cut>taper&&taper>0&&cut+.04<=rows.at(-1).r_nm+1e-10))
   throw RangeError("Недостаточен радиус таблицы потенциала.");
 const step=rows[0].r_nm;
 if(!(step>0&&step<=.01))throw RangeError("Неверный шаг r.");
 const potentials={};
 for(const key of species){
   let offset=0,weight=0;
   const values=Float64Array.from(rows,({r_nm:r,[key+"_eV"]:v},i)=>{
     if(!Number.isFinite(v)||!(Math.abs(r-step*(i+1))<1e-9))throw Error("Некорректная радиальная таблица "+key);
     if(r>=cut-1e-10&&r<=cut+.04+1e-10){offset+=v*r*r;weight+=r*r}
     return v;
   });
   offset=align?offset/weight:0;
   function value(r){
     if(r>=cut)return 0;
     const x=Math.max(0,r/step-1),i=Math.floor(x);
     const v=values[i]+(x-i)*(values[i+1]-values[i])-offset;
     return r<=cut-taper?v:v*.5*(1-Math.cos(Math.PI*(cut-r)/taper));
   }
   potentials[key]={offset,value,cut};
 }
 return potentials;
}
// Riccati-Bessel functions. Use the convergent origin series for J_l,
// upward recursion only for the irregular Y_l at small arguments.
function basis(l,x){
 let j=x,n=-Math.cos(x),prev=Math.sin(x);
 for(let m=1;m<=l;m++){
   j*=x/(2*m+1);
   const v=(2*m-1)*n/x-prev;
   prev=n;n=v;
 }
 let t=j;
 for(let a=1;a<48;a++){
   t*=-x*x/(2*a*(2*l+1+2*a));
   j+=t;
   if(Math.abs(t)<Math.abs(j)*1e-16)break;
 }
 return [j,n];
}
// u''=[l(l+1)/r^2 + U/C - k^2]u. Normalize u close to the origin and
// match at two free grid points. A common sign or normalization cancels.
function radial({value,cut},mass,hole=false,{step=.001,lmax=5}={}){
 if(!(Number.isFinite(cut)&&cut>0&&cut<=2&&Number.isFinite(mass)&&mass>0&&mass<=5&&
     step>=.00005&&step<cut/20&&Number.isInteger(lmax)&&lmax>=0&&lmax<=12))
   throw RangeError("Неверная сетка радиального уравнения.");
 const n=Math.ceil(cut/step)+3,h=cut/(n-3),C=kinetic/mass;
 const a=Float64Array.from({length:n+2},(_,i)=>(hole?-1:1)*value(i*h)*h*h/C);
 if(!a.every(Number.isFinite))throw Error("Некорректный потенциал.");
 const factors=Array.from({length:lmax+2},(_,l)=>
   Float64Array.from(a,(v,i)=>i?(l*(l+1)/(i*i)+v)/12:0));
 function phase(k,l){
   const f=factors[l],q=(k*h)**2,d=q/12;
   const b=(a[0]-q)/(2*(2*l+3));
   let prev=1+b,u=2**(l+1)*(1+4*b);
   for(let i=2;i<=n;i++){
     const next=((2+10*(f[i]-d))*u-(1-f[i-1]+d)*prev)/(1-f[i+1]+d);
     prev=u;u=next;
   }
   const [j0,y0]=basis(l,k*h*n),[j1,y1]=basis(l,k*h*(n+1));
   return Math.atan2(u*j0-prev*j1,u*y0-prev*y1);
 }
 function cross(k,firstPhase){
   if(!(Number.isFinite(k)&&k>0&&k*cut<=8))throw RangeError("Неверный волновой вектор.");
   if(firstPhase!==undefined&&!Number.isFinite(firstPhase))throw RangeError("Неверная s-фаза.");
   let prev=firstPhase??phase(k,0),sum=0;
   for(let l=0;l<=lmax;l++){
     const next=phase(k,l+1);
     sum+=(l+1)*Math.sin(next-prev)**2;
     prev=next;
   }
   return 4*Math.PI*sum/(k*k);
 }
 return {cross,phase,h};
}
function calculator(rows,settings={}){
 const V=profiles(rows,settings),kernels=new Map();
 function rate(hole,mass,k,phases){
   const id=(hole?"p":"n")+mass;
   if(!kernels.has(id))kernels.set(id,species.map(key=>radial(V[key],mass,hole,settings)));
   const [vo,vo2,oi]=kernels.get(id);
   return {vo:vo.cross(k,phases?.vo),vo2:vo2.cross(k,phases?.vo2),oi:oi.cross(k,phases?.oi)};
 }
 return {rate,V};
}
module.exports={kinetic,species,profiles,basis,radial,calculator};
