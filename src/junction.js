"use strict";
// Cross-section of a silicon n-channel device. x runs from S to D and z
// into Si. Units inside the finite volumes: nm, ps, N0=10^18 cm^-3, VT.
// Electron and hole densities are independent unknowns (not excess pairs).
const {q,kB,e0,vec}=require("./physics.js");
const eps=11.7*e0/100;
const defaults={
 channel:"n",stack:"soi",body:"floating",gate_nm:600,width_um:3,extension_nm:180,junction_nm:48,
 film_nm:120,box_nm:145,bulk_nm:800,oxide_nm:6,gradient_nm:12,dielectric:3.9,
 acceptors_cm3:8e16,donors_cm3:1.6e18,work_V:-.72,fixed_cm2:1e10,interface_cm2:1e10,
 backInterface_cm2:0,volume_cm3:0,temperature_K:300,gate_V:.55,drain_V:.5,body_V:0,back_V:0,wellDepth_nm:0,
 mobility_n:340,mobility_p:130,speed_n:1e7,speed_p:8e6,scatter_cm3:3e17,scatter_cm2:1e12,
 srh_ns:20,auger_cm6:3.8e-31,radiative_cm3:1e-14,tie_ps:25,
 level_eV:0,sigma_n:1e-15,sigma_p:1e-15,thermalSpeed:1e7,
 nx:20,access:6,nz:16
};
const ranges={
 gate_nm:[40,3000],width_um:[.05,500],extension_nm:[25,1000],junction_nm:[5,500],
 film_nm:[10,1500],box_nm:[5,2000],bulk_nm:[80,120000],oxide_nm:[1,100],gradient_nm:[1,100],
 dielectric:[2,35],acceptors_cm3:[1e14,2e18],donors_cm3:[2e16,2e19],
 work_V:[-1.6,.5],fixed_cm2:[-2e12,2e12],interface_cm2:[0,2e12],backInterface_cm2:[0,2e12],
 volume_cm3:[0,1e18],temperature_K:[250,450],gate_V:[-1.5,2.4],drain_V:[0,2],body_V:[-1,.25],
 back_V:[-5,5],wellDepth_nm:[0,120000],mobility_n:[10,1800],mobility_p:[5,650],speed_n:[1e6,1e8],speed_p:[1e6,1e8],
 scatter_cm3:[1e14,1e22],scatter_cm2:[1e10,1e15],srh_ns:[.01,1e5],auger_cm6:[0,1e-28],
 radiative_cm3:[0,1e-9],tie_ps:[.1,1e6],level_eV:[-.45,.45],
 sigma_n:[1e-20,1e-11],sigma_p:[1e-20,1e-11],thermalSpeed:[1e5,1e8],
 nx:[6,120],access:[2,32],nz:[6,60]
};
function checked(raw,base,bounds,choices,label){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid "+label);
 const p={...base,...raw};
 for(const [key,value] of Object.entries(p)){
   if(Object.hasOwn(base,key)){
     if(Object.hasOwn(choices,key)){if(choices[key].includes(value))continue}
     else if(Object.hasOwn(bounds,key)&&Number.isFinite(value)&&value>=bounds[key][0]&&value<=bounds[key][1])continue;
   }
   throw Error("Invalid "+label+"."+key);
 }
 return p;
}
function settings(raw={}){
 const p=checked(raw,defaults,ranges,{channel:["n"],stack:["soi","bulk"],body:["floating","tied"]},"device");
 if(p.stack==="bulk"){
   if(raw.body==="floating")throw Error("Bulk needs an ohmic substrate");
   p.body="tied";
 }
 if(![p.nx,p.access,p.nz].every(Number.isInteger)||p.donors_cm3<=p.acceptors_cm3||
    p.gradient_nm>=Math.min(p.gate_nm/4,p.extension_nm/2)||
    (p.wellDepth_nm>0&&(p.stack!=="bulk"||p.wellDepth_nm>p.bulk_nm))||
   (p.stack==="soi"?p.junction_nm>p.film_nm:p.junction_nm>=p.bulk_nm)||
    (p.nx+2*p.access)*p.nz>7500)throw Error("Invalid junction, doping or mesh");
 return p;
}
function makeGrid(p){
 const nx=p.nx+2*p.access,nz=p.nz,k=nx*nz;
 const thickness=p.stack==="soi"?p.film_nm:p.bulk_nm;
 const X=vec(nx+1),Z=vec(nz+1),x=vec(nx),z=vec(nz),dx=vec(nx),dz=vec(nz);
 const area=vec(k),dop=vec(k);
 // Faces at both gate edges. Cluster in the channel near both junctions.
 for(let i=0;i<=p.nx;i++){
   const u=2*i/p.nx-1;
   X[p.access+i]=.5*p.gate_nm*(.35*u+.65*Math.sin(Math.PI*u/2));
 }
 for(let i=1;i<=p.access;i++){
   const v=i/p.access;
   X[nx-p.access+i]=.5*p.gate_nm+p.extension_nm*(.4*v+.6*v*v);
   X[p.access-i]=-X[nx-p.access+i];
 }
 // Piecewise exponential spacing with an exact face at junction depth.
 const through=p.junction_nm===thickness;
 const j0=through?nz:Math.max(3,Math.min(nz-2,Math.round(nz*Math.log1p(p.junction_nm/5)/Math.log1p(thickness/5))));
 for(let j=0;j<=j0;j++)Z[j]=5*Math.expm1(j*Math.log1p(p.junction_nm/5)/j0);
 Z[j0]=p.junction_nm;
 for(let j=j0+1;j<=nz;j++)
    Z[j]=p.junction_nm+30*Math.expm1((j-j0)*Math.log1p((thickness-p.junction_nm)/30)/(nz-j0));
 Z[nz]=thickness;
 for(let j=0;j<nz;j++){z[j]=.5*(Z[j]+Z[j+1]);dz[j]=Z[j+1]-Z[j]}
 for(let i=0;i<nx;i++){
   x[i]=.5*(X[i]+X[i+1]);dx[i]=X[i+1]-X[i];
   const edge=(Math.abs(x[i])-.5*p.gate_nm)/p.gradient_nm;
   for(let j=0;j<nz;j++){
     const a=i*nz+j;
     const reach=through?Infinity:(p.junction_nm-z[j])/p.gradient_nm;
     const donor=.25*(1+Math.tanh(edge))*(1+Math.tanh(reach));
     dop[a]=(p.donors_cm3*donor-p.acceptors_cm3)*1e-18;
     area[a]=dx[i]*dz[j];
   }
 }
 return {nx,nz,k,X,Z,x,z,dx,dz,area,dop,j0,thickness};
}
// Bernoulli function and derivative, including the flat-band limit.
function bern(x){
 if(Math.abs(x)<.01){
   const t=x*x;
   return 1-.5*x+t*(1/12+t*(-1/720+t/30240));
 }
 return x/Math.expm1(x);
}
function derivative(x,b){
 if(Math.abs(x)<.01)return -.5+x*(1/6+x*x*(-1/180+x*x/5040));
 return b*((1-b)/x-1);
}
// No fill outside half-bandwidth in Gaussian elimination without pivoting.
// Each row holds a full lower and upper band, indexed by column minus row.
function solveBand(matrix,b,half,extra=null){
 const n=b.length,w=2*half+1;
 for(let i=0,ii=half;i<n;i++,ii+=w){
   const diag=matrix[ii],end=Math.min(half,n-1-i);
   if(!Number.isFinite(diag)||Math.abs(diag)<1e-34)throw Error("Singular device Jacobian");
   const inv=1/diag;
   for(let d=1,j=ii+w-1;d<=end;d++,j+=w-1){
     const m=matrix[j]*inv;
     if(!m)continue;
     b[i+d]-=m*b[i];
     if(extra)extra[i+d]-=m*extra[i];
     for(let l=1;l<=end;l++)matrix[j+l]-=m*matrix[ii+l];
   }
 }
 for(let i=n-1;i>=0;i--){
   let v=b[i];
   const j=i*w+half,end=Math.min(half,n-1-i);
   for(let l=1;l<=end;l++)v-=matrix[j+l]*b[i+l];
   b[i]=v/matrix[j];
   if(extra){
     let u=extra[i];
     for(let l=1;l<=end;l++)u-=matrix[j+l]*extra[i+l];
     extra[i]=u/matrix[j];
   }
 }
 return b;
}
function material(p){
 const V=kB*p.temperature_K/q,t=p.temperature_K,Eg=T=>1.17-4.73e-4*T*T/(T+636);
 const ni=1e-8*(t/300)**1.5*Math.exp(Eg(300)*q/(2*kB*300)-Eg(t)/(2*V));
 const n1=ni*Math.exp(p.level_eV/V),p1=ni*Math.exp(-p.level_eV/V);
 const cn=p.sigma_n*p.thermalSpeed*1e6,cp=p.sigma_p*p.thermalSpeed*1e6;
 const uBody=Math.asinh(-p.acceptors_cm3*1e-18/(2*ni));
 const scale=q*1e4/(eps*V);
 return {V,ni,n1,p1,cn,cp,uBody,scale};
}
// Occupancy and two signed capture rates per trap. The difference equals
// the rate of stored electrons. Rates are per ps and density is scaled.
function trap(m,n,h,old,inv,out){
 const {cn,cp,n1,p1}=m;
 const den=inv+cn*(n+n1)+cp*(h+p1);
 const f=(inv*old+cn*n+cp*p1)/den;
 const empty=(inv*(1-old)+cn*n1+cp*h)/den;
 const fn=cn*empty/den,fh=-cp*f/den;
 out[0]=f;out[1]=fn;out[2]=fh;
 // Eliminate large equal capture and emission terms at equilibrium.
 const rate=cn*cp*(n*h-n1*p1)/den;
 out[3]=rate+inv*cn*(n*(1-old)-n1*old)/den;
 out[4]=rate+inv*cp*(h*old-p1*(1-old))/den;
 out[5]=cn*(empty-(n+n1)*fn);out[6]=-cn*(n+n1)*fh;
 out[7]=cp*(h+p1)*fn;out[8]=cp*(f+(h+p1)*fh);
 return out;
}
module.exports={checked,settings,makeGrid,material,bern,derivative,solveBand,trap,defaults};
