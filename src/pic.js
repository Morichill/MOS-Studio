"use strict";
// Finite-volume PIC on a silicon film. Positions in nm, potentials in
// volts, sheet-integrated cell contents in signed elementary charges.
const {q,e0,vec}=require("./physics.js");
const J=require("./junction.js");
const {make}=require("./drift.js");
const Q=q*1e15; // one electron in fC
// Optional raised donor profile only at the two reservoirs. The outer
// half is a plateau, the inner half joins the access implant smoothly.
function donorAt(p,contact,distance){
 if(!contact?.contactDonors_cm3||distance>=contact.contact_nm)return p.donors_cm3;
 const u=Math.min(1,2*(1-distance/contact.contact_nm));
 return p.donors_cm3+(contact.contactDonors_cm3-p.donors_cm3)*u*u*(3-2*u);
}
function grid(p,contact){
 const nx=p.nx+2*p.access,nz=p.nz,k=nx*nz;
 const h=p.film_nm,L=p.gate_nm/2,r=L+p.extension_nm;
 const j0=h===p.junction_nm?nz:Math.max(1,Math.min(nz-1,Math.round(nz*p.junction_nm/h)));
 const X=vec(nx+1),Z=vec(nz+1),x=vec(nx),z=vec(nz),dx=vec(nx),dz=vec(nz);
 const area=vec(k),dop=vec(k),ions=vec(k);
 const gx=p.gate_nm/p.nx,ax=p.extension_nm/p.access,az=p.junction_nm/j0;
 const bz=j0===nz?az:(h-p.junction_nm)/(nz-j0);
 for(let i=0;i<=nx;i++){
   X[i]=i<p.access?-r+i*ax:i>nx-p.access?r-(nx-i)*ax:-L+(i-p.access)*gx;
 }
 for(let j=0;j<=nz;j++)Z[j]=j<j0?j*az:p.junction_nm+(j-j0)*bz;
 for(let j=0;j<nz;j++){z[j]=.5*(Z[j]+Z[j+1]);dz[j]=Z[j+1]-Z[j]}
 for(let i=0;i<nx;i++){
   x[i]=.5*(X[i]+X[i+1]);dx[i]=X[i+1]-X[i];
   const edge=.5*(1+Math.tanh((Math.abs(x[i])-L)/p.gradient_nm));
   const donor=donorAt(p,contact,r-Math.abs(x[i]));
   for(let j=0;j<nz;j++){
     const a=i*nz+j;
     const reach=j0===nz?1:.5*(1+Math.tanh((p.junction_nm-z[j])/p.gradient_nm));
     const n=donor*edge*reach;
     dop[a]=(n-p.acceptors_cm3)*1e-18;
     ions[a]=(n+p.acceptors_cm3)*1e-18;
     area[a]=dx[i]*dz[j];
   }
 }
 return {nx,nz,k,X,Z,x,z,dx,dz,area,dop,ions,j0,thickness:h,L,r,gx,ax,az,bz};
}
// LDL^T once per device. A lower entry A[i,i-j] is stored at i*(m+1)+j.
// Back-substitution touches contiguous slices of the factor.
function factor(A,n,m){
 const w=m+1;
 for(let i=0;i<n;i++){
   const ix=i*w;
   for(let j=Math.min(i,m);j>0;j--){
     const iy=ix-j*w;
     let value=A[ix+j];
     for(let l=j+1;l<=Math.min(i,m);l++)value-=A[ix+l]*A[iy+l-j]*A[ix-l*w];
     A[ix+j]=value/A[iy];
     A[ix]-=value*A[ix+j];
   }
   if(!(A[ix]>0))throw Error("Non-positive Poisson pivot");
 }
 const inverse=vec(n);
 for(let i=0;i<n;i++)inverse[i]=1/A[i*w];
 return function solve(b){
   for(let i=1;i<n;i++){
     let value=b[i];
     const offset=i*w,end=i<m?i:m;
     for(let j=1;j<=end;j++)value-=A[offset+j]*b[i-j];
     b[i]=value;
   }
   for(let i=0;i<n;i++)b[i]*=inverse[i];
   for(let i=n-1;i>=0;i--){
     const value=b[i],offset=i*w,end=i<m?i:m;
     for(let j=1;j<=end;j++)b[i-j]-=A[offset+j]*value;
   }
   return b;
 };
}
function poisson(p,g,dc,nt){
 const {nx,nz,k,dx,dz,x,z,area,dop,j0}=g;
 const {uBody,V,ni}=J.material(p);
 const alpha=q/(11.7*e0*p.width_um*1e-6);
 const w=nz+1,A=vec(k*w),fixed=vec(k),potential=vec(k),ex=vec(k),ez=vec(k);
 const edges=[[],[],[],[]],rhs=Array.from({length:4},()=>vec(k));
 const plate=uBody*V+p.gate_V-p.work_V+p.fixed_cm2*q*1e4*p.oxide_nm*1e-9/(p.dielectric*e0);
 const box=uBody*V+p.back_V;
 const gateGap=.5*dz[0]+11.7*p.oxide_nm/p.dielectric;
 const backGap=.5*dz[nz-1]+11.7*p.box_nm/3.9;
 const contacts=vec(k);
 function terminal(a,t,c,v){
   A[a*w]+=c;fixed[a]+=c*v;edges[t].push({a,c,v});rhs[t][a]+=c;
 }
 function edge(a,d,c){
   A[w*a]+=c;A[w*(a-d)]+=c;A[w*a+d]-=c;
 }
 for(let i=0;i<nx;i++){
   for(let j=0;j<nz;j++){
     const a=i*nz+j;
     fixed[a]+=alpha*area[a]*p.width_um*(dop[a]-nt[a]*dc.f[a]);
     if(i)edge(a,nz,dz[j]/(x[i]-x[i-1]));
     if(j)edge(a,1,dx[i]/(z[j]-z[j-1]));
     if((i===0||i===nx-1)&&j<j0){
       const t=i===0?0:1;
       contacts[a]=V*Math.asinh(dop[a]/(2*ni))+t*p.drain_V;
       terminal(a,t,2*dz[j]/dx[i],contacts[a]);
     }
   }
   if(i>=p.access&&i<nx-p.access)terminal(i*nz,2,dx[i]/gateGap,plate);
   terminal((i+1)*nz-1,3,dx[i]/backGap,box);
 }
 const solve=factor(A,k,nz);
 const weights=rhs.map(b=>solve(b.slice()));
 const capacitance=edges.map((row,t)=>weights.map((wt,u)=>
   row.reduce((sum,b)=>sum+b.c*((t===u?1:0)-wt[b.a]),0)*Q/alpha));
 const staticV=solve(fixed.slice());
 const terminalQ=vec(4);
 function update(charge,sourceV=0){
   const ps=weights[0];
   for(let a=0;a<k;a++)potential[a]=charge[a]*alpha;
   solve(potential);
   for(let a=0;a<k;a++)potential[a]+=staticV[a]+sourceV*ps[a];
   for(let t=0;t<4;t++){
     let v=0;
     const list=edges[t];
     for(let b=0;b<list.length;b++){
       const e=list[b];v+=e.c*(e.v+(t===0?sourceV:0)-potential[e.a]);
     }
     terminalQ[t]=v/alpha;
   }
   gradient(sourceV);
   return terminalQ;
 }
 function gradient(sourceV){
   for(let i=0;i<nx;i++){
     const top=i>=p.access&&i<nx-p.access;
     for(let j=0;j<nz;j++){
       const a=i*nz+j,v=potential[a];
       const l=i?(potential[a-nz]-v)/(x[i]-x[i-1]):j<j0?(contacts[a]+sourceV-v)*2/dx[i]:0;
       const r=i<nx-1?(v-potential[a+nz])/(x[i+1]-x[i]):j<j0?(v-contacts[a])*2/dx[i]:0;
       const u=j?(potential[a-1]-v)/(z[j]-z[j-1]):top?(plate-v)/gateGap:0;
       const d=j<nz-1?(v-potential[a+1])/(z[j+1]-z[j]):(v-box)/backGap;
       ex[a]=.5*(l+r);ez[a]=.5*(u+d);
     }
   }
 }
 // The small-signal capacitance in fF maps an imposed electrode voltage
 // increment to the change in *metal* charge, with the particles fixed.
 function shiftSource(delta,sourceV){
   for(let a=0;a<k;a++)potential[a]+=delta*weights[0][a];
   for(let t=0;t<4;t++)terminalQ[t]+=capacitance[t][0]*delta/Q;
   gradient(sourceV);
 }
 return {potential,ex,ez,terminalQ,capacitance,weights,update,shiftSource,alpha};
}
function prepare(p,contact){
 const g=grid(p,contact),d=make(p,g),dc=d.dc(),field=poisson(p,g,dc,d.nt);
 const n=vec(g.k),h=vec(g.k);
 for(let a=0;a<g.k;a++){
   const count=g.area[a]*p.width_um;
   n[a]=dc.y[3*a+1]*count;h[a]=dc.y[3*a+2]*count;
 }
 return {p,g,dc,n,h,nt:d.nt,field};
}
module.exports={grid,factor,poisson,prepare,donorAt,Q};
