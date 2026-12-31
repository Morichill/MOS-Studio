"use strict";
// Ensemble dynamics in (x,z,px,py,pz,band). A constant field and
// instantaneous collision rate are used over each free-flight substep.
// Momentum is integrated exactly in that field, displacement at midpoint.
const {vec}=require("./physics.js");
const V=require("./valleys.js"),{hash}=require("./inject.js");
function particles(device,cfg,tables){
 const {g,p,field}=device;
 const {r,L,nz,nx,k,x,z,ions,j0,thickness}=g;
 const dx=vec(nx),dz=vec(nz);
 for(let i=1;i<nx;i++)dx[i-1]=1/(x[i]-x[i-1]);
 for(let j=1;j<nz;j++)dz[j-1]=1/(z[j]-z[j-1]);
 const gate=1/g.gx,access=1/g.ax,top=1/g.az,bottom=1/g.bz,depth=p.junction_nm;
 const M=cfg.capacity;
 const X=vec(M),Z=vec(M),PX=vec(M),PY=vec(M),PZ=vec(M),W=vec(M);
 const tau=vec(M),start=vec(M),band=new Uint8Array(M),state=new Uint32Array(M);
 const A=new Int32Array(M),tx=vec(M),tz=vec(M),cell=new Int32Array(M);
 const xvel=Float64Array.from(V.bands,b=>b.vx),zvel=Float64Array.from(V.bands,b=>b.vz);
 const n=vec(k),h=vec(k),charge=vec(k);
 const log={flights:0,acoustic:0,g:0,f:0,optical:0,impurity:0,absorbed:0,emitted:0,
   diffuse:0,specular:0,upperTable:0,max_eV:0,maxFlight_nm:0,
   added_eV:0,removed_eV:0,work_eV:0,phonon_eV:0,nullEvents:0,
   inN:0,inH:0,outN:0,outH:0};
 let count=0,rng=0;
 const sourceExit=vec(2);
 function rand(){
   rng=(rng+0x9e3779b9)|0;
   return (hash(rng)+.5)/4294967296;
 }
 function locate(i){
   const u=X[i],v=Z[i];
   // Cell containing the particle (dopants) and lower centre of the
   // interpolation rectangle (force and charge use identical weights).
   let a=u<-L?((u+r)*access)|0:u>=L?nx-p.access+(((u-L)*access)|0):p.access+(((u+L)*gate)|0);
   let b=v<depth?(v*top)|0:j0+(((v-depth)*bottom)|0);
   a=Math.min(a,nx-1);b=Math.min(b,nz-1);
   cell[i]=a*nz+b;
   if(x[a]>u)a--;if(z[b]>v)b--;
   a=Math.max(0,Math.min(nx-2,a));b=Math.max(0,Math.min(nz-2,b));
   A[i]=a*nz+b;
   tx[i]=Math.max(0,Math.min(1,(u-x[a])*dx[a]));
   tz[i]=Math.max(0,Math.min(1,(v-z[b])*dz[b]));
 }
 function add(u,v,m,w,seed,elapsed){
   if(count===M)throw Error("Particle capacity exceeded");
   const i=count++;
   X[i]=u;Z[i]=v;W[i]=w;PX[i]=m.px;PY[i]=m.py;PZ[i]=m.pz;band[i]=m.band;
   rng=seed;tau[i]=-Math.log(rand());state[i]=rng;start[i]=elapsed;
   const e=V.energy(m.px*m.px+m.py*m.py+m.pz*m.pz,m.band<6?.5:0);
   log.added_eV+=w*e;
   if(m.band<6)log.inN+=w;else log.inH+=w;
   locate(i);
 }
 function remove(i){
   const j=--count;
   X[i]=X[j];Z[i]=Z[j];W[i]=W[j];PX[i]=PX[j];PY[i]=PY[j];PZ[i]=PZ[j];
   band[i]=band[j];start[i]=start[j];tau[i]=tau[j];state[i]=state[j];
   A[i]=A[j];tx[i]=tx[j];tz[i]=tz[j];cell[i]=cell[j];
 }
 function deposit(){
   n.fill(0);h.fill(0);
   for(let i=0;i<count;i++){
     const a=A[i],w=W[i],left=w*(1-tx[i]),right=w*tx[i],v=tz[i],arr=band[i]<6?n:h;
     arr[a]+=left*(1-v);arr[a+1]+=left*v;
     arr[a+nz]+=right*(1-v);arr[a+nz+1]+=right*v;
   }
   for(let a=0;a<k;a++)charge[a]=h[a]-n[a];
   return charge;
 }
 function interpolate(values,a,u,v){
   return (1-u)*((1-v)*values[a]+v*values[a+1])+u*((1-v)*values[a+nz]+v*values[a+nz+1]);
 }
 function randomDirection(i,magnitude){
   const cos=2*rand()-1,trans=magnitude*Math.sqrt(1-cos*cos),phi=rand()*2*Math.PI;
   PX[i]=trans*Math.cos(phi);PY[i]=trans*Math.sin(phi);PZ[i]=magnitude*cos;
 }
 // Rotate in the scaled ellipsoid. The reference axis is selected away
 // from the poles to avoid dividing by a vanishing transverse momentum.
 function deflect(i,ratio,p2){
   if(!p2)return;
   const u=rand(),cos=1-2*u/(1+ratio*(1-u)),phi=2*Math.PI*rand();
   const s=Math.sqrt(Math.max(0,1-cos*cos)),a=s*Math.cos(phi),b=s*Math.sin(phi);
   const length=Math.sqrt(p2),xx=PX[i],yy=PY[i],zz=PZ[i];
   const r2=xx*xx+yy*yy;
   if(r2<1e-20*p2){PX[i]=length*a;PY[i]=length*b;PZ[i]=zz*cos;return}
   const r=Math.sqrt(r2),f=(zz*a/r),t=length*b/r;
   PX[i]=xx*(cos+f)-yy*t;PY[i]=yy*(cos+f)+xx*t;PZ[i]=zz*cos-r*a;
 }
 function scatter(i,e,p2,t,bin,rate){
   const value=rand()*rate;
   if(value>=t.rates[bin]){
     deflect(i,t.angle[bin],p2);log.impurity++;return;
   }
   const offset=bin*t.stride;
   let j=0;
   while(j+1<t.stride&&value>=t.cumulative[offset+j])j++;
   const c=t.channels[j],final=e+c.delta;
   if(final<0){log.nullEvents++;return} // rounding near emission threshold
   if(c.kind==="g")band[i]^=1;
   else if(c.kind==="f")band[i]=V.otherValley(band[i],rand());
   else if(c.kind==="optical")band[i]=c.target;
   log[c.kind]++;
   if(c.delta<0)log.emitted++;else if(c.delta>0)log.absorbed++;
   log.phonon_eV-=c.delta*W[i];
   randomDirection(i,Math.sqrt(V.gamma(final,band[i]<6?.5:0)));
 }
 function wall(i,vertical,side){
   if(cfg.diffuse>0&&rand()<cfg.diffuse){
     const u=rand(),phi=2*Math.PI*rand();
     const p2=PX[i]**2+PY[i]**2+PZ[i]**2;
     const normal=side*Math.sqrt(p2*u),trans=Math.sqrt(p2*(1-u));
     const tangent=trans*Math.sin(phi);
     PX[i]=vertical?tangent:normal;PZ[i]=vertical?normal:tangent;PY[i]=trans*Math.cos(phi);
     log.diffuse++;
   }else{
     if(vertical)PZ[i]=-PZ[i];else PX[i]=-PX[i];
     log.specular++;
   }
 }
 const invStep=1/tables[0].step;
 // Symmetric field impulsions around a force-free Boltzmann step.
 // This second integrator is kept separate from move() to provide a
 // controlled comparison with the frozen-force discretisation.
 const split=cfg.integrator==="split";
 const binary=cfg.pairs==="mobile"||cfg.pairs==="electrons"?
   require("./coulomb.js").gas({PX,PY,PZ,cell,band,W},device,cfg,log):null;
 function impulse(i,interval,vector){
   const b=band[i],a=A[i],u=tx[i],v=tz[i],alpha=b<6?.5:0;
   const scale=(b<6?-.25:.25)*interval;
   const e0=V.energy(PX[i]*PX[i]+PY[i]*PY[i]+PZ[i]*PZ[i],alpha);
   PX[i]+=xvel[b]*scale*interpolate(vector.ex,a,u,v);
   PZ[i]+=zvel[b]*scale*interpolate(vector.ez,a,u,v);
   const e1=V.energy(PX[i]*PX[i]+PY[i]*PY[i]+PZ[i]*PZ[i],alpha);
   log.work_eV+=W[i]*(e1-e0);log.max_eV=Math.max(log.max_eV,e1);
 }
 // Within the transport operator velocity and hazard are constant
 // until an event. Traverse voxel faces as well as electrode and oxide
 // interfaces. The optical depth survives a face crossing unchanged
 // apart from the hazard accumulated on the travelled segment.
 function traverse(i,dt,into){
   let left=start[i]>0?start[i]:dt;
   impulse(i,left,field);
   let ix=(cell[i]/nz)|0,iz=cell[i]%nz;
   rng=state[i];
   let trials=0;
   do{
     if(++trials>256)throw Error("Too many interface events. Decrease dt_fs");
     const b=band[i],t=tables[b],alpha=b<6?.5:0;
     const px=PX[i],py=PY[i],pz=PZ[i],p2=px*px+py*py+pz*pz;
     const e=V.energy(p2,alpha),bin=Math.min(t.last,Math.round(e*invStep));
     if(e>4)log.upperTable++;
     const rate=t.rates[bin]+t.imp[bin]*ions[ix*nz+iz];
     const flight=rate===0?Infinity:tau[i]/rate;
     const scale=1/(1+2*alpha*e);
     const vx=xvel[b]*px*scale,vz=zvel[b]*pz*scale;
     const sideX=vx<0?-1:1,sideZ=vz<0?-1:1;
     const bx=g.X[ix+(vx>0?1:0)],bz=g.Z[iz+(vz>0?1:0)];
     const sx=vx===0?Infinity:Math.max(0,(bx-X[i])/vx);
     const sz=vz===0?Infinity:Math.max(0,(bz-Z[i])/vz);
     const duration=Math.min(left,flight,sx,sz);
     X[i]=sx===duration?bx:X[i]+vx*duration;
     Z[i]=sz===duration?bz:Z[i]+vz*duration;
     log.flights++;
     log.maxFlight_nm=Math.max(log.maxFlight_nm,Math.max(Math.abs(vx),Math.abs(vz))*duration);
     tau[i]=Math.max(0,tau[i]-rate*duration);
     left-=duration;
     if(duration===sx){
       const next=ix+sideX;
       if(next>=0&&next<nx)ix=next;
       else if(Z[i]<depth){
         const terminal=sideX<0?0:1;
         into[terminal]+=(b<6?1:-1)*W[i];log.removed_eV+=W[i]*e;
         if(terminal===0)sourceExit[b<6?0:1]+=W[i];
         if(b<6)log.outN+=W[i];else log.outH+=W[i];
         return false;
       }else wall(i,false,-sideX);
     }
     if(duration===sz){
       const next=iz+sideZ;
       if(next>=0&&next<nz)iz=next;
       else wall(i,true,-sideZ);
     }
     if(duration===flight){
       scatter(i,e,p2,t,bin,rate);
       tau[i]=-Math.log(rand());
     }
   }while(left>1e-15);
   state[i]=rng;
   locate(i);
   return true;
 }
 function finishStep(dt,vector=field){
   if(split)for(let i=0;i<count;i++){
     impulse(i,start[i]>0?start[i]:dt,vector);
     start[i]=0;
   }
   if(binary)binary(count,dt);
 }
 function move(i,dt,into){
   const id=band[i],sgn=id<6?-1:1,alpha=id<6?.5:0;
   const a=A[i],u=tx[i],v=tz[i];
   const fx=sgn*.5*interpolate(field.ex,a,u,v),fz=sgn*.5*interpolate(field.ez,a,u,v);
   let left=start[i]>0?start[i]:dt;
   start[i]=0;
   rng=state[i];
   let trials=0;
   do {
     if(++trials>128)throw Error("Too many subflights. Decrease dt_fs");
     const b=band[i],t=tables[b],px=PX[i],py=PY[i],pz=PZ[i];
     const e=V.energy(px*px+py*py+pz*pz,alpha);
     const bin=Math.min(t.last,Math.round(e*invStep));
     if(e>4)log.upperTable++;
     const rate=t.rates[bin]+t.imp[bin]*ions[cell[i]];
     const collide=rate*left>=tau[i],duration=collide?tau[i]/rate:left;
     const cx=xvel[b],cz=zvel[b],kx=cx*fx*duration,kz=cz*fz*duration;
     const mx=px+.5*kx,mz=pz+.5*kz;
     const step=duration/Math.sqrt(1+4*alpha*(mx*mx+py*py+mz*mz));
     const ux=cx*mx*step,uz=cz*mz*step;
     const x1=X[i]+ux,z1=Z[i]+uz;
     let exit=-1,part=1;
     if(Math.abs(x1)>=r){
       const face=x1<0?-r:r,ratio=(face-X[i])/ux;
       let hit=Z[i]+uz*ratio;
       if(hit<0)hit=-hit;else if(hit>thickness)hit=2*thickness-hit;
       if(hit<depth){exit=x1<0?0:1;part=Math.max(0,Math.min(1,ratio))}
     }
     PX[i]+=kx*part;PZ[i]+=kz*part;
     const p2=PX[i]*PX[i]+py*py+PZ[i]*PZ[i],end=V.energy(p2,alpha);
     log.work_eV+=W[i]*(end-e);log.max_eV=Math.max(log.max_eV,end);
     log.maxFlight_nm=Math.max(log.maxFlight_nm,Math.max(Math.abs(ux),Math.abs(uz))*part);
     log.flights++;
     if(exit>=0){
       into[exit]-=sgn*W[i];log.removed_eV+=W[i]*end;
       if(!exit)sourceExit[sgn<0?0:1]+=W[i];
       if(sgn<0)log.outN+=W[i];else log.outH+=W[i];
       return false;
     }
     X[i]=x1;Z[i]=z1;
     if(Math.abs(x1)>=r){
       X[i]=(x1<0?-2:2)*r-x1;wall(i,false,x1<0?1:-1);
     }
     if(z1<0||z1>thickness){
       Z[i]=z1<0?-z1:2*thickness-z1;wall(i,true,z1<0?1:-1);
       if(Z[i]<0||Z[i]>thickness)throw Error("Flight crosses two interfaces. Decrease dt_fs");
     }
     if(collide){
       scatter(i,end,p2,t,bin,rate);
       tau[i]=-Math.log(rand());
     }else tau[i]-=rate*duration;
     left-=duration;
   }while(left>1e-15);
   state[i]=rng;
   locate(i);
   return true;
 }
 function advance(dt,into){
   sourceExit.fill(0);
   for(let i=0;i<count;){
     if(split?traverse(i,dt,into):move(i,dt,into))i++;else remove(i);
   }
   return deposit();
 }
 function moments(){
   let vx=0,vz=0,sum=0,energy=0;
   for(let i=0;i<count;i++){
     const b=band[i],w=W[i],alpha=b<6?.5:0;
     const e=V.energy(PX[i]*PX[i]+PY[i]*PY[i]+PZ[i]*PZ[i],alpha);
     const f=w/(1+2*alpha*e);
     vx+=f*xvel[b]*PX[i];vz+=f*zvel[b]*PZ[i];energy+=w*e;sum+=w;
   }
   return {vx:vx/(sum||1),vz:vz/(sum||1),energy:energy/(sum||1),sum};
 }
 function summary(){
   const populations=Array.from({length:8},()=>0),kinetic=vec(8);
   let electrons=0,holes=0,kinetic_eV=0;
   for(let i=0;i<count;i++){
     const b=band[i],w=W[i],energy=w*V.energy(PX[i]**2+PY[i]**2+PZ[i]**2,b<6?.5:0);
     populations[b]+=w;kinetic[b]+=energy;kinetic_eV+=energy;
     if(b<6)electrons+=w;else holes+=w;
   }
   return {count,electrons,holes,populations,kinetic:Array.from(kinetic),kinetic_eV,...log,
     residualN:log.inN-log.outN-electrons,residualH:log.inH-log.outH-holes,
     residual_eV:log.added_eV+log.work_eV-log.removed_eV-log.phonon_eV-kinetic_eV};
 }
 // Deposit kinetic moments with exactly the same shape function as the
 // mobile charge. Never draw random numbers while observing the bank.
 function kineticMap(){
   const kineticN=vec(k),kineticH=vec(k),flowN=vec(k),flowH=vec(k);
   const width=.05,nBins=81;
   const spectrum=Array.from({length:nBins},(_,j)=>({from_eV:j*width,
     to_eV:j+1===nBins?null:(j+1)*width,N:0,H:0,energyN_eV:0,energyH_eV:0}));
   for(let i=0;i<count;i++){
     const b=band[i],neg=b<6,alpha=neg?.5:0,w=W[i];
     const energy=V.energy(PX[i]**2+PY[i]**2+PZ[i]**2,alpha);
     const vx=xvel[b]*PX[i]/(1+2*alpha*energy);
     const bin=spectrum[Math.min(nBins-1,Math.floor(energy/width))];
     if(neg){bin.N+=w;bin.energyN_eV+=w*energy}
     else{bin.H+=w;bin.energyH_eV+=w*energy}
     const heat=neg?kineticN:kineticH,flow=neg?flowN:flowH;
     for(let u=0;u<2;u++)for(let v=0;v<2;v++){
       const a=A[i]+u*nz+v,part=w*(u?tx[i]:1-tx[i])*(v?tz[i]:1-tz[i]);
       heat[a]+=part*energy;flow[a]+=part*vx;
     }
   }
   return {kineticN,kineticH,flowN,flowH,spectrum};
 }
 return {add,deposit,advance,finishStep,summary,moments,kineticMap,sourceExit,log,n,h,charge,size:()=>count};
}
module.exports={particles};
