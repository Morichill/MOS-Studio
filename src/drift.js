"use strict";
// Coupled Poisson, electron/hole Scharfetter-Gummel and localized
// acceptor states. Metal currents are positive INTO the device.
const {q,vec}=require("./physics.js");
const J=require("./junction.js");
const terms=["S","D","G","B"];
function make(p,g=J.makeGrid(p),changes={}){
 const {nx,nz,k,x,z,dx,dz,area,dop,j0}=g;
 const m=J.material(p),{V,ni,uBody,scale}=m;
 const bulk=p.stack==="bulk",tieDepth=bulk?p.wellDepth_nm:p.body==="tied"?g.thickness:0;
 // Eliminate along the shorter cross-section. Physical state and all
 // externally visible arrays stay in x-major order. Only the band matrix
 // and its right-hand sides use the permutation.
 const transverse=nx<nz;
 const half=3*Math.min(nx,nz)+2,w=half*2+1,row=w-1;
 const order=Int32Array.from({length:k},(_,a)=>3*(transverse?(a%nz)*nx+Math.floor(a/nz):a));
 const permuted=transverse?vec(3*k):null,extra=transverse?vec(3*k):null;
 const M=vec(k*3*w),R=vec(k*3),state=vec(3*k),f=vec(k),tmp=vec(9);
 const nt=vec(k),mn=vec(k),mh=vec(k),tieRate=vec(k);
 const cOx=p.dielectric*8.8541878128e-14/(p.oxide_nm*1e-7);
 const plate=vec(nx),contactU=vec(k),contactN=vec(k),contactP=vec(k);
 // N_it[cm^-2]/(dz*10^-7 cm)/10^18 = N_it*10^-11/dz.
 const under=i=>i>=p.access&&i<nx-p.access;
 for(let i=0;i<nx;i++){
   const sheet=p.interface_cm2+(changes.interface?.[i]??0);
   const shift=q*(p.fixed_cm2+(changes.oxide?.[i]??0))/cOx;
   plate[i]=uBody+(-p.work_V+shift)/V;
   for(let j=0;j<nz;j++){
     const a=i*nz+j;
     const vol=p.volume_cm3+(changes.volume?.[a]??0);
     const surface=j===0&&under(i)?sheet:(!bulk&&j===nz-1?p.backInterface_cm2:0);
     nt[a]=vol*1e-18+surface*1e-11/dz[j];
     const scatter=1+vol/p.scatter_cm3+
       (under(i)?sheet*Math.exp(-z[j]/8)/p.scatter_cm2:0)+
       (bulk?0:p.backInterface_cm2*Math.exp((z[j]-g.thickness)/8)/p.scatter_cm2);
     mn[a]=p.mobility_n/scatter;mh[a]=p.mobility_p/scatter;
     // Optional lateral path from the well to B, in parallel with the
     // ohmic substrate. Clip the last cell at the specified well depth.
     if(tieDepth>g.Z[j]&&under(i)&&dop[a]<0)
       tieRate[a]=(tieDepth>=g.Z[j+1]?1:(tieDepth-g.Z[j])/dz[j])/p.tie_ps;
     contactU[a]=Math.asinh(dop[a]/(2*ni));
     contactN[a]=ni*Math.exp(contactU[a]);contactP[a]=ni*Math.exp(-contactU[a]);
   }
 }
 const gateWeight=1/(.5*dz[0]+11.7*p.oxide_nm/p.dielectric);
 const referenceN=mn.slice(),referenceP=mh.slice();
 function thermalMobility(energy=null,h=null){
   for(let a=0;a<k;a++){
     const factor=energy?(1+energy[a]/(h.capacity*p.temperature_K))**(-h.mobilityExponent):1;
     mn[a]=referenceN[a]*factor;mh[a]=referenceP[a]*factor;
   }
 }
 const backWeight=bulk?2/dz[nz-1]:1/(.5*dz[nz-1]+11.7*p.box_nm/3.9);
 const A=1/(p.srh_ns*1e3),B=p.radiative_cm3*1e6,C=p.auger_cm6*1e24;
 const counts=p.width_um; // 10^-3 nm^-3 times W in nm
 const electron_mA=q*1e15*counts;
 const current=vec(4),charge=vec(4),en=vec(4),hp=vec(4);
 // One external circuit unknown. Its border is eliminated by solving
 // for a second right-hand side during the same band factorization.
 const column=vec(3*k),coupling=vec(3*k);
 function solveDevice(bordered=false){
   if(!transverse)return J.solveBand(M,R,half,bordered?column:null);
   for(let a=0;a<k;a++)for(let j=0;j<3;j++){
     permuted[order[a]+j]=R[3*a+j];
     if(bordered)extra[order[a]+j]=column[3*a+j];
   }
   J.solveBand(M,permuted,half,bordered?extra:null);
   for(let a=0;a<k;a++)for(let j=0;j<3;j++){
     R[3*a+j]=permuted[order[a]+j];
     if(bordered)column[3*a+j]=extra[order[a]+j];
   }
 }
 let load=null,diagonal=0,loadResidual=0,inverseStep=0;
 function connect(dc,terminal,resistance,capacitance){
   if(!["S","D"].includes(terminal)||!(resistance>0&&capacitance>=0))throw Error("Invalid load");
   const index=terms.indexOf(terminal),key=index?"drain":"source";
   load={index,key,reference:dc.bias[key]??0,offset:dc.current[index],g:1e3/resistance,c:capacitance};
 }
 let maxResidual=0,steps=0,maxNewton=0,backtracks=0;
 let electricalCharge=0,lossN=0,lossP=0,numberN=0,numberP=0,trapped=0,source=0;
 const boundary=[];
 function port(a,t,d,span,kind){
   boundary.push({a,t,d,span,kind});
 }
 for(let i=0;i<nx;i++){
   if(under(i))port(i*nz,2,1/gateWeight,dx[i],1);
   port(i*nz+nz-1,3,1/backWeight,dx[i],bulk?0:2);
 }
 for(let j=0;j<j0;j++){
   port(j,0,.5*dx[0],dz[j],0);
   port((nx-1)*nz+j,1,.5*dx[nx-1],dz[j],0);
 }
 function electrode(b,bias){
   if(b.kind===1)return plate[(b.a/nz)|0]+bias.gate/V;
   if(b.kind===2)return uBody+bias.back/V;
   return contactU[b.a]+(b.t===1?bias.drain:b.t===3?bias.body:(bias.source??0))/V;
 }
 // Obtain a zero-bias thermal equilibrium by scalar Poisson-Newton.
 // Use the same faces and trap statistics as the three-field solve.
 function equilibrium(gate=0,back=0){
   const H=nz,W=2*H+1,mat=vec(k*W),b=vec(k);
   const bias={gate,back,drain:0,body:0};
   for(let a=0;a<k;a++)state[a*3]=contactU[a];
   function edge(a,d,v){
     const idx=a*W+H;
     mat[idx]+=v;mat[idx+d-a]-=v;
     b[a]+=v*(state[a*3]-state[d*3]);
   }
   for(let it=0;it<130;it++){
     mat.fill(0);
     for(let i=0;i<nx;i++)for(let j=0;j<nz;j++){
       const a=i*nz+j,r=3*a,u=state[r],n=ni*Math.exp(u),h=ni*Math.exp(-u),s=area[a]*scale;
       state[r+1]=n;state[r+2]=h;
       const tr=J.trap(m,n,h,0,0,tmp);
       f[a]=tr[0];
       b[a]=s*(n-h-dop[a]+nt[a]*f[a]);
       mat[a*W+H]=s*(n+h+nt[a]*(tr[1]*n-tr[2]*h));
       if(i)edge(a,a-nz,dz[j]/(x[i]-x[i-1]));
       if(i+1<nx)edge(a,a+nz,dz[j]/(x[i+1]-x[i]));
       if(j)edge(a,a-1,dx[i]/(z[j]-z[j-1]));
       if(j+1<nz)edge(a,a+1,dx[i]/(z[j+1]-z[j]));
     }
     for(const v of boundary){
       const g=v.span/v.d;
       mat[v.a*W+H]+=g;b[v.a]+=g*(state[3*v.a]-electrode(v,bias));
     }
     J.solveBand(mat,b,H);
     let err=0;
     for(let a=0;a<k;a++)err=Math.max(err,Math.abs(b[a]));
     if(err<1e-11)return measure(bias);
     const weight=Math.min(1,3/err);
     for(let a=0;a<k;a++)state[3*a]-=b[a]*weight;
   }
   throw Error("Equilibrium Poisson did not converge");
 }
 // Face flux per width. The derivative includes the field dependence of
 // the symmetric high-field mobility. No transport across either oxide.
 function face(a,d,dist,span,u2,n2,p2,t){
   const r=3*a,r2=3*d,du=u2-state[r],n=state[r+1],h=state[r+2];
   const diff=span/dist,i=order[a]*w+half;
   const abs=Math.abs(du),b=J.bern(abs),bp=J.derivative(abs,b);
   const pos=du>=0;
   const fwd=pos?b+du:b,rev=pos?b:b-du;
   const df=pos?1+bp:-bp,dr=pos?bp:-1-bp;
   const un=d<0?mn[a]:2*mn[a]*mn[d]/(mn[a]+mn[d]);
   const uh=d<0?mh[a]:2*mh[a]*mh[d]/(mh[a]+mh[d]);
   const fn=un*V*1e7/(dist*p.speed_n),fh=uh*V*1e7/(dist*p.speed_p);
   const xn=1+(fn*du)**2,xh=1+(fh*du)**2;
   const dn=100*V*diff*un/Math.sqrt(xn),dh=100*V*diff*uh/Math.sqrt(xh);
   const jn=dn*(fwd*n-rev*n2),jh=dh*(rev*h-fwd*p2);
   const gn=dn*(df*n-dr*n2)-jn*du*fn*fn/xn;
   const gh=dh*(dr*h-df*p2)-jh*du*fh*fh/xh;
   R[r]-=diff*du;R[r+1]+=jn;R[r+2]+=jh;
   M[i]+=diff;M[i+row]-=gn;M[i+row+1]+=dn*fwd;M[i+2*row]-=gh;M[i+2*row+2]+=dh*rev;
   if(d<0){
     en[t]+=jn;hp[t]+=jh;charge[t]+=diff*du/scale;
     if(inverseStep&&load&&t===load.index){
       column[r]-=diff;column[r+1]+=gn;column[r+2]+=gh;
       const slope=electron_mA*(gn-gh+inverseStep*diff/scale);
       diagonal+=slope;
       coupling[r]-=slope;
       coupling[r+1]+=electron_mA*dn*fwd;
       coupling[r+2]-=electron_mA*dh*rev;
     }
     return;
   }
   const shift=order[d]-order[a],j=i+shift*w;
   R[r2]+=diff*du;R[r2+1]-=jn;R[r2+2]-=jh;
   M[i+shift]-=diff;M[i+row+shift]+=gn;M[i+row+shift+1]-=dn*rev;
   M[i+2*row+shift]+=gh;M[i+2*row+shift+2]-=dh*fwd;
   M[j]+=diff;M[j+row]-=gn;M[j+row+1]+=dn*rev;M[j+2*row]-=gh;M[j+2*row+2]+=dh*fwd;
   M[j-shift]-=diff;M[j+row-shift]+=gn;M[j+row-shift+1]-=dn*fwd;
   M[j+2*row-shift]+=gh;M[j+2*row-shift+2]-=dh*rev;
 }
 function assemble(bias,prior,inv,add){
   M.fill(0);en.fill(0);hp.fill(0);charge.fill(0);
   inverseStep=inv;loadResidual=0;
   if(inv&&load){
     column.fill(0);coupling.fill(0);
     diagonal=V*(load.g+inv*load.c);
   }
   electricalCharge=lossN=lossP=numberN=numberP=trapped=source=0;
   for(let a=0;a<k;a++){
     const r=3*a,i=order[a]*w+half,u=state[r],n=state[r+1],h=state[r+2],s=area[a];
     const tr=J.trap(m,n,h,prior?prior.f[a]:0,inv,tmp);
     f[a]=tr[0];
     const excess=n*h-ni*ni,den=n+h+2*ni;
     const rate=A/den+B+.5*C*(n+h),rec=rate*excess;
     const gr=excess*(.5*C-A/(den*den)),rn=h*rate+gr,rp=n*rate+gr;
     const rho=n-h-dop[a]+nt[a]*tr[0],generation=add?add[a]:0;
     const deltaN=prior?n-prior.y[r+1]-generation:0;
     const deltaP=prior?h-prior.y[r+2]-generation:0;
     const ln=rec+nt[a]*tr[3],lp=rec+nt[a]*tr[4];
     R[r]=s*scale*rho;R[r+1]=s*(inv*deltaN+ln);R[r+2]=s*(inv*deltaP+lp);
     M[i+1]=s*scale*(1+nt[a]*tr[1]);M[i+2]=s*scale*(-1+nt[a]*tr[2]);
     M[i+row+1]=s*(inv+rn+nt[a]*tr[5]);M[i+row+2]=s*(rp+nt[a]*tr[6]);
     M[i+2*row+1]=s*(rn+nt[a]*tr[7]);M[i+2*row+2]=s*(inv+rp+nt[a]*tr[8]);
     if(tieRate[a]){
       const reservoir=ni*Math.exp(bias.body/V-u),g=s*tieRate[a];
       const out=g*(h-reservoir);
       R[r+2]+=out;hp[3]+=out;
       M[i+2*row]+=g*reservoir;M[i+2*row+2]+=g;
     }
     electricalCharge-=rho*s;source+=generation*s;
     numberN+=s*n;numberP+=s*h;trapped+=s*nt[a]*f[a];lossN+=s*ln;lossP+=s*lp;
   }
   for(let i=0;i<nx;i++)for(let j=0;j<nz;j++){
     const a=i*nz+j;
     if(i+1<nx){
       const d=a+nz;
       face(a,d,x[i+1]-x[i],dz[j],state[3*d],state[3*d+1],state[3*d+2],-1);
     }
     if(j+1<nz){
       const d=a+1;
       face(a,d,z[j+1]-z[j],dx[i],state[3*d],state[3*d+1],state[3*d+2],-1);
     }
   }
   for(const b of boundary){
     const a=b.a,u=electrode(b,bias);
     if(!b.kind)face(a,-1,b.d,b.span,u,contactN[a],contactP[a],b.t);
     else{
       const g=b.span/b.d,v=g*(u-state[a*3]);
       charge[b.t]+=v/scale;R[a*3]-=v;M[order[a]*w+half]+=g;
     }
   }
   if(inv&&load){
     const {index:t,key,g,c,reference,offset}=load;
     loadResidual=electron_mA*(en[t]-hp[t])-offset+
       inv*(electron_mA*charge[t]-prior.charge_fC[t])+g*(bias[key]-reference)+
       inv*c*(bias[key]-(prior.bias[key]??0));
   }
 }
 function result(bias,prior,inv,it){
   const charge_fC=Array.from(charge,v=>v*electron_mA);
   const transport_mA=[],displacement_mA=[];
   let kcl=0,nOut=0,hOut=0,gauss=electricalCharge;
   for(let j=0;j<4;j++){
     transport_mA[j]=electron_mA*(en[j]-hp[j]);
     displacement_mA[j]=prior?(charge_fC[j]-prior.charge_fC[j])*inv:0;
     current[j]=transport_mA[j]+displacement_mA[j];
     kcl+=current[j];nOut+=en[j];hOut+=hp[j];gauss+=charge[j];
   }
   const i=Math.floor(nx/2)*nz;
   let nPeak=0,pPeak=0,channel=0,phi=0,sheet=0,weight=0;
   for(let a=0;a<k;a++){
     nPeak=Math.max(nPeak,state[a*3+1]);pPeak=Math.max(pPeak,state[a*3+2]);
     if(a%nz===0&&under(a/nz)){
       const width=dx[a/nz]/p.gate_nm;
       phi+=width*V*(state[a*3]-uBody);
       for(let j=0;j<nz;j++){
         const ns=state[3*(a+j)+1]*dz[j]*width;
         sheet+=ns;channel+=ns*mn[a+j];weight+=ns;
       }
     }
   }
   const ne=counts*numberN,nh=counts*numberP,occupied=counts*trapped;
   const born=counts*source;
   const lostN=inv?counts*lossN/inv:0,lostP=inv?counts*lossP/inv:0;
   const outN=inv?counts*nOut/inv:0,outP=inv?counts*hOut/inv:0;
   const errN=prior?ne-prior.ne-born+lostN+outN:0;
   const errP=prior?nh-prior.nh-born+lostP+outP:0;
   const errTrap=prior?occupied-prior.occupied-lostN+lostP:0;
   return {bias:{...bias},y:state.slice(),f:f.slice(),charge_fC,transport_mA,displacement_mA,
     current:Array.from(current),kcl_mA:kcl,loadError_mA:loadResidual,gauss_fC:gauss*electron_mA,ne,nh,occupied,
     born,lostN,lostP,outN,outP,errN,errP,errTrap,iterations:it,nPeak_cm3:nPeak*1e18,pPeak_cm3:pPeak*1e18,
     center_V:V*(state[3*i]-uBody),surface_V:phi,sheet_cm2:sheet*1e11,mu:weight>0?channel/weight:0};
 }
 function measure(bias){
   assemble(bias,null,0,null);
   return result(bias,null,0,0);
 }
 // Eliminate this device from the circuit. The scalar corrections from
 // several fingers can be added before the voltage is solved.
 function border(){
   solveDevice(true);
   let rhs=loadResidual,schur=diagonal;
   for(let i=0;i<state.length;i++){
     rhs-=coupling[i]*R[i];schur-=coupling[i]*column[i];
   }
   return {rhs,schur};
 }
 function project(delta){
   for(let i=0;i<state.length;i++)R[i]-=delta*column[i];
 }
 function correction(delta){
   let phi=Math.abs(delta),err=0;
   for(let i=0;i<state.length;i+=3){
     phi=Math.max(phi,Math.abs(R[i]));
     err=Math.max(err,Math.abs(R[i+1])/(state[i+1]+1e-9),Math.abs(R[i+2])/(state[i+2]+1e-9));
   }
   return {phi,err:Math.max(err,phi)};
 }
 function move(alpha){
   for(let i=0;i<state.length;i+=3){
     state[i]-=alpha*R[i];
     state[i+1]=Math.max(1e-40,state[i+1]-alpha*R[i+1]);
     state[i+2]=Math.max(1e-40,state[i+2]-alpha*R[i+2]);
   }
 }
 function network(dc,terminal){
   // The shared circuit contributes its own conductance and capacitance once.
   connect(dc,terminal,Infinity,0);
   return {move,begin:s=>state.set(s.y),assemble,border,
     correct(delta){project(delta);return correction(delta)},read:result};
 }
 function step(from,bias,dt=0,add=null){
   const prior=dt?from:null,inv=dt?1/dt:0;
   const coupled=dt&&load;
   if(coupled)bias={...bias,[load.key]:bias[load.key]??0};
   state.set(from.y);
   let last=Infinity;
   for(let it=1;it<=40;it++){
     assemble(bias,prior,inv,add);
     if(last<1e-8){
       maxResidual=Math.max(maxResidual,last);maxNewton=Math.max(maxNewton,it-1);steps++;
       return result(bias,prior,inv,it-1);
     }
     let delta=0;
     if(coupled){
       const {rhs,schur}=border();
       delta=rhs/schur;project(delta);
     }
     else solveDevice();
     const {phi,err}=correction(delta);
     last=err;
     if(!Number.isFinite(last))break;
     const alpha=phi>1.8?1.8/phi:1;
     if(coupled)bias[load.key]-=alpha*V*delta;
     move(alpha);
   }
   const error=Error("Device Newton failed at Vg="+bias.gate+", Vd="+bias.drain+", dt_ps="+dt+", update="+last);
   error.retry=true;throw error;
 }
 function ramp(from,bias,level=0){
   const a=from.bias;
   const delta=Math.max(...Object.keys(bias).map(k=>Math.abs(a[k]-bias[k])));
   if(delta<=.16||level>=10){
     try{return step(from,bias)}
     catch(e){if(!e.retry||level>=10)throw e}
   }
   const mid=Object.fromEntries(Object.keys(bias).map(k=>[k,.5*(bias[k]+a[k])]));
   return ramp(ramp(from,mid,level+1),bias,level+1);
 }
 const target={gate:p.gate_V,drain:p.drain_V,body:p.body_V,back:p.back_V};
 function dc(bias=target){
   const s=equilibrium(bias.gate,bias.back);
   return bias.drain===0&&bias.body===0?s:ramp(s,bias);
 }
 function evolve(from,dt,add=null,depth=0){
   if(!(dt>0&&Number.isFinite(dt))||(add&&add.length!==k))throw Error("Invalid device step");
   try{return step(from,from.bias,dt,add)}
   catch(error){
     if(!error.retry||depth>=10)throw error;
     backtracks++;
     const halfSource=add?.map(v=>.5*v);
     const mid=evolve(from,.5*dt,halfSource,depth+1);
     const next=evolve(mid,.5*dt,halfSource,depth+1);
     for(const key of ["born","lostN","lostP","outN","outP","errN","errP","errTrap","iterations"])next[key]+=mid[key];
     for(const key of ["current","transport_mA","displacement_mA"])for(let j=0;j<4;j++)next[key][j]=.5*(mid[key][j]+next[key][j]);
     next.kcl_mA=.5*(mid.kcl_mA+next.kcl_mA);
     next.loadError_mA=Math.max(Math.abs(mid.loadError_mA),Math.abs(next.loadError_mA));
     return next;
   }
 }
 function profile(s){
   return Array.from(area,(_,a)=>{
     const i=(a/nz)|0,j=a%nz;
     return {x_nm:x[i],z_nm:z[j],dx_nm:dx[i],dz_nm:dz[j],doping_cm3:dop[a]*1e18,
       potential_V:(s.y[3*a]-uBody)*V,n_cm3:s.y[a*3+1]*1e18,p_cm3:s.y[a*3+2]*1e18,
       sites_cm3:nt[a]*1e18,filled:s.f[a],mobility:mn[a]};
   });
 }
 return {target,dc,equilibrium,ramp,evolve,profile,connect,network,thermalMobility,grid:g,nt,
   stats:()=>({steps,maxResidual,maxNewton,backtracks})};
}
module.exports={make,terms};
