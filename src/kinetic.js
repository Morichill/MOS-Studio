/* Silicon: excess-energy flux, post-melt phase competition and counterpropagating
   electromagnetic characteristics. No writing thresholds enter these equations. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js"),{vec,pi,clip}=L;

// Return first and second moments of the local electric intensity divided by
// the net axial flux, referenced to lossless Si. The reflected amplitude at
// the exit of the layer is xr+i*xi. Four-point Gauss-Legendre on [0,1].
const nodes=[.069431844202974,.330009478207572,.669990521792428,.930568155797026];
const weights=[.173927422568727,.326072577431273,.326072577431273,.173927422568727];
function standing(n0,n,k,tau,phase,xr,xi){
 let first=0,second=0,back=0;
 for(let h=0;h<4;h++){
   const u=nodes[h],z=phase*u,m=Math.exp(-tau*u),c=Math.cos(z),s=Math.sin(z);
   const x=m*(xr*c-xi*s),y=m*(xr*s+xi*c),r=x*x+y*y;
   const flux=n*(1-r)+2*k*y;
   if(!(flux>0))throw Error("Неположительный поток в оптическом слое.");
   const gain=n0*((1+x)**2+y*y)/flux;
   first+=weights[h]*gain;second+=weights[h]*gain**2;back+=weights[h]*r;
 }
 return [first,second,back];
}
// Conservative flux limiter. A common reduction on each face keeps both
// off-diagonal coefficients volume-conjugate. Uses the pre-step energy.
function energyFlux(p,g){
 const D=p.hotD*1e-4,speed=p.hotV*1e6;
 const base=L.operator({...g,diff:vec(g.nz).fill(D)},false,p);
 const op={...base,low:base.low.slice(),high:base.high.slice(),left:base.left.slice(),right:base.right.slice()};
 const tmp=vec(g.k),{nr,nz}=g;
 function move(v,dt,residence){
  if(!(dt>0&&D>0))return;
  for(let i=0;i<nz;i++){
   for(let j=0;j<nr;j++){
    const a=i*nr+j;
    if(j+1<nr){
     const x=v[a],y=v[a+1],d=g.radius[j+1]-g.radius[j];
     const m=1/(1+2*D*Math.abs(y-x)/(d*speed*(x+y+1e-80)));
     const f=residence?m*(residence[a]+residence[a+1])/(2*dt):m;
     op.right[a]=base.right[a]*f;op.left[a+1]=base.left[a+1]*f;
    }
    if(i+1<nz){
     const x=v[a],y=v[a+nr],d=g.z[i+1]-g.z[i];
     const m=1/(1+2*D*Math.abs(y-x)/(d*speed*(x+y+1e-80)));
     const f=residence?m*(residence[a]+residence[a+nr])/(2*dt):m;
     op.high[a]=base.high[a]*f;op.low[a+nr]=base.low[a+nr]*f;
    }
   }
  }
  L.transport(v,g,op,dt,tmp);
 }
 return move;
}
function compete(a,unknown,oldF,f,velocity,T,dt,p){
 let made=0;
 if(f>oldF){
   const keep=(1-f)/(1-oldF);
   a*=keep;unknown*=keep;
 }else if(f<oldF){
   const solid=oldF-f;
   if(velocity===null)unknown+=solid;
   else {made=solid/(1+(p.vCrit/velocity)**p.phasePower);a+=made}
 }
 // Pseudo-first-order approximation to solid phase epitaxy over a length ell.
 const rate=4.64e6*Math.exp(-2.7*L.q/(L.kB*T))/(p.speLength*1e-9);
 const annealed=a*(-Math.expm1(-rate*dt));
 a-=annealed;
 return [a,unknown,made,annealed];
}
// Ratio suggested by two independent diffraction measurements in thin Si.
// Deliberately clamp outside 2-4e20 cm^-3. Input is in m^-3.
const slowDown=n=>1+2*clip((n-2e26)/2e26,0,1);
function bath(p,g,thermal){
 const {nr,nz,k,volume}=g,move=energyFlux(p,g);
 const a=vec(k),unknown=vec(k),peakV=vec(k),hotPeak=vec(k),fluxHeat=vec(k),old=vec(k),source=vec(k),mix=vec(k);
 const crystal=vec(k),f=thermal.liquid;
 let made=0,annealed=0,remelt=0,peakA=0,lastA=0,maxDefect=0;
 const varying=p.epLaw==="density",oldTime=varying?vec(k):null,newTime=varying?vec(k):null,remain=varying?vec(k):null;
 function exchange(hot,n,dt,e,share,tau){
   // Mean mobile times of a packet present at the start and one born uniformly
   // over the step, truncated by exponential relaxation.
   if(varying){
     for(let j=0;j<k;j++){
       const local=tau*slowDown(n[j]);
       remain[j]=Math.exp(-dt/local);
       oldTime[j]=-local*Math.expm1(-dt/local);
       newTime[j]=Math.max(0,local*(1-oldTime[j]/dt));
     }
     move(hot,dt,oldTime);move(source,dt,newTime);
   }else{
     move(hot,-tau*Math.expm1(-dt/tau));
     move(source,Math.max(0,tau*(1-share)));
   }
   for(let j=0;j<k;j++){
     const next=varying?hot[j]*remain[j]+source[j]*(oldTime[j]/dt):hot[j]*e+source[j]*share;
     const release=hot[j]+source[j]-next;
     thermal.H[j]+=release;fluxHeat[j]+=release*1e-6;
     hot[j]=next;hotPeak[j]=Math.max(hotPeak[j],next*1e-6);
   }
 }
 function advance(dt,heat){
   let total=0,speed=0,unclassified=0;
   for(let j=0;j<k;j++)mix[j]=.5*(old[j]+f[j]);
   for(let i=0;i<nz;i++)for(let j=0;j<nr;j++){
     const b=i*nr+j;
     let v=null;
     if(old[b]>f[b]){
       // Discrete area of the diffuse interface per unit volume. Radial and
       // axial one-sided variations retain an isolated molten island.
       const z=((i?Math.abs(mix[b]-mix[b-nr]):0)+(i+1<nz?Math.abs(mix[b+nr]-mix[b]):0))/(2*g.dz[i]);
       const r=pi*((j?g.R[j]*Math.abs(mix[b]-mix[b-1]):0)+(j+1<nr?g.R[j+1]*Math.abs(mix[b+1]-mix[b]):0))/g.area[j];
       const sv=Math.hypot(z,r);
       if(sv>0){v=(old[b]-f[b])/(dt*sv);peakV[b]=Math.max(v,peakV[b]);speed=Math.max(speed,v)}
     }
     if(a[b]||unknown[b]||old[b]!==f[b]){
       const [value,u,grown,regrown]=compete(a[b],unknown[b],old[b],f[b],v,p.T0+heat[b],dt,p);
       made+=grown*volume[b];annealed+=regrown*volume[b];
       if(f[b]>old[b])remelt+=(a[b]-value-regrown)*volume[b];
       a[b]=value;unknown[b]=u;total+=value*volume[b];unclassified+=u*volume[b];
     }
     crystal[b]=1-f[b]-a[b]-unknown[b];
     maxDefect=Math.max(maxDefect,-crystal[b],crystal[b]-1);
   }
   old.set(f);lastA=total;peakA=Math.max(peakA,total);
   return {amorphous_um3:total*1e18,unresolved_um3:unclassified*1e18,frontSpeed:speed};
 }
 function finish(){
   return {fields:{amorphous:a,crystal,undecided:unknown,frontSpeed:peakV,hotPeak,fluxHeat},
     formed:made*1e18,annealed:annealed*1e18,remelt:remelt*1e18,peakA:peakA*1e18,
     phaseError:Math.max(maxDefect,Math.abs(made-annealed-remelt-lastA)/Math.max(made,1e-40))};
 }
 return {source,exchange,advance,finish};
}

// Time-domain Maxwell-Drude probe. At Courant number one, E+ and E- each
// shift by one cell in the lossless reference medium. A centred current step
// scatters into both directions. The matched ports let outgoing energy leave.
function maxwell({n0,lambda,dx,size,center,width,medium}){
 const dt=n0*dx/L.c,omega=2*pi*L.c/lambda,ps=dt*1e12;
 const start=center-3.5*width,steps=Math.ceil(7*width/ps)+4*size;
 const plus=vec(size),minus=vec(size),je=vec(size),jl=vec(size);
 const damp=1/(1+.5*dt*3e14),strength=(dt*.5/n0)**2*L.q**2/(L.e0*.18*9.1093837e-31);
 const re=7.1**2-7.2**2,im=2*7.1*7.2,nu=omega*im/(n0*n0-re);
 const decay=1/(1+.5*dt*nu),metal=(dt*.5/n0)**2*(n0*n0-re)*(omega**2+nu**2);
 const ne=vec(size),f=vec(size),trace=[];
 let entered=0,back=0,out=0,work=0,backClock=0;
 for(let h=0;h<steps;h++){
   const time=start+h*ps;
   const input=Math.exp(-2*Math.LN2*((time-center)/width)**2)*Math.cos(omega*(time-center)*1e-12);
   entered+=input*input;
   let carry=input,r=0;
   medium(time,ps,ne,f);
   for(let i=0;i<size;i++){
     const g=strength*ne[i]*(1-f[i]),m=metal*f[i];
     const E=(carry+minus[i]-damp*je[i]-decay*jl[i])/(1+g*damp+m*decay);
     const e=(je[i]+g*E)*damp,l=(jl[i]+m*E)*decay,u=e+l;
     je[i]=2*e-je[i];jl[i]=2*l-jl[i];
     work+=2*E*u;
     const right=carry-u,left=minus[i]-u;
     carry=plus[i];plus[i]=right;
     if(i)minus[i-1]=left;else r=left;
   }
   const tr=plus[size-1];
   back+=r*r;out+=tr*tr;backClock+=time*r*r;
   trace.push({t_ps:time,incident:input,reflected:r,transmitted:tr});
 }
 let stored=0;
 for(let i=0;i<size-1;i++)stored+=plus[i]**2+minus[i]**2;
 const residual=Math.abs(entered-back-out-stored-work)/entered;
 return {R:back/entered,T:out/entered,work:work/entered,stored:stored/entered,residual,
   centroid:back>1e-24*entered?backClock/back:null,dx_nm:dx*1e9,dt_fs:ps*1000,size,trace};
}
function recorder(p,b,g){
 const r=L.locate(g.R,p.probeR*1e-6);
 const left=Math.max(0,p.probeZ-p.probeSpan/2),right=Math.min(p.depth,p.probeZ+p.probeSpan/2);
 if(!(right>left)||p.probeR*1e-6>g.rmax)return null;
 const n0=b.n,lambda=p.lambda*1e-9,size=Math.max(4,Math.ceil((right-left)*1e-6*n0*[23,32,45][p.quality-1]/lambda));
 const dx=(right-left)*1e-6/size,idx=Array.from({length:size},(_,i)=>L.locate(g.Z,left*1e-6+dx*(i+.5))*g.nr+r);
 const records=[];
 function record(t,density,liquid){
   const n=vec(size),f=vec(size);
   for(let j=0;j<size;j++){n[j]=density[idx[j]];f[j]=p.meltOptics==="liquid"?liquid[idx[j]]:0}
   records.push({t,n,f});
 }
 function run(){
   const width=.08,center=p.probeTime,delay=size*n0*dx/L.c*1e12;
   if(center+3.5*width+4*delay>records.at(-1).t)return null;
   const pointer=new Int32Array(size),zero={t:records[0].t-1,n:vec(size),f:vec(size)};
   function medium(t,dt,n,f){
     for(let i=0;i<size;i++){
       // The pump solver uses retarded time. Keep real propagation delays
       // for backward characteristics, including the return to the left port.
       const u=t-i*dt;
       let j=pointer[i];
       while(j+1<records.length&&records[j+1].t<u)j++;
       pointer[i]=j;
       const a=u<records[0].t?zero:records[j],z=records[j+1]||a;
       const w=a===zero||a===z?0:clip((u-a.t)/(z.t-a.t),0,1);
       n[i]=a.n[i]+w*(z.n[i]-a.n[i]);f[i]=a.f[i]+w*(z.f[i]-a.f[i]);
     }
   }
   return {...maxwell({n0,lambda,size,dx,center,width,medium}),left,right,center,width,end:center+3.5*width+4*delay};
 }
 return {record,run};
}
// Compare two sets of delays without fitting a visibility threshold.
function compare(rows,missing,key="aResidual_um3"){
 const inside=rows.filter(v=>missing.includes(v.delayB_ps)),outside=rows.filter(v=>!missing.includes(v.delayB_ps));
 if(!outside.length||missing.some(t=>!inside.some(v=>v.delayB_ps===t))||rows.some(v=>!Number.isFinite(v[key])))return null;
 const maxIn=Math.max(...inside.map(v=>v[key])),minOut=Math.min(...outside.map(v=>v[key]));
 return {maxIn,minOut,ratio:minOut>0?maxIn/minOut:null,separated:maxIn<minOut,extinct:maxIn===0&&minOut>0};
}
root.Kinetics={slowDown,compare,energyFlux,standing,compete,bath,recorder,maxwell};
if(typeof module!=="undefined")module.exports=root.Kinetics;
})(globalThis);
