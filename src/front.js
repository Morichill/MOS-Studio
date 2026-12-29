/* Frozen normal-incidence scattering and conservative enthalpy in bulk Si.
   No fit to a delay interval. SI throughout, except the returned map units. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js"),{vec,pi,clip}=L;
const Tm=1685,moles=2329/.0280855;
// Shomate integrals (NIST SRD 69, Chase 1998). Absolute reference cancels.
function solid(T){
 const x=T/1000;
 return (22.81719*x+3.899510*x*x/2-.082885*x**3/3+.042111*x**4/4+.354063/x-8.163946)*1000;
}
function properties(T){
 const h=solid(Tm),onset=(h-solid(T))*moles;
 const latent=(27.19604*Tm+40361.63-h)*moles;
 const full=onset+latent,solidC=onset/(Tm-T),liquidC=27.19604*moles;
 const fraction=e=>clip((e-onset)/latent,0,1);
 const rise=e=>e<onset?e/solidC:Tm-T+Math.max(0,e-full)/liquidC;
 return {onset,latent,full,solidC,liquidC,fraction,rise,Tm};
}
function thermal(p,g,op){
 const {nr,k,nz,volume,cv}=g,mat=properties(p.T0),{onset,full,solidC,liquidC,rise,fraction}=mat;
 const H=vec(k),peakH=vec(k),liquid=vec(k),peak=vec(k),resolid=vec(k),liquidTime=vec(k);
 const a=vec(k),b=vec(k),u=vec(k),v=vec(k),zone=new Int8Array(k);
 let maxVolume=0,maxTime=null,peakIter=0,meltStart=null,limitTime=null;
 const region=x=>x<onset?0:x>full?2:1;
 // Backward Euler on each family of lines. Solve in enthalpy, with
 // theta(H)=aH+b on the current active set. Off-diagonals use neighbour a.
 function sweep(dt,axial,depth=0){
   const jump=axial?nr:1,lo=axial?op.low:op.left,hi=axial?op.high:op.right;
   for(let j=0;j<k;j++)zone[j]=region(H[j]);
   for(let n=1;n<=16;n++){
     for(let j=0;j<k;j++){
       const z=zone[j];
       a[j]=z===0?1/solidC:z===1?0:1/liquidC;
       b[j]=z===0?0:Tm-p.T0-(z===2?full/liquidC:0);
     }
     for(let j=0;j<k;j++){
       const i=(j/nr)|0,h=dt*cv[i],l=h*lo[j],r=h*hi[j],d=l+r+(axial?h*op.sink[i]:0);
       const m=l?l*a[j-jump]:0,inv=1/(1+d*a[j]-(m?m*u[j-jump]:0));
       u[j]=r?r*a[j+jump]*inv:0;
       v[j]=(H[j]-d*b[j]+(l?l*b[j-jump]+m*v[j-jump]:0)+(r?r*b[j+jump]:0))*inv;
     }
     let stable=true;
     for(let j=k-1;j>=0;j--){
       if(u[j])v[j]+=u[j]*v[j+jump];
       const z=region(v[j]);
       if(z!==zone[j]){stable=false;zone[j]+=Math.sign(z-zone[j])}
     }
     if(stable){peakIter=Math.max(peakIter,n);H.set(v);return}
   }
   if(depth>=10)throw Error("Не сошёлся шаг фазового перехода. Уменьшите окно охлаждения.");
   sweep(dt/2,axial,depth+1);sweep(dt/2,axial,depth+1);
 }
 function advance(dt,heat,time){
   sweep(dt,false);sweep(dt,true);
   let vol=0,peakNow=0;
   for(let j=0;j<k;j++){
     const x=H[j],f=fraction(x);
     heat[j]=rise(x);
     if(x>onset&&meltStart===null)meltStart=time;
     if(heat[j]+p.T0>3504.616&&limitTime===null)limitTime=time;liquid[j]=f;peakH[j]=Math.max(peakH[j],x);
     peak[j]=Math.max(peak[j],f);resolid[j]=peak[j]-f;
     vol+=f*volume[j];peakNow=Math.max(peakNow,f);
     liquidTime[j]+=dt*1e12*f;
   }
   if(vol>maxVolume){maxVolume=vol;maxTime=time}
   return {volume_um3:vol*1e18,liquidPeak:peakNow};
 }
 function finish(){
   return {onset:onset*1e-6,latent:mat.latent*1e-6,full:full*1e-6,peakIter,maxTime,meltStart,limitTime,maxVolume:maxVolume*1e18,
    fields:{enthalpy:peakH.map(x=>x*1e-6),melt:peak,liquid,resolid,liquidTime}};
 }
 return {H,advance,finish,liquid,mat};
}
// Reflection looking from n+ik into a stack with entrance q=x+iy in its first layer.
// q at the back is referenced to that interface. No exponentially growing terms.
function interfaceR(n,k,n2,k2,x,y){
 const sr=n+n2,si=k+k2,dr=n-n2,di=k-k2;
 const ar=dr+sr*x-si*y,ai=di+sr*y+si*x;
 const br=sr+dr*x-di*y,bi=si+dr*y+di*x,d=br*br+bi*bi;
 return [(ar*br+ai*bi)/d,(ai*br-ar*bi)/d];
}
const flux=(n,k,x,y)=>n*(1-x*x-y*y)+2*k*y;
// Recurse towards the incident side and replace the Beer term by the ratio of
// net Poynting fluxes. The entry reflectance must be removed exactly once.
function column(first,last,stride,j0,dz,n0,k0,n,k,att,moments){
 let nr=n0,ni=0,x=0,y=0;
 for(let i=last;i>=first;i--){
   const j=i*stride+j0,w=n[j],s=k[j],d=dz[i];
   const [xr,xi]=interfaceR(w,s,nr,ni,x,y);
   const tau=2*k0*s*d,angle=2*k0*w*d,mag=Math.exp(-tau),c=Math.cos(angle),t=Math.sin(angle);
   x=mag*(xr*c-xi*t);y=mag*(xr*t+xi*c);
   const p=flux(w,s,x,y),q=flux(w,s,xr,xi);
   if(!(p>0&&q>0))throw Error("Не удалось вычислить поток энергии в слое.");
   att[j]=Math.max(0,(tau+Math.log(p/q))/d);
   if(moments){
     const [a,b,r]=root.Kinetics.standing(n0,w,s,tau,angle,xr,xi);
     moments.kerr[j]=a;moments.tpa[j]=b;moments.ratio[j]=r;
   }
   nr=w;ni=s;
 }
 const [rx,ry]=interfaceR(n0,0,nr,ni,x,y);
 return clip(rx*rx+ry*ry,0,1);
}
function scatter(p,b,g){
 const k0=2*pi/(p.lambda*1e-9),omega=k0*L.c,ratio=3e14/omega;
 const drude=L.q**2/(L.e0*.18*9.1093837e-31*(omega**2+9e28));
 const n=vec(g.k),k=vec(g.k),att=vec(g.k),R=vec(g.k),share=vec(g.k);
 const active=p.frontModel==="kinetic";
 const reflecting=["reflect","coupled"].includes(p.frontModel)||(active&&p.emWave!=="forward");
 const iterated=active&&p.emWave==="iterated";
 const channels=iterated?{spa:vec(g.k),tpa:vec(g.k),free:vec(g.k),liquid:vec(g.k)}:null;
 const moments=active&&["two","iterated"].includes(p.emWave)?{kerr:vec(g.k),tpa:vec(g.k),ratio:vec(g.k)}:null;
 const liquidOptics=p.meltOptics==="liquid";
 const enz=b.n*b.n/drude;
 function update(density,liquid,electric,quadratic){
   R.fill(0);
   if(moments){moments.kerr.fill(1);moments.tpa.fill(1);moments.ratio.fill(0)}
   for(let j=0;j<g.nr;j++){
     let first=g.nz,last=-1;
     for(let i=0;i<g.nz;i++){
       const a=i*g.nr+j,f=liquid&&liquidOptics?liquid[a]:0;
       const s=drude*density[a];
       let re=(b.n*b.n-s)*(1-f)+f*(7.1**2-7.2**2);
       const free=s*ratio*(1-f),melt=f*2*7.1*7.2;
       let im=free+melt;
       if(iterated){
         const local=electric[a],dn=p.kerr*1e-4*local;
         const spa=b.n*b.alpha/k0;
         const tpa=b.n*b.beta*quadratic[a]*(1-f)/k0;
         im+=spa+tpa+b.n*p.parasitic*100/k0;
         re+=2*b.n*dn;
         channels.spa[a]=im>0?spa/im:0;channels.tpa[a]=im>0?tpa/im:0;
         channels.free[a]=im>0?free/im:0;channels.liquid[a]=im>0?melt/im:0;
       }
       n[a]=Math.sqrt(.5*(Math.hypot(re,im)+re));
       k[a]=im/(2*n[a]);att[a]=2*k0*k[a];share[a]=im>0?free/im:0;
       if(reflecting&&(s>1e-4*b.n*b.n||f>1e-5||(iterated&&Math.abs(re-b.n*b.n)+im>1e-5*b.n*b.n))){first=Math.min(i,first);last=i}
     }
     if(first<=last)R[first*g.nr+j]=column(first,last,g.nr,j,g.dz,b.n,k0,n,k,att,moments);
   }
 }
 return {n,k,att,R,share,update,enz,moments,channels};
}
// Independent limiting model of two spatially distinct sites. The time
// dependence comes only from the normalized integral of two Gaussian pulses.
function normal(z){
 if(z===0)return .5;
 const x=Math.abs(z),t=1/(1+.2316419*x);
 const v=Math.exp(-.5*x*x)/Math.sqrt(2*pi)*t*(.319381530+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));
 return z<0?v:1-v;
}
function split(p,dt=p.delayB){
 const sigma=Math.hypot(p.width,p.widthB)/Math.sqrt(8*Math.LN2);
 const seeded=p.energy>0?normal(dt/sigma):0;
 const a=p.energyB*(1-seeded)/p.thBare,b=p.energyB*seeded/p.thSeed;
 const bare=a+p.siteMix*b,front=b+p.siteMix*a,score=Math.max(bare,front);
 return {delayB_ps:dt,figAxis_ps:-dt,seeded,pre_nJ:p.energyB*(1-seeded),post_nJ:p.energyB*seeded,
   bare,front,score,below:score<1};
}
function windowOf(p){
 const a=p.energyB/p.thBare,b=p.energyB/p.thSeed,c=p.siteMix;
 if(!p.energy||a<=1||b<=1||c>=1)return null;
 // Both locations subthreshold. Exclude one-sided absence of modification.
 const lo=(a-1)/(a-c*b),hi=(1-c*a)/(b-c*a);
 if(!(c*b<1&&c*a<1&&0<lo&&lo<hi&&hi<1))return null;
 function endpoint(x){
   let l=-12,r=12;
   for(let j=0;j<52;j++){const v=.5*(l+r);if(normal(v)<x)l=v;else r=v}
   return (l+r)*.5*Math.hypot(p.width,p.widthB)/Math.sqrt(8*Math.LN2);
 }
 return {lo:endpoint(lo),hi:endpoint(hi)};
}
// For prescribed locations of missing marks, intersect all half-lines in E_B.
// This inverse question is separate from predictive split() and windowOf().
function bounds(p,absent){
 const unit={...p,energyB:1};
 let lower=0,upper=Infinity;
 for(let dt=-10;dt<=10;dt+=2){
   const critical=1/split(unit,dt).score;
   if(absent.includes(dt))upper=Math.min(upper,critical);
   else lower=Math.max(lower,critical);
 }
 return {lower,upper,possible:lower<upper};
}
root.SiFront={split,windowOf,bounds,normal,Tm,properties,thermal,column,scatter,interfaceR};
if(typeof module!=="undefined")module.exports=root.SiFront;
})(globalThis);
