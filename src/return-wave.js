/* Counterpropagating characteristic in retarded time. At each link use
   a cascade of lossless [1/1] delay sections. The section state stores
   sqrt(joule), travelling fields carry sqrt(watt). No external modules. */
"use strict";
const L=require("./physics.js"),C=globalThis.CausalPump;
const {vec,c,q}=L;
function section(duration,dt){
 const a=(dt-duration)/(dt+duration);
 return {a,b:2*Math.sqrt(dt*duration)/(dt+duration)};
}
function delayLine(tau,width,maxStep){
 const stages=Math.max(1,Math.ceil(tau/maxStep));
 const sr=vec(stages*width),si=vec(sr.length),hr=vec(width),hi=vec(width);
 let a,b,da,db;
 // The affine part is reused by every fixed-point sweep. Never advance
 // the physical state until the two fields have converged.
 function prepare(dt){
   ({a,b}=section(tau/stages,dt));
   da=a**stages;db=b/Math.sqrt(dt);
   hr.fill(0);hi.fill(0);
   for(let s=0,h=0;s<stages;s++)for(let j=0;j<width;j++,h++){
     hr[j]=a*hr[j]+db*sr[h];hi[j]=a*hi[j]+db*si[h];
   }
   return da;
 }
 function commit(re,im,offset,dt){
   const scale=Math.sqrt(dt);
   for(let j=0;j<width;j++){
     let x=re[offset+j]*scale,y=im[offset+j]*scale;
     for(let h=j;h<sr.length;h+=width){
       const r=sr[h],i=si[h];
       sr[h]=b*x-a*r;si[h]=b*y-a*i;
       x=a*x+b*r;y=a*y+b*i;
     }
   }
 }
 function energy(){
   let sum=0;
   for(let h=0;h<sr.length;h++)sum+=sr[h]*sr[h]+si[h]*si[h];
   return sum;
 }
 return {hr,hi,prepare,commit,energy,stages};
}
function make({o,p,b,g,input,modes,links,damping,predict,ports,de,collisionRatio,n2,fluence,plasmaLaw,law}){
 const {nr,nz,z,dz,k,volume}=g,arm=modes*nr,width=2*arm,size=width*nz;
 if(k>450000)throw Error("Return wave exceeds the CPU memory budget");
 const tr=vec(k),ti=vec(k),rr=vec(k),ri=vec(k),even=vec(k),odd=vec(k);
 const two=vec(k),impact=vec(k),k0=2*Math.PI/(p.lambda*1e-9);
 const fr=vec(width),fi=vec(width),br=vec(size),bi=vec(size),outR=vec(size),outI=vec(size);
 const gr=vec(width),gi=vec(width),direct=vec(nz),cos=vec(nz),sin=vec(nz);
 const delay=Float64Array.from(z,(v,i)=>i?2*(v-z[i-1])*b.n/c:0);
 const memory=Array.from(delay,(d,i)=>i?delayLine(d,width,o.returnFs*1e-15):null);
 const ion=p.ionShare/(1.5*b.m.gap*q);
 const chirp=-Math.sqrt((o.ps/.19)**2-1);
 const losses=Array.from(damping,ring=>Float64Array.from(ring,f=>1-f*f));
 const transfer=vec(4);
 const phaseWeight=Float64Array.from(dz,d=>k0*d/b.n);
 const sinc=Float64Array.from(dz,d=>Math.sin(k0*b.n*d)/(k0*b.n*d));
 function coefficients(a,real,im,tpa,plasma,mid){
   const i=(a/nr)|0;
   C.slab(b.n,k0,dz[i],real,im,transfer);
   const er=transfer[0],ei=transfer[1],or=transfer[2],oi=transfer[3];
   tr[a]=.5*(er+or);ti[a]=.5*(ei+oi);rr[a]=.5*(er-or);ri[a]=.5*(ei-oi);
   even[a]=Math.max(0,1-er*er-ei*ei);odd[a]=Math.max(0,1-or*or-oi*oi);
   two[a]=im?tpa/im:0;impact[a]=im?ion*plasma/im*Math.max(0,1-mid/5e28):0;
 }
 // Optional local fixed point. Use the actual volume mean of |E|² from
 // the Poynting loss of both parity channels, including their standing wave.
 function closeCell(a,i,se,so,nc,f,dt){
   const area=g.area[a%nr],weight=phaseWeight[i],solid=1-f,gamma=p.gammaPair*1e-6;
   let mid=nc/(1+.5*gamma*dt*nc),mean=(se+so)/area;
   for(let it=0;it<20;it++){
     const chi=plasmaLaw?.lookup(mid);
     const plasma=(chi?chi[0]:de*mid)*solid;
     const real=b.n*b.n-plasma+f*(7.1**2-7.2**2-b.n**2)+2*b.n*n2*mean;
     const drude=chi?chi[1]*solid:plasma*collisionRatio,tpa=b.n*b.beta*solid*mean/k0*(law?law.beta(mid):1);
     const im=drude+tpa+f*2*7.1*7.2;
     coefficients(a,real,im,tpa,drude,mid);
     const loss=even[a]*se+odd[a]*so;
     const du=dt*loss/volume[a];
     const born=du*(two[a]/(2*b.photon)+impact[a]);
     const next=law?law.decay(nc,.5*born,.5*dt):globalThis.PulsePair.decay(nc,.5*born,.5*dt,gamma);
     const avg=im*weight>1e-8?loss/(weight*im*area):((1+sinc[i])*se+(1-sinc[i])*so)/area;
     const updated=plasmaLaw?.lookup(next);
     const error=updated?Math.abs(updated[0]*solid-plasma)+Math.abs(updated[1]*solid-drude):de*Math.abs(next-mid);
     const defect=k0*dz[i]*(error/(2*b.n)+(n2+b.beta/k0)*Math.abs(avg-mean))+
       (law?dz[i]*Math.abs(b.n*b.beta*solid*avg*law.beta(next)-k0*tpa):0);
     if(defect<1e-7){
       ports.residual=Math.max(ports.residual,defect);
       ports.maxAttenuation=Math.max(ports.maxAttenuation,even[a],odd[a]);
       if(mean>1e10)ports.maxPhase=Math.max(ports.maxPhase,
          k0*dz[i]*Math.abs(Math.sqrt((Math.sqrt(real*real+im*im)+real)*.5)-b.n));
       return avg;
     }
     mid=next;mean=avg;
   }
   throw Error("Midpoint iteration did not converge in cell "+a);
 }
 function propagate(x,y,i){
   links[i](x,y,0);
   links[i](x,y,arm);
 }
 let maxIter=0,maxDefect=0,reflected=0;
 function pass(power,dt,n,liquid,dN,dU,A,B,time){
   // Nonlinear coefficients at the midpoint are predicted with the direct
   // field. The energy actually deposited uses the coupled two-port fields.
   if(!o.selfConsistent)predict(power,dt,n,liquid,dN,dU,coefficients);
   const pa=Math.sqrt(A*b.eff),pb=Math.sqrt(B*b.eff);
   for(let i=1;i<nz;i++){
     direct[i]=memory[i].prepare(dt);
     const phase=C.chirpPhase(time-o.delay-delay[i]*1e12,o.ps,chirp)-C.chirpPhase(time-o.delay,o.ps,chirp);
     cos[i]=Math.cos(phase);sin[i]=Math.sin(phase);
   }
   const norm=power*b.eff+1e-10*b.peak;
   let iter=0,done=false;
   // Block Gauss-Seidel. Propagate a complete outgoing source from the
   // right before deciding whether the stored incoming wave is consistent.
   while(++iter<=12){
     let radial=0;
     for(let h=0;h<arm;h++){
       fr[h]=pa*input.re[h];fi[h]=pa*input.im[h];
       fr[arm+h]=pb*input.re[h];fi[arm+h]=pb*input.im[h];
     }
     let absorbed=0,born=0,induced=0,tpa=0;
     for(let i=0;i<nz;i++){
       propagate(fr,fi,i);
       const factor=damping[i],loss=losses[i],offset=i*width;
       for(let j=0;j<nr;j++){
         const a=i*nr+j,d=factor[j];
         let symmetric=0,anti=0;
         if(o.selfConsistent){
           for(let h=j;h<width;h+=nr){
             const x=d*fr[h],y=d*fi[h],s=br[offset+h],w=bi[offset+h];
             symmetric+=(x+s)**2+(y+w)**2;anti+=(x-s)**2+(y-w)**2;
           }
           const avg=closeCell(a,i,.5*symmetric,.5*anti,n[a],liquid[a],dt);
           if(done&&fluence)fluence[a]+=dt*avg;
         }
         const t=tr[a],u=ti[a],r=rr[a],v=ri[a];
         for(let h=j;h<width;h+=nr){
           const z=offset+h,x=d*fr[h],y=d*fi[h],s=br[z],w=bi[z];
           if(loss[j])radial+=loss[j]*(fr[h]**2+fi[h]**2);
           fr[h]=t*x-u*y+r*s-v*w;fi[h]=u*x+t*y+v*s+r*w;
           outR[z]=r*x-v*y+t*s-u*w;outI[z]=v*x+r*y+u*s+t*w;
           if(done&&!o.selfConsistent){symmetric+=(x+s)**2+(y+w)**2;anti+=(x-s)**2+(y-w)**2}
         }
         if(done){
           const du=.5*dt*(even[a]*symmetric+odd[a]*anti);
           const hot=du*impact[a],pairs=du*two[a]/(2*b.photon)+hot;
           dN[a]=pairs/volume[a];dU[a]=du/volume[a];
           absorbed+=du;born+=pairs;induced+=hot;tpa+=du*two[a];
         }
       }
     }
     let err=0;
     for(let i=nz-1;i>0;i--){
       const line=memory[i],offset=i*width,swap=offset-width;
       const d=direct[i],f=damping[i],loss=losses[i],ca=cos[i],sa=sin[i];
       for(let h=0;h<width;h++){
         const x=d*outR[offset+h]+line.hr[h],y=d*outI[offset+h]+line.hi[h];
         gr[h]=h<arm?x:x*ca-y*sa;gi[h]=h<arm?y:y*ca+x*sa;
       }
       if(done)line.commit(outR,outI,offset,dt);
       propagate(gr,gi,i);
       for(let h=0;h<width;h++){
         const j=h%nr,a=swap+h,x=f[j]*gr[h],y=f[j]*gi[h];
         if(loss[j])radial+=loss[j]*(gr[h]**2+gi[h]**2);
         const oldR=br[a],oldI=bi[a];
         err+=(oldR-x)**2+(oldI-y)**2;
         br[a]=x;bi[a]=y;
         // Propagate the updated backward field upstream within this sweep.
         if(!done&&i>1){
           const k=(i-1)*nr+j;
           const dx=x-oldR,dy=y-oldI;
           outR[a]+=tr[k]*dx-ti[k]*dy;outI[a]+=ti[k]*dx+tr[k]*dy;
         }
       }
     }
     if(done){
       maxIter=Math.max(maxIter,iter);maxDefect=Math.max(maxDefect,Math.sqrt(err/norm));
       for(let h=0;h<width;h++){
         reflected+=(outR[h]**2+outI[h]**2)*dt;
         ports.out+=(fr[h]**2+fi[h]**2)*dt;
       }
       ports.entered+=dt*power*b.eff;ports.radial+=radial*dt;
       ports.absorbed+=absorbed;ports.born+=born;ports.induced+=induced;ports.tpa+=tpa;
       return;
     }
     done=err<=norm*1e-13;
   }
   throw Error("Return field did not converge at "+time+" ps");
 }
 function finish(){
   ports.stored=memory.reduce((s,m)=>s+(m?m.energy():0),0);
   Object.assign(ports,{reflected,maxIter,maxDefect});
 }
 return {pass,ports,finish};
}
module.exports={make,delayLine,section};
