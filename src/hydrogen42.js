"use strict";
// Cylindrical finite volumes, no flux at the symmetry axis and outer faces.
// One optical history repeated over a known duration. Cycle-averaged rates,
// not rates evaluated at a cycle-averaged temperature.
const K=require("./anneal41.js"),H=require("./heating41.js");
const vec=n=>new Float64Array(n);
function mesh(c){
 const g=K.grid({...c,hydrogen_cm3:0}),q=c.quality;
 const z=[...g.faces,c.center_um-.5,c.center_um+.5];
 const refine=(x,h,m)=>{for(let j=-m;j<=m+1;j++)z.push(x+(j-.5)*h)};
 refine(c.center_um,.05/q,50*q);
 refine(c.focus_um,.075/q,30*q);
 if(c.hMode==="layer")refine(c.hCenter_um,c.hSigma_um/(6*q),22*q);
 for(let j=0;j<=60*q;j++)z.push(20*j/(60*q));
 const sorted=z.filter(a=>a>=0&&a<=351&&Math.abs(a-c.center_um)>.02/q).sort((a,b)=>a-b);
 const faces=[];
 for(const a of sorted){
   if(faces.length&&a-faces.at(-1)<.00025/q){
     if([.2,1,316,351,c.center_um-.5,c.center_um+.5].includes(a))faces[faces.length-1]=a;
   }else faces.push(a);
 }
 const dx=Float64Array.from(faces.slice(1),(v,i)=>v-faces[i]);
 const x=dx.map((w,i)=>faces[i]+w/2);
 const index=x.reduce((j,v,i)=>Math.abs(v-c.center_um)<Math.abs(x[j]-c.center_um)?i:j,0);
 function gaussian(amp,center,sigma){
   const f=t=>amp*Math.exp(-.5*((t-center)/sigma)**2);
   return x.map((t,i)=>{
     const h=.5*dx[i]*Math.sqrt(.6);
     return (5*f(t-h)+8*f(t)+5*f(t+h))/18;
   });
 }
 const initial=gaussian(c.density_cm3,c.center_um,c.sigma_um);
 const mobile=c.hMode==="layer"?gaussian(c.hydrogen_cm3,c.hCenter_um,c.hSigma_um)
   :x.map(t=>c.hMode==="bulk"||c.hMode==="surface"&&t<.2?c.hydrogen_cm3:0);
 return {x,dx,faces,index,initial,mobile};
}
function observer(g,lut,out,T0){
 const ref=K.rates(T0,"VO"),dh=lut.t.map(d=>K.rates(T0+d,"VO").DH-ref.DH);
 const release=lut.t.map(d=>K.rates(T0+d,"VO").release-ref.release);
 const ih=out.integratedH=vec(g.k),ir=out.integratedRelease=vec(g.k),ph=vec(g.k),pr=vec(g.k);
 return (h,dt)=>{
   for(let i=0;i<h.length;i++){
     const x=h[i]/lut.step,j=x|0,w=x-j;
     const a=dh[j]+w*(dh[j+1]-dh[j]),b=release[j]+w*(release[j+1]-release[j]);
     ih[i]+=.5*dt*(a+ph[i]);ir[i]+=.5*dt*(b+pr[i]);ph[i]=a;pr[i]=b;
   }
 };
}
function heat(c,options={}){
 if(!c.energy_nJ)return null;
 return H.pulse({...c,side:"front",species:"VO"},{wave:c.propagation==="wave",initial_K:c.bath_K,observer,...options});
}
// Integrate optical annuli over each chemistry shell. Split exactly at the
// observation radius. The external collar participates in lateral diffusion.
function radialEdges(c,h){
 const edges=[0,c.radius_um];
 if(h){
   const r=h.g.R,stop=c.radius_um+Math.max(3,3*c.waist_um);
   if(r.at(-1)*1e6<c.radius_um)throw Error("Радиус контроля шире оптического окна.");
   for(let i=1;i<r.length;i++){
     const u=r[i]*1e6;
     if(u<stop&&Math.abs(u-c.radius_um)>.001)edges.push(u);
   }
   if(stop-edges.at(-1)>.001)edges.push(stop);
   edges.sort((a,b)=>a-b);
 }
 return edges;
}
function project(c,g,h){
 const b=K.rates(c.bath_K,"VO"),n=g.x.length;
 const edges=radialEdges(c,h),Tmax=g.x.map(()=>c.bath_K),sampled=vec(n);
 const rings=edges.length-1,m=n*rings,D=vec(m),DH=vec(m),release=vec(m),born=vec(m);
 const rates=[],weight=vec(rings),volume=vec(rings);
 const perSecond=c.pulses/c.seconds;
 let maxH=0,maxRelease=0,capture=0;
 const bracket=h?Array.from(g.x,x=>H.bracket(h.g.z,x*1e-6)):null;
 for(let j=0;j<rings;j++){
   const L=edges[j],U=edges[j+1];
   const r=h?Math.min(h.g.nr-1,H.bracket(h.g.R,(L+U)*.5e-6)[0]):0;
   volume[j]=U*U-L*L;weight[j]=U<=c.radius_um?volume[j]/c.radius_um**2:0;
   for(let i=0;i<n;i++){
     const k=j*n+i;
     D[k]=b.D;DH[k]=b.DH;release[k]=b.release;
     if(h){
       const [l,u,w]=bracket[i],a=l*h.g.nr+r,z=u*h.g.nr+r,at=v=>(1-w)*v[a]+w*v[z];
       Tmax[i]=(1-w)*h.maxima[l]+w*h.maxima[u];
       D[k]+=perSecond*at(h.dose)/K.cap;
       DH[k]+=perSecond*at(h.integratedH);
       release[k]+=perSecond*at(h.integratedRelease);
       maxH=Math.max(maxH,at(h.integratedH));maxRelease=Math.max(maxRelease,at(h.integratedRelease));
       capture=Math.max(capture,K.cap*(at(h.integratedH)+at(h.dose)/K.cap)*g.mobile[i]);
       born[k]=c.pulses*c.yieldPair*at(h.pairs);
       sampled[i]+=weight[j]*c.pulses*at(h.absorbed);
     }
     rates.push({k1:K.cap*(D[k]+DH[k]),k2:K.cap*D[k],k3:K.cap*DH[k],release:release[k]});
   }
 }
 return {n,m,edges,weight,volume,rings,D,DH,rates,born,Tmax,sampled,
   pulseHazard:Math.max(capture,maxRelease),rmsH_um:1e4*Math.sqrt(2*maxH*c.pulses)};
}
function faces(g,u,d){
 const {m,n,rings,edges,volume}=u,L=vec(m),R=vec(m),B=vec(m),F=vec(m);
 for(let j=0;j<rings;j++){
   for(let i=0;i<n;i++){
     const k=j*n+i;
     if(i){
       const v=2e8/(g.dx[i]/d[k]+g.dx[i-1]/d[k-1]);
       L[k]=v/g.dx[i];R[k-1]=v/g.dx[i-1];
     }
     if(j){
       const v=4e8*edges[j]/((edges[j+1]-edges[j])/d[k]+(edges[j]-edges[j-1])/d[k-n]);
       B[k]=v/volume[j];F[k-n]=v/volume[j-1];
     }
   }
 }
 return {L,R,B,F};
}
// Tridiagonal solves in both directions. Zero face coefficients separate
// individual lines, including on meshes with a single annulus.
function diffuse(x,a,u,dt,work){
 function pass(left,right,stride){
   for(let i=0;i<u.m;i++){
     const l=left[i]*dt,r=right[i]*dt,inv=1/(1+r+(l?l*(1-work[i-stride]):0));
     work[i]=r*inv;x[i]=(x[i]+(l?l*x[i-stride]:0))*inv;
   }
   for(let i=u.m-stride-1;i>=0;i--)x[i]+=work[i]*x[i+stride];
 }
 pass(a.L,a.R,1);
 if(u.rings>1)pass(a.B,a.F,u.n);
}
function prepare(c,g,h){
 const u=project(c,g,h);
 u.vfaces=faces(g,u,u.D);u.hfaces=faces(g,u,u.DH);
 return u;
}
// Safeguarded Newton solution of the same backward-Euler balances as
// K.chemistry. Differentiate the eliminated quadratic analytically and
// fall back to the bracketed reference solver on ill-conditioned steps.
function reaction(s,i,r,dt){
 const H=s.hydrogen[i],B=s.hydrogenated[i],A=s.parent[i],O=s.oxygen[i];
 if((!A&&!B)||H+B<1e-15)return K.chemistry(s,i,r,dt);
 const source=H+B,d=r.release*dt,k=r.k2*dt,v=r.k1*dt,z=r.k3*dt;
 let l=0,h=source,u=H;
 for(let iter=0;iter<10;iter++){
   const q=z*u,t=1+q+d,f=1+v*u*(1+q)/t,y=A+B*d/t;
   const b=f+k*(O-y),disc=Math.hypot(b,2*Math.sqrt(f*k*y));
   const a=b>=0?2*y/(b+disc):(disc-b)/(2*f*k);
   const m=(B+v*u*a)/t,w=u+(1+2*q)*m-source;
   if(Math.abs(w)<=2e-14*source){
     const loss=O*(k*a/(1+k*a));
     s.hydrogen[i]=Math.max(0,source-(1+2*q)*m);
     s.parent[i]=a;s.hydrogenated[i]=m;s.dihydride[i]+=q*m;
     s.product[i]+=loss;s.oxygen[i]-=loss;return;
   }
   if(w>0)h=u;else l=u;
   const dy=-B*d*z/(t*t),df=v*((1+q)/t+q*d/(t*t));
   const da=(dy-a*(df*(1+k*a)-k*dy))/disc;
   const dm=(v*(a+u*da)-m*z)/t;
   const guess=u-w/(1+2*z*m+(1+2*q)*dm);
   u=guess>l&&guess<h?guess:.5*(l+h);
 }
 K.chemistry(s,i,r,dt);
}
function integrate(c,g,u,beam,options={}){
 const {m,n,rings,born,weight,volume,edges}=u;
 const init=()=>vec(m);
 const s={parent:init(),hydrogen:init(),product:init(),hydrogenated:init(),dihydride:init(),oxygen:init().fill(c.oxygen_cm3)};
 const work=vec(m);
 let any=false,initialV=0,initialH=0;
 const vol=k=>g.dx[k%n]*volume[(k/n)|0]/edges.at(-1)**2;
 for(let k=0;k<m;k++){
   const i=k%n,primary=beam?c.survival*beam.vacancies[i]:0;
   s.parent[k]=g.initial[i]+primary;
   s.hydrogen[k]=g.mobile[i]+(beam?c.mobile*beam.implanted[i]:0);
   if(s.parent[k]+born[k]>1e16)throw Error("Более 10¹⁶ см⁻³ центров. Уменьшите флюенс или выход дефектов.");
   if(s.hydrogen[k]>0)any=true;
   initialV+=vol(k)*(s.parent[k]+born[k]);initialH+=vol(k)*s.hydrogen[k];
 }
 // Geometric refinement of fast initial depletion, maximum increments
 // of 1/20, 1/40 or 1/80 of a train, with symmetric insertion of new VO.
 let t=0,steps=0;
 const count=options.count??[20,40,80][c.quality-1];
 let dt=c.seconds*1e-6;
 while(t<c.seconds){
   const h=Math.min(c.seconds-t,dt);
   for(let k=0;k<m;k++)s.parent[k]+=.5*(h/c.seconds)*born[k];
   if(any)diffuse(s.hydrogen,u.hfaces,u,h,work);
   diffuse(s.parent,u.vfaces,u,h,work);
   for(let k=0;k<m;k++){
     reaction(s,k,u.rates[k],h);
     s.parent[k]+=.5*(h/c.seconds)*born[k];
   }
   t=h===c.seconds-t?c.seconds:t+h;steps++;dt=Math.min(dt*1.6,c.seconds/count);
 }
 const avg=K.inventory(c,g);
 let endV=0,endH=0,endO=0;
 for(const v of Object.values(avg))v.fill(0);
 for(let k=0;k<m;k++){
   const i=k%n,j=(k/n)|0,w=weight[j],v=vol(k);
   endV+=v*(s.parent[k]+s.hydrogenated[k]+s.dihydride[k]+s.product[k]);
   endH+=v*(s.hydrogen[k]+s.hydrogenated[k]+2*s.dihydride[k]);endO+=v*(s.oxygen[k]+s.product[k]);
   for(const name of Object.keys(s))avg[name][i]+=w*s[name][k];
   avg.created[i]+=w*(born[k]+(beam?c.survival*beam.vacancies[i]:0));
 }
 const error=(x,y)=>Math.abs(x-y)/Math.max(x,y,1);
 const check={VO:error(endV,initialV),H:error(endH,initialH),O:error(endO,351*c.oxygen_cm3),steps,rings};
 if(!(Math.max(check.VO,check.H,check.O)<1e-5))throw Error("Нарушен баланс VO, O или H при отжиге.");
 return {s:avg,check};
}
module.exports={mesh,observer,heat,prepare,integrate,faces,diffuse,project,reaction,radialEdges};
