/* Stationary quasineutral finite-volume transport with ambipolar drift,
   high/low injection SRH and field-stop region. Units cm, s, A, V.
   P=p/1e15, with p in cm^-3. x increases emitter to collector. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js"),{q,kB,vec}=L;
const scale=1e15,Q=q*scale;
function base(p,g,profile,after=false,transport=null){
 const z=Array.from(g.x,(_,i)=>i).filter(i=>g.x[i]*1e6>=p.driftStart).sort((a,b)=>g.x[a]-g.x[b]);
 const n=z.length,m=n-1,theta=kB*p.T0/q;
 if(n<3)throw Error("Недостаточно слоёв в базе.");
 const dx=vec(n),don=vec(n),mn=vec(n),mp=vec(n),rad=vec(n),extra=vec(n),fs=vec(n),rate=vec(n),d0=vec(n),d1=vec(n),mninv=vec(n);
 const start=p.depth-p.fsWidth;
 for(let i=0;i<n;i++){
   const k=z[i],Nt=profile[k],f=1/(1+Nt/p.scatter);
   fs[i]=g.x[k]*1e6>=start?1:0;dx[i]=g.dz[k]*100;don[i]=(fs[i]?p.fsDoping:p.ND)/scale;
   const factor=fs[i]?p.fsMob:1;
   mn[i]=p.bulkMu*factor*(transport?.n?transport.n[k]:f);
   mp[i]=p.bulkMup*factor*(transport?.p?transport.p[k]:f);
   if(!(mn[i]>0&&mp[i]>0&&Number.isFinite(mn[i]+mp[i])))throw Error("Некорректная подвижность в базе.");
   rate[i]=1e9/(fs[i]&&p.fsTau>0?p.fsTau:p.tau);
   const pos=g.x[k]*1e6;
   if(after&&p.damage==="addedRate"&&pos>=p.layerStart&&pos<p.layerStart+p.layerThickness)extra[i]=p.layerRate;
   rad[i]=p.sigma*p.thvel*Nt+extra[i];
   mninv[i]=1/mn[i];
   d0[i]=.5*dx[i]*don[i]/mp[i];
   d1[i]=.5*dx[i]*(1/mp[i]+mninv[i]);
 }
 // Lumped excess-carrier high-injection radiation and Auger terms.
 const B=p.recombBase==="abc"?p.B*scale:0,C=p.recombBase==="abc"?p.auger*scale*scale:0;
 const S=p.extract*100,Sc=p.offExtract*100,lambda=p.srhRatio;
 // Optional local constitutive law. Re-evaluate the coefficients and their
 // consistent derivatives at every Newton iterate (including line search).
 const mat=transport?.material?.({indices:z,dx,don,fs,rate,mn,mp,theta,lambda});
 const lo=vec(n),hi=vec(n),diag=vec(n),res=vec(n),delta=vec(n),h=vec(n),trial=vec(n),flux=vec(n+1),rec=vec(n);
 function assemble(x,J,prev,dt){
   const inv=prev?1/dt:0;
   if(mat)mat.fill(x);
   for(let i=0;i<n;i++){
     const a=x[i],N=don[i],H=N+(1+lambda)*a;
     rec[i]=mat?Q*dx[i]*mat.reco[i]:Q*dx[i]*a*(rate[i]*(N+a)/H+rad[i]+a*(B+C*a));
     const dr=mat?mat.dReco[i]:rate[i]*(1-lambda*a*(2*N+(1+lambda)*a)/(H*H))+rad[i]+a*(2*B+3*C*a);
     diag[i]=Q*dx[i]*(dr+inv);
     res[i]=rec[i]+(prev?Q*dx[i]*inv*(a-prev[i]):0);
   }
   flux[0]=Q*S*x[0];flux[n]=prev?-Q*Sc*x[m]:p.inj*J;
   diag[0]+=Q*S;res[0]+=flux[0];res[m]-=flux[n];if(prev)diag[m]+=Q*Sc;
   let norm=0;
   for(let i=1;i<n;i++){
     if(mat){
       const j=i-1,den=mat.halfDen[j]+mat.halfDen[i];
       const f=Q*theta*(mat.np[i]-mat.np[j])/den;
       const Jp=J*mat.fraction[i]+f;
       const dl=(-Q*theta*mat.dnp[j]-mat.dHalfDen[j]*f)/den;
       const dr=J*mat.dFraction[i]+(Q*theta*mat.dnp[i]-mat.dHalfDen[i]*f)/den;
       flux[i]=Jp;res[i]+=Jp;res[j]-=Jp;
       diag[i]+=dr;diag[j]-=dl;hi[j]=-dr;lo[i]=dl;
       continue;
     }
     const j=i-1,a=x[j],b=x[i],B=don[i],A=don[j],den=d0[j]+d0[i]+d1[j]*a+d1[i]*b;
     const f=Q*theta*((b-a)*(b+a+B)+(B-A)*a)/den;
     const t=B+(1+mp[i]/mn[i])*b;
     const Jp=J*(mp[i]/mn[i])*b/t+f;
     flux[i]=Jp;
     const dl=(-Q*theta*(2*a+A)-d1[j]*f)/den;
     const dr=J*(mp[i]/mn[i])*B/(t*t)+(Q*theta*(2*b+B)-d1[i]*f)/den;
     res[i]+=Jp;res[j]-=Jp;
     diag[i]+=dr;diag[j]-=dl;hi[j]=-dr;lo[i]=dl;
   }
   for(let i=0;i<n;i++)norm+=Math.abs(res[i]);
   return norm;
 }
 function solve(J,prev=null,dt=0,init=null){
   const x=init?init.slice():prev?prev.slice():vec(n);
   if(!init&&!prev&&J>0){
     const u=p.inj*J/(Q*((p.depth-p.driftStart)*1e-4*1e9/p.tau+Math.min(S,3000)));
     for(let i=0;i<n;i++)x[i]=u;
   }
   const norm0=prev?Math.max(1e-14,sheet(prev)/dt):Math.max(J,1e-16);
   let score=assemble(x,J,prev,dt),iter=0;
   for(;score>norm0*5e-11&&iter<85;iter++){
     for(let i=0;i<n;i++){
       let d=diag[i]-(i?lo[i]*h[i-1]:0);
       h[i]=hi[i]/d;
       delta[i]=(-res[i]-(i?lo[i]*delta[i-1]:0))/d;
     }
     for(let i=m-1;i>=0;i--)delta[i]-=h[i]*delta[i+1];
     let t=1,next;
     do{
       for(let i=0;i<n;i++)trial[i]=Math.max(0,x[i]+t*delta[i]);
       next=assemble(trial,J,prev,dt);
       if(next<score||t<1e-6)break;
       t*=.5;
     }while(true);
     if(next>=score&&score<norm0*1e-7)break;
     x.set(trial);score=next;
   }
   score=assemble(x,J,prev,dt);
   if(!Number.isFinite(score)||score>1e-7*norm0)throw Error("Нелинейная задача базы не сошлась при J = "+J.toPrecision(4)+" А/см². Проверьте параметры и разрешение.");
   return {x,iter,err:score/norm0};
 }
 const sheet=x=>x.reduce((s,v,i)=>s+Q*dx[i]*v,0);
 function at(J,init=null){
   let solved;
   try{solved=solve(J,null,0,init)}catch(initialError){
     // Near an injection transition a flat initial iterate may stall.
     // Continue in current. Each accepted point meets the same residual limit.
     for(const factor of [2,.5,4,.25]){
       try{
         let point=solve(factor*J);
         for(let step=1;step<=8;step++)point=solve(J*factor**(1-step/8),null,0,point.x);
         solved=point;break;
       }catch{}
     }
     if(!solved)throw initialError;
   }
   const {x,iter,err}=solved;
   let vD=0,vF=0,ohmic=0,loss=0,thin=0,len=0,maxField=0;
   for(let i=0;i<n;i++){
     const Je=J-.5*(flux[i]+flux[i+1]);
     const e=Je/(Q*mn[i]*(mat?mat.ne[i]:don[i]+x[i]));
     if(fs[i])vF+=e*dx[i];else{vD+=e*dx[i];len+=dx[i];if(x[i]<don[i])thin+=dx[i]}
     maxField=Math.max(maxField,Math.abs(e));
     ohmic+=J*dx[i]/(Q*(mat?mn[i]*mat.ne[i]+mp[i]*mat.ph[i]:mn[i]*don[i]+(mn[i]+mp[i])*x[i]));
     loss+=rec[i];
   }
   return {x,flux:Array.from(flux),rec:Array.from(rec),iter,err,vd:vD,vf:vF,v:vD+vF,ohmic,loss,front:flux[0],inj:flux[n],Q:sheet(x),lowFraction:thin/len,maxField,J};
 }
 function turnOff(v,growth=null){
  const steps=growth===null?415:4096;
  let x=v.x,t=0,h=Math.min(1e-9,p.tau*1e-11,v.Q/(v.inj||1)*.025);
  let collected=0,lost=0,t10=null,maxResidual=0;
  const data=[];
  for(let i=0;i<steps;i++){
    const u=sheet(x),I=Q*(x[0]*S+x[m]*Sc),fraction=u/v.Q;
    if(fraction<=.1&&t10===null){
      const last=data.at(-1);
      t10=last.t+(1e9*t-last.t)*(last.fraction-.1)/(last.fraction-fraction);
    }
    data.push({t:t*1e9,Q:u*1e6,I,fraction});
    if(fraction<1e-7||i===steps-1)break;
    const next=solve(0,x,h);
    maxResidual=Math.max(maxResidual,next.err);
    x=next.x;t+=h;
    collected+=h*Q*(S*x[0]+Sc*x[m]);lost+=h*rec.reduce((s,v)=>s+v,0);
    h*=1+(growth??[.105,.065,.042][p.quality-1]);
  }
  return {data,t10,collected:collected/v.Q,rec:lost/v.Q,maxResidual,err:Math.abs(1-(collected+lost)/v.Q-data.at(-1).fraction)};
 }
 return {at,dx,don,fs,mn,mp,indices:z,turnOff,rad,rate,extra,B,C,material:mat};
}
// Tabulate the nonlinear base drop once. No scaling of p by J except
// for the 2.0 data interface, which normalizes the specified test point.
function build(p,g,profile,after=false){
 const b=base(p,g,profile,after),v=b.at(p.jTest),n=b.dx.length;
 const jt=p.jTest,stock=v.Q/jt,check=Math.abs(v.inj-v.front-v.loss)/v.inj;
 const profileAt=Array.from(v.x,(x,i)=>{
   const j=b.indices[i],xcm=x*scale,nd=b.don[i]*scale;
   const je=jt-(v.flux[i]+v.flux[i+1])/2;
   return {x:g.x[j]*1e6,z:g.z[j]*1e6,region:b.fs[i]?"FS":"N-",dx_um:b.dx[i]*1e4,ND_cm3:nd,
    holes_cm3:xcm,electrons_cm3:xcm+nd,muN:b.mn[i],muP:b.mp[i],Nt:profile[j],extra_rate_s:b.extra[i],
    tauEffective_ns:1e9/(b.rate[i]/(1+p.srhRatio*xcm/(nd+xcm))+b.rad[i]+x*(b.B+b.C*x)),
    electron_Acm2:je,hole_Acm2:jt-je,recomb_Acm2:v.rec[i],
    dV:je*b.dx[i]/(q*b.mn[i]*(xcm+nd))};
 });
 let table=null,nonmono=false,latest=null;
 function prepareCurve(){
   if(table)return;
   const a=[0,jt],density=[.68,1,1.52][p.quality-1];
   const jmax=Math.min(1e4,Math.max(700,Math.ceil(p.gmArea*Math.max(1,p.vgMax+10)**2*p.mu/800)));
   for(let j=1e-7;j<jmax;j*=Math.exp(.205/density))a.push(j);
   for(let j=2/density;j<Math.min(600,jmax);j+=4/density)a.push(j);
   a.push(jmax);
   let last=null;
   table=Array.from(new Set(a)).sort((a,b)=>a-b).map(J=>{
     if(!J)return {J,v:0};
     const r=J===jt?v:b.at(J);
     if(last&&r.v+J*p.ron*.001<last.v+last.J*p.ron*.001-1e-7)nonmono=true;
     last={J,v:r.v};return last;
   });
 }
 function drop(J){
   if(J<=0)return 0;
   if(J===jt)return v.v;
   prepareCurve();
   let l=0,h=table.length-1;
   if(J>table[h].J)return b.at(J).v;
   while(h-l>1){let i=(l+h)>>1;if(table[i].J<J)l=i;else h=i}
   const x=table[l],y=table[h];
   return x.v+(y.v-x.v)*(J-x.J)/(y.J-x.J);
 }
 return {indices:b.indices,y:Float64Array.from(v.x,x=>x*1e21/jt),stored:stock,drop,check,lowFraction:v.lowFraction,
   tau:stock/p.inj*1e9,turnOff:()=>latest??(latest=b.turnOff(v)),profileAt,at:b.at,test:v,model:"fv",
   get curve(){prepareCurve();return table},get nonmonotone(){prepareCurve();return nonmono}};
}
root.Plasma={base,build};
if(typeof module!=="undefined")module.exports=root.Plasma;
})(globalThis);

