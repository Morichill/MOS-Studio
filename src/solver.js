/* MOS Studio. All equations use SI except external input, time (ps), currents (µA)
   and event rates (per ps). N and P count EXCESS particles per cell. */
(function(root){
"use strict";
if(typeof require==="function" && !root.SI300) require("./silicon.js");
const q=1.602176634e-19, hc=6.62607015e-34*299792458, eps=8.8541878128e-12;
const UT=1.380649e-23*300/q, ox=3.9*eps, si=11.7*eps;
const defaults={L:250,W:1,film:50,tox:5,box:145,vg:0.48,vd:0.5,vt:0.35,
  slope:1.35,mu:340,mup:130,vs:100,sp:300,tau:100,eta:0.85,cs:2,
  lambda:532,power:5,width:2,pulse:"rect",trans:1,opt:"multi",feedback:true,
  cells:32,refine:1,end:60,delay:1,vdMax:1,vgMax:1,rc:0};
const presets={
 base:{},
 short:{L:50,vg:0,vd:0.5,power:50,width:1,end:40,delay:0.5,sp:500},
 red:{lambda:650,vg:0.25,power:0.1,width:20,end:150,delay:10},
 off:{vg:0.12,lambda:532,width:0.8,pulse:"gauss",delay:1,power:2,end:40},
 stack:{opt:"stack",width:3,pulse:"gauss",end:65,delay:2},
 slow:{sp:80,rc:6,end:220,delay:8}
};
const limits={L:[30,1500],W:[0.05,100],film:[5,300],tox:[1,30],box:[10,1000],
 vg:[-0.5,2],vd:[0,2],vt:[-0.5,1.5],slope:[1,2.5],mu:[20,1500],mup:[10,600],vs:[40,150],
 sp:[1,100000],tau:[0.1,10000],eta:[0,1.5],cs:[0,50],lambda:[400,1100],power:[0,100],
 width:[0.1,200],trans:[0,1],cells:[8,160],refine:[1,8],end:[2,2000],delay:[-400,2000],
 vdMax:[0.05,2],vgMax:[0.05,2],rc:[0,500]};
function check(p){
 for(const [k,[a,b]] of Object.entries(limits)) if(!Number.isFinite(p[k]) || p[k]<a || p[k]>b)throw Error(k+" ∈ ["+a+", "+b+"]");
 if(!Number.isInteger(p.cells)||!Number.isInteger(p.refine)||!["rect","gauss"].includes(p.pulse)||
    !["stack","multi","single"].includes(p.opt)||typeof p.feedback!=="boolean") throw Error("Проверьте параметры сетки и режимы.");
 if(p.end<2*p.width)throw Error("Конец окна должен быть не меньше двух длительностей импульса.");
 if(p.delay>p.end||p.delay< -2*p.width)throw Error("Задержка должна лежать в окне расчёта.");
 return p;
}
const sq=x=>x*x, sum=a=>a.reduce((x,y)=>x+y,0), vec=n=>new Float64Array(n);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],
 mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], norm=a=>sq(a[0])+sq(a[1]),
 div=(a,b)=>mul(a,[b[0]/norm(b),-b[1]/norm(b)]), one=[1,0];
const fresnel=(a,b)=>div(sub(a,b),add(a,b));
function optics(p){
 const l=p.lambda, ix=Math.min(69,Math.floor((l-400)/10)), t=(l-400)/10-ix;
 const interp=j=>root.SI300[ix][j]*(1-t)+root.SI300[ix+1][j]*t;
 const n=interp(1),k=interp(2),nf=1.46,alpha=4*Math.PI*k/(l*1e-9), d=p.film*1e-9;
 const a=[nf,0], b=[n,k], r=fresnel(a,b), R=norm(r), z=Math.exp(-alpha*d);
 // Uniform incident irradiance in oxide. Substrate is a semi-infinite absorber.
 const phase=(index,thick)=>{const phi=4*Math.PI*index*thick/l;return [Math.cos(phi),Math.sin(phi)]};
 const f=phase(nf,p.box), reff=div(mul(r,sub(f,one)),sub(one,mul(mul(r,r),f)));
 const rho=mul(reff,mul(phase(n,p.film),[z,0]));
 const forward=div(add(one,r),add(one,mul(r,rho)));
 const rext=add(r,mul(mul(sub(one,mul(r,r)),rho),div(one,add(one,mul(r,rho)))));
 // Integrated loss via the time-averaged Poynting vector.
 const flux=(u,v)=>{const E=add(u,v),H=mul(b,sub(u,v));return (E[0]*H[0]+E[1]*H[1])/nf};
 const top=flux(forward,mul(forward,rho)), bottom=z*flux(forward,mul(forward,reff));
 const stack=top-bottom, single=(1-R)*(1-z), multi=single/(1-R*z);
 const absorption={single,multi,stack}[p.opt], photon=hc/(l*1e-9);
 const area=p.W*1e-6*p.L*1e-9, rate=p.power*1e9*p.trans*area*absorption/photon*1e-12;
 const duration=p.width*(p.pulse==="gauss"?Math.sqrt(Math.PI/(4*Math.LN2)):1);
 return {n,k,R,alpha,stack,multi,single,stackR:norm(rext),stackT:bottom,absorption,photon,
   rate,pairs:rate*duration,area,fluence:p.power*1e-3*duration};
}
function channel(p,vg,vd,shift=0){
 const F=x=>Math.log1p(Math.exp(x/(2*UT))), u=(vg-p.vt+shift)/p.slope;
 const f=F(u),r=F(u-vd), mu=p.mu*1e-4,L=p.L*1e-9, beta=mu*ox/(p.tox*1e-9)*p.W*1e-6/L;
 const a=mu*2*UT/(p.vs*1000*L);
 return 1e6*2*p.slope*beta*UT*UT*(f-r)*(f+r+a*f*r)/((1+a*f)*(1+a*r));
}
function geometry(p){
 const N=p.cells, h=p.L*1e-9/N, area=h*p.W*1e-6, K=si*p.film*1e-9/(h*h);
 const cap=ox/(p.tox*1e-9)+ox/(p.box*1e-9)+p.cs*1e-3;
 const b=cap/K, a=Math.acosh(1+b/2), weight=vec(N+2);
 // Exact discrete drain weighting potential, with linear extrapolation to faces.
 for(let i=1;i<=N;i++)weight[i]=Math.sinh((i-.5)*a)/(Math.sinh(N*a)*Math.cosh(a/2));
 weight[N+1]=1;
 return {N,h,area,b,weight,factor:q/(area*K),ell:Math.sqrt(si*p.film*1e-9/cap)*1e9};
}
function poisson(g,e,h,phi,tmp){
 // Cell-centred screened Poisson equation with ψ(0)=ψ(L)=0.
 for(let i=0;i<g.N;i++){
   const inv=1/(2+g.b+(i===0||i===g.N-1?1:0)-(i?tmp[i-1]:0));
   tmp[i]=inv;phi[i]=(g.factor*(h[i]-e[i])+(i?phi[i-1]:0))*inv;
 }
 for(let i=g.N-2;i>=0;i--)phi[i]+=tmp[i]*phi[i+1];
}
function rates(g,p,phi,hole,R){
 const sign=hole?-1:1, mu=(hole?p.mup:p.mu)*1e-4, vs=p.vs*1000*(hole?0.8:1);
 const N=g.N;
 for(let j=0;j<=N;j++){
   const dx=g.h*(j===0||j===N?0.5:1);
   const v=p.vd*dx/(N*g.h)+(phi && p.feedback?((j<N?phi[j]:0)-(j?phi[j-1]:0)):0);
   const u=sign*v/UT, D=UT*mu/Math.hypot(1,mu*v/(dx*vs));
   const b=Math.abs(u)<1e-5?1-u/2+u*u/12:u/Math.expm1(u);
   let left=D/dx*b,right=D/dx*(Math.abs(u)<1e-5?b+u:-u/Math.expm1(-u));
   if(hole&&j===0)left*=p.sp/(p.sp+right);
   if(hole&&j===N)right*=p.sp/(p.sp+left);
   R.l[j]=left*1e-12/g.h; R.r[j]=right*1e-12/g.h;
 }
 return R;
}
function matrix(N){return {l:vec(N+1),r:vec(N+1)}}
function implicit(g,R,x,step,src,tmp){
 const N=g.N;
 for(let i=0;i<N;i++){
   const lo=i?step*R.r[i]:0,up=step*R.l[i+1];
   const d=1/(1+step*(R.l[i]+R.r[i+1])-(i?lo*tmp[i-1]:0));
   tmp[i]=up*d;x[i]=(x[i]+src+(i?lo*x[i-1]:0))*d;
 }
 for(let i=N-2;i>=0;i--)x[i]+=tmp[i]*x[i+1];
 let prev=0,I=0;
 for(let i=0;i<=N;i++){
   const curr=i<N?x[i]:0;
   I+=(R.r[i]*prev-R.l[i]*curr)*(g.weight[i+1]-g.weight[i]);prev=curr;
 }
 return I;
}
// Midpoint rule with separate normalization. Rectangular edges are grid nodes.
function timeline(p){
 const w=p.width, a=p.pulse==="rect"?w/2:2*w;
 const grid=new Set([-2*w,-a,0,a,p.delay,p.end]);
 if(a<2*w)for(let i=1;i<14;i++)grid.add(-2*w+1.5*w*i/14);
 const count=(p.pulse==="rect"?40:120)*p.refine;
 for(let i=1;i<count;i++)grid.add(-a+2*a*i/count);
 let dt=Math.min(.025,w/40)/p.refine;
 for(let x=a+dt;x<p.end;x+=dt){grid.add(x);dt*=1+0.032/p.refine}
 const times=Array.from(grid).sort((a,b)=>a-b).filter((v,i,a)=>!i||v-a[i-1]>1e-10);
 const pulse=times.map((x,i)=>{if(!i)return 0; const u=(x+times[i-1])/(2*w);
   return p.pulse==="rect"?+(Math.abs(u)<=.5):(Math.abs(u)<=2?Math.exp(-4*Math.LN2*u*u):0)});
 const area=pulse.reduce((s,y,i)=>i?s+y*(times[i]-times[i-1]):0,0);
 return {times,pulse,area};
}
function simulate(p,options={}){
 check(p);
 const g=geometry(p), N=g.N,o=optics(p), e=vec(N),h=vec(N),phi=vec(N),tmp=vec(N);
 const rn=matrix(N),rp=matrix(N),{times,pulse,area}=timeline(p);
 let qn=0,qp=0,gen=0,rec=0,extE=0,extH=0,filtered=0,qGate=0,err=0,peakPhi=0;
 const dark=channel(p,p.vg,p.vd),rows=[],profiles=[];
 const linear=options.linear,coupled=p.feedback&&!linear;
 const startE=vec(N),startH=vec(N),guess=vec(N),resid=vec(N);
 let maxSteps=0,maxResidual=0;
 rates(g,p,null,false,rn);rates(g,p,null,true,rp);
 for(let i=0;i<times.length;i++){
   const t=times[i], dt=i?t-times[i-1]:0, added=o.pairs*pulse[i]*dt/area;
   gen+=added;
   let ie=0,ih=0,omega=1;
   startE.set(e);startH.set(h);guess.set(phi);
   // Picard iteration of the coupled field/transport step with vector Aitken relaxation.
   for(let it=0; ;it++){
     e.set(startE);h.set(startH);
     if(coupled){rates(g,p,guess,false,rn);rates(g,p,guess,true,rp)}
     ie=dt?implicit(g,rn,e,dt,added/N,tmp):0;
     ih=dt?-implicit(g,rp,h,dt,added/N,tmp):0;
     poisson(g,e,h,phi,tmp);
     if(!coupled)break;
     let mag=0,num=0,den=0;
     for(let j=0;j<N;j++){
       const d=phi[j]-guess[j],diff=d-resid[j];
       mag=Math.max(mag,Math.abs(d));num+=resid[j]*diff;den+=diff*diff;resid[j]=d;
     }
     if(mag<1e-7){maxSteps=Math.max(maxSteps,it+1);maxResidual=Math.max(maxResidual,mag);break}
     if(it>=79||!Number.isFinite(mag))throw Error("Итерации поля не сошлись при t = "+t.toFixed(3)+" пс, Uси = "+p.vd.toFixed(3)+" В. Увеличьте дробление Δt или уменьшите интенсивность.");
     if(it&&den>1e-30)omega=Math.max(.005,Math.min(1,-omega*num/den));
     for(let j=0;j<N;j++)guess[j]+=omega*resid[j];
   }
   extE+=dt*(rn.l[0]*e[0]+rn.r[N]*e[N-1]);extH+=dt*(rp.l[0]*h[0]+rp.r[N]*h[N-1]);
   if(!linear){
     const lost=-Math.expm1(-dt/p.tau);
     for(let j=0;j<N;j++){const v=lost*Math.min(e[j],h[j]);rec+=v;e[j]-=v;h[j]-=v}
   }
   // Local pair removal preserves the right-hand side of Poisson.
   const shift=p.eta*sum(phi)/N, gate=channel(p,p.vg,p.vd,shift)-dark;
   const direct=(ie+ih)*q*1e18, delta=direct+gate;
   filtered=p.rc?filtered+(delta-filtered)*(-Math.expm1(-dt/p.rc)):delta;
   const ne=sum(e),nh=sum(h);
   err=Math.max(err,Math.abs(gen-extE-rec-ne),Math.abs(gen-extH-rec-nh));
   qn+=dt*ie;qp+=dt*ih;qGate+=gate*dt*1e-3;
   for(let j=0;j<N;j++)peakPhi=Math.max(peakPhi,Math.abs(phi[j]));
   rows.push({t,light:pulse[i],ne,nh,shift,gate,direct,delta,filtered,total:dark+delta,
     ie:ie*q*1e18,ih:ih*q*1e18,gen,rec,extE,extH,qd:(qn+qp)*q*1e15,qGate});
   if(!options.lean)profiles.push({e:e.slice(),h:h.slice(),phi:phi.slice()});
   if(options.untilDelay && t>=p.delay-1e-10)break;
 }
 let pi=0,di=0;
 rows.forEach((v,i)=>{if(v.delta>rows[pi].delta)pi=i;if(Math.abs(v.t-p.delay)<Math.abs(rows[di].t-p.delay))di=i});
 const last=rows.at(-1), peak=rows[pi];
 if(!Number.isFinite(peakPhi)||!Number.isFinite(last.delta)||!Number.isFinite(err))throw Error("Расчёт не сошёлся. Уменьшите шаг времени или интенсивность.");
 return {rows,profiles,o,g,dark,peak,pi,di,at:rows[di],last,err:err/Math.max(1,gen),peakPhi,maxSteps,maxResidual,charge:last.qd+last.qGate};
}
function curves(p,result){
 const out=[],transfer=[];
 for(let i=0;i<=40;i++){
   const vd=p.vdMax*i/40, vg=-.2+(p.vgMax+.2)*i/40;
   const run=simulate({...p,vd},{lean:true,untilDelay:true});
   const dark=channel(p,vg,p.vd), gate=channel(p,vg,p.vd,result.at.shift)-dark;
   out.push({x:vd,dark:run.dark,total:run.at.total,direct:run.at.direct,gate:run.at.gate,delta:run.at.delta});
   transfer.push({x:vg,dark,total:dark+gate+result.at.direct,direct:result.at.direct,gate,delta:gate+result.at.direct});
 }
 return {out,transfer};
}

// Continuous-time Monte Carlo check of the drift-diffusion limit.
// Exact exponential waiting times; no Euler time step or self-consistent field.
function particles(p,count=6000,seed=421){
 check(p);
 if(!Number.isInteger(count)||count<1||count>100000||!Number.isInteger(seed))throw Error("Некорректный размер ансамбля или seed.");
 const g=geometry(p),N=g.N, rn=rates(g,p,null,false,matrix(N)),rp=rates(g,p,null,true,matrix(N));
 const reference=simulate({...p,feedback:false,refine:Math.max(p.refine,4)},{linear:true,lean:true,untilDelay:true});
 let s=seed>>>0;
 function rand(){
   let y=s=(s+0x6D2B79F5)>>>0;y=Math.imul(y^(y>>>15),y|1);
   y^=y+Math.imul(y^(y>>>7),y|61);return ((y^(y>>>14))>>>0)/4294967296+.5/4294967296;
 }
 let hops=0;const pe=vec(N),ph=vec(N);
 function walk(k,t,R,hist){
   while(t>0 && k>=0 && k<N){
     const left=R.l[k], total=left+R.r[k+1];
     if(!total || (t+=Math.log(rand())/total)<=0)break;
     k+=rand()*total<left?-1:1;
     if(++hops>25000000)throw Error("Слишком много скачков. Сократите задержку, сетку или ансамбль.");
   }
   if(k>=0&&k<N)hist[k]++;
   return g.weight[k+1];
 }
 let mean=0,m2=0,generated=0;
 for(let i=1;i<=count;i++){
   let t;
   if(p.pulse==="gauss"){
     do{t=Math.sqrt(-2*Math.log(rand()))*Math.cos(2*Math.PI*rand())*p.width/Math.sqrt(8*Math.LN2)}while(Math.abs(t)>2*p.width);
   }else t=p.width*(rand()-.5);
   let val=0;
   if(t<=p.delay){
     generated++;
     const j=Math.floor(rand()*N);
     val=walk(j,p.delay-t,rn,pe)-walk(j,p.delay-t,rp,ph);
   }
   const d=val-mean;mean+=d/i;m2+=d*(val-mean);
 }
 const se=Math.sqrt(m2/(count*Math.max(1,count-1))), scale=reference.o.pairs*q*1e15;
 return {seed,count,hops,generated,pe,ph,mean,se,charge:mean*scale,stderr:se*scale,
   expected:reference.last.qd,ne:sum(pe)/count*reference.o.pairs,nh:sum(ph)/count*reference.o.pairs};
}
// Interacting macro-particles. Deposit charges as cell histograms and solve
// screened Poisson between time slabs. A jump to a contact terminates a path.
function ensemble(p,count=6000,seed=421,until=p.delay){
 check(p);
 if(!Number.isInteger(count)||count<1||count>100000||!Number.isInteger(seed)||!Number.isFinite(until)||until>p.end||until< -2*p.width)
   throw Error("Проверьте параметры ансамбля");
 const g=geometry(p),N=g.N,o=optics(p),weight=o.pairs/count;
 let s=seed>>>0,hops=0,moves=0;
 function random(){
   s=(Math.imul(s,1664525)+1013904223)>>>0;
   return (s+.5)/4294967296;
 }
 let ne=vec(N),nh=vec(N),xn=vec(N),xh=vec(N),phi=vec(N),tmp=vec(N),e=vec(N),h=vec(N);
 const rn=matrix(N),rp=matrix(N),{times,pulse,area}=timeline({...p,delay:until});
 let born=0,cdf=0,died=0,exitN=0,exitH=0,Qdir=0,Qgate=0;
 const offset=random(),rows=[],dark=channel(p,p.vg,p.vd);
 function move(k,time,R,hist){
   if(++moves>25000000)throw Error("Сократите ансамбль или задержку для расчёта на сетке.");
   const w0=g.weight[k+1];
   while(k>=0&&k<N){
     const left=R.l[k],total=left+R.r[k+1];
     if(!total||(time+=Math.log(random())/total)<=0)break;
     k+=random()*total<left?-1:1;
     if(++hops>35000000)throw Error("Слишком много скачков. Уменьшите число частиц, ячеек или задержку.");
   }
   if(k>=0&&k<N)hist[k]++;
   else if(R===rn)exitN++;else exitH++;
   return g.weight[k+1]-w0;
 }
 for(let i=1;i<times.length&&times[i]<=until+1e-10;i++){
   const dt=times[i]-times[i-1];
   rates(g,p,phi,false,rn);rates(g,p,phi,true,rp);
   xn.fill(0);xh.fill(0);
   let dw=0;
   for(let j=0;j<N;j++){
     for(let k=0;k<ne[j];k++)dw+=move(j,dt,rn,xn);
     for(let k=0;k<nh[j];k++)dw-=move(j,dt,rp,xh);
   }
   cdf+=pulse[i]*dt/area;
   const target=Math.min(count,Math.floor(count*cdf+offset));
   while(born<target){
     const j=Math.floor(random()*N),time=random()*dt;
     dw+=move(j,time,rn,xn)-move(j,time,rp,xh);born++;
   }
   [ne,xn]=[xn,ne];[nh,xh]=[xh,nh];
   const prob=-Math.expm1(-dt/p.tau);
   for(let j=0;j<N;j++){
     const pairs=Math.min(ne[j],nh[j]);
     for(let k=0;k<pairs;k++)if(random()<prob){died++;ne[j]--;nh[j]--}
     e[j]=ne[j]*weight;h[j]=nh[j]*weight;
   }
   poisson(g,e,h,phi,tmp);
   const shift=p.eta*sum(phi)/N;
   Qdir+=dw*weight*q*1e15;
   Qgate+=(channel(p,p.vg,p.vd,shift)-dark)*dt*1e-3;
   rows.push({t:times[i],ne:sum(e),nh:sum(h),shift,qd:Qdir,qGate:Qgate});
 }
 return {count,seed,weight,hops,rows,generated:born,recombined:died,exitN,exitH,
   balance:Math.max(Math.abs(born-died-exitN-sum(ne)),Math.abs(born-died-exitH-sum(nh))),
   direct:Qdir,gate:Qgate,ne:sum(e),nh:sum(h),e,h,phi};
}
root.MOS={defaults,presets,limits,check,optics,channel,geometry,poisson,rates,simulate,curves,particles,ensemble,UT,q};
if(typeof module!=="undefined")module.exports=root.MOS;
})(globalThis);
