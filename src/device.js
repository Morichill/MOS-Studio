/* Compact device response to an axisymmetric perturbation. Currents reported in mA
   for planar channels, current density A/cm² for IGBT. All interior lengths in m. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js");
const {q,e0,kB,h,pi,sq,vec,clip}=L;
const M=root.MosPhysics||require("./mos.js");
const P=root.Plasma||require("./plasma.js");
const soft=x=>Math.max(0,x)+Math.log1p(Math.exp(-Math.abs(x)));
function gate(p){
 const het=p.type==="gan"||p.type==="gaas",V=kB*p.T0/q;
 if(het){
   const mass=p.type==="gan"?.2:.067,er=p.type==="gan"?9.5:12.9;
   const Cq=q*q*mass*9.1093837e-31/(pi*sq(h/(2*pi)));
   const C=1/(p.barrier*1e-9/(p.epsBar*e0)+p.quantum*1e-9/(er*e0)+1/Cq);
   return {C,Cq,Vt:p.vtTrim-q*p.ns*1e4/C,het,mass};
 }
 // Threshold with a bounded depletion sheet in fully depleted SOI.
 const Eg=T=>1.17-4.73e-4*T*T/(T+636);
 const ni=1e10*(p.T0/300)**1.5*Math.exp(Eg(300)*q/(2*kB*300)-Eg(p.T0)/(2*V));
 const phi=V*Math.log(p.NA/ni),C=e0*p.kox/(p.tox*1e-9);
 const wdep=Math.sqrt(2*e0*11.7*Math.max(0,2*phi+p.vsb)/(q*p.NA*1e6));
 const dep=p.type==="mos"&&p.stack==="soi"?Math.min(wdep,p.film*1e-9):wdep;
 const Vt=p.work-q*p.qox*1e4/C+2*phi+q*p.NA*1e6*dep/C+p.vtTrim;
 return {C,Vt,phi,ni,wdep,dep,het};
}
// 1D ambipolar transport for the high-injection part of the IGBT.
// The entry to the drift zone is the emitter end; x increases towards collector.
function makeBase(p,g,profile,after=false){
 if(p.solver==="fv")return P.build(p,g,profile,after);
 const z=[];
 for(let i=0;i<g.nz;i++)if(g.x[i]>=p.driftStart*1e-6)z.push(i);
 z.sort((i,j)=>g.x[i]-g.x[j]);
 const n=z.length;
 if(n<2)throw Error("Увеличьте толщину или разрешение дрейфовой базы.");
 const dx=vec(n),D=vec(n),invTau=vec(n),lo=vec(n),hi=vec(n),mn=vec(n),mp=vec(n);
 for(let j=0;j<n;j++){
   const k=z[j],v=profile[k];
   dx[j]=g.dz[k];
   const f=1/(1+v/p.scatter);
   mn[j]=p.bulkMu*f*1e-4;mp[j]=p.bulkMup*f*1e-4;
   D[j]=2*mn[j]*mp[j]/(mn[j]+mp[j])*kB*p.T0/q;
   invTau[j]=1e9/p.tau+p.sigma*p.thvel*v;
   if(j){
     const fc=2/(dx[j]/D[j]+dx[j-1]/D[j-1]);
     lo[j]=fc/dx[j];hi[j-1]=fc/dx[j-1];
   }
 }
 const S=p.extract/(1+p.extract*.5*dx[0]/D[0]);
 const U=p.offExtract/(1+p.offExtract*.5*dx[n-1]/D[n-1]);
 function solve(prev,dt){
   const t=vec(n),out=vec(n),inv=dt?1/dt:0;
   for(let j=0;j<n;j++){
     let diag=invTau[j]+lo[j]+hi[j]+inv;
     if(!j)diag+=S/dx[0];
     if(j===n-1&&prev)diag+=U/dx[j];
     const injection=(j===0?p.splitInj:j===n-1?1-p.splitInj:0);
     const rhs=prev?prev[j]*inv:injection*p.inj*1e4/(q*dx[j]);
     const d=1/(diag-(j?lo[j]*t[j-1]:0));
     t[j]=hi[j]*d;out[j]=d*(rhs+(j?lo[j]*out[j-1]:0));
   }
   for(let j=n-2;j>=0;j--)out[j]+=t[j]*out[j+1];
   return out;
 }
 const y=solve(null,0);
 const sheet=a=>a.reduce((s,v,j)=>s+dx[j]*v,0);
 const stored=sheet(y)*q*1e-4; // C/cm² per A/cm²
 const front=y[0]*S*q*1e-4;
 const loss=y.reduce((s,v,j)=>s+v*dx[j]*invTau[j],0)*q*1e-4;
 const check=Math.abs(p.inj-front-loss)/p.inj;
 const lowFraction=y.reduce((s,v,j)=>s+(v*p.jTest<p.ND*1e6?dx[j]:0),0)/dx.reduce((s,v)=>s+v,0);
 function drop(J){
   if(J<=0)return 0;
   let v=0;
   for(let j=0;j<n;j++){
     const sigma=q*(mn[j]*p.ND*1e6+(mn[j]+mp[j])*y[j]*J);
     v+=J*1e4*dx[j]/sigma;
   }
   return v;
 }
 function turnOff(){
   const data=[];
   let a=y,t=0,dt=Math.min(1e-9,p.tau*1e-11,stored/p.inj*.02),t10=null,absorbed=0,recombined=0;
   for(let m=0;m<310;m++){
     const Q=sheet(a)*q*1e-4,flux=(a[0]*S+a[n-1]*U)*q*1e-4;
     if(Q<=.1*stored&&t10===null){
       const last=data.at(-1),v=Q/stored;
       t10=last.t+(t*1e9-last.t)*(last.fraction-.1)/(last.fraction-v);
     }
     data.push({t:t*1e9,fraction:Q/stored,I:flux*p.jTest,Q:Q*1e6*p.jTest});
     if(Q<stored*1e-6)break;
     a=solve(a,dt);t+=dt;
     absorbed+=dt*(a[0]*S+a[n-1]*U)*q*1e-4;
     recombined+=dt*q*1e-4*a.reduce((s,v,j)=>s+v*dx[j]*invTau[j],0);
     dt*=1.078;
   }
   return {data,t10,collected:absorbed/stored,rec:recombined/stored,err:Math.abs(1-(absorbed+recombined)/stored-data.at(-1).fraction)};
 }
 return {indices:z,y,D,mn,mp,invTau,stored,front,loss,check,lowFraction,drop,turnOff,tau:stored/p.inj*1e9};
}
function detailed(result,base){
 const {p,g,depth}=result;
 const zero=vec(g.nz);
 const state=after=>{
   const mos=M.make(p,g,after?depth:zero,after,base),point=mos.solve(p.vg,0,true);
   return {mos,point,Vt:mos.Vt,T:p.T0,mu:point.mu,mp:p.mup,C:base.C,photo:0,thermal:1,dg:0};
 };
 const initial=state(false),final=p.deltaOx||p.deltaDit||depth.some(v=>v>0)?state(true):initial;
 function transient(s){
   const dg=q*p.trapSheet*1e4*s.filled*p.trapSign/base.C;
   const thermal=(p.T0/s.Tch)**p.tmob;
   return {...initial,dg,Vt:initial.Vt-dg,T:s.Tch,thermal,mu:initial.mos.solve(p.vg+dg,0).mu*thermal,
      fastFlux:s.fastFlux_mA,bodyFlux:s.bodyFlux_mA};
 }
 return {initial,final,p,g,base,def:final.point.impact,sheet:final.mos.chargeSheet,shift:final.Vt-initial.Vt,transient};
}
function prepare(result){
 const {p,g,depth}=result,base=gate(p);
 if(M.enabled(p))return detailed(result,base);
 const before=vec(g.nz);
 const def=depth.reduce((s,v,i)=>s+v*g.gate[i],0);
 const effLength=p.gateDepth*1e-9*(-Math.expm1(-(g.back-g.front)/(p.gateDepth*1e-9)));
 const sheet=def*effLength*100,shift=-q*sheet*1e4*p.charge/base.C;
 const staticState=(after)=>({
   Vt:base.Vt+(after?shift:0),T:p.T0,mu:p.mu/(1+(after?def/p.scatter:0)),mp:p.mup/(1+(after?def/p.scatter:0)),
   C:base.C,photo:0,bulk:p.type==="igbt"?makeBase(p,g,after?depth:before,after):null
 });
 const initial=staticState(false),final=p.damage==="addedRate"||depth.some(v=>v>0)?staticState(true):{...initial};
 function transient(s){
    const shift=-q*p.trapSheet*1e4*s.filled*p.trapSign/base.C;
    const tempFactor=(p.T0/s.Tch)**p.tmob;
    return {...initial,Vt:base.Vt+shift,mu:p.mu*tempFactor,mp:p.mup*tempFactor,T:s.Tch,photo:s.nsheet*p.collection};
 }
 return {p,g,def,sheet,shift,effLength,base,initial,final,transient};
}
function igbtCap(p,s,Vg){
 const v=2*p.slope*kB*s.T/q;
 const u=v*soft((Vg-s.Vt)/v);
 return {u,gm:p.gmArea*s.mu/400,sat:p.gmArea*s.mu/400*u*u/2};
}
function voltage(p,s,Vg,J){
 if(J===0)return 0;
 const {u,gm,sat}=igbtCap(p,s,Vg);
 if(J>sat)return Infinity;
 const channel=2*J/gm/(u+Math.sqrt(Math.max(0,u*u-2*J/gm)));
 const v=2*kB*s.T/q;
 const junction=v*Math.log1p(J/100*Math.expm1(p.vJ/v));
 return junction+channel+s.bulk.drop(J)+J*p.ron*.001;
}
function igbtCurrent(p,s,Vg,Vd){
 const {sat}=igbtCap(p,s,Vg);
 if(Vd<=0||sat<1e-20)return 0;
 let low=0,high=sat;
 if(s.bulk.model==="fv"&&s.bulk.nonmonotone){
   // Track the first crossing on a current ramp, expose ambiguity to the interface.
   for(const a of s.bulk.curve){
     if(a.J>=sat)break;
     if(voltage(p,s,Vg,a.J)>=Vd){high=a.J;break}
     low=a.J;
   }
 }
 if(high===sat&&voltage(p,s,Vg,sat)<=Vd)return sat;
 for(let j=0;j<42;j++){
   const mid=.5*(low+high);
   if(voltage(p,s,Vg,mid)>Vd)high=mid;else low=mid;
 }
 return .5*(low+high);
}
function channel(p,s,Vg,Vd){
 if(s.mos)return s.mos.current(Vg+s.dg,Vd,s.thermal);
 if(p.type==="igbt")return igbtCurrent(p,s,Vg,Vd);
 const mu=s.mu*1e-4,W=p.W*1e-6,length=p.L*1e-6,vt=kB*s.T/q;
 const F=v=>soft(v/(2*vt)),u=(Vg-s.Vt)/p.slope,f=F(u);
 const a=mu*2*vt/(p.vsat*1000*length),factor=2*p.slope*mu*s.C*W/length*vt*vt;
 const ideal=d=>{const r=F(u-d);return factor*(f-r)*(f+r+a*f*r)/((1+a*f)*(1+a*r))};
 const i=ideal(Vd);
 if(p.contact===0||Vd===0||i===0)return 1e3*i;
 // Lumped series drop in the drain path, normalized to width in mm.
 const resistance=p.contact*1e3/p.W;
 let l=0,r=Math.min(i,Vd/resistance);
 for(let j=0;j<35;j++){
   const a=(l+r)/2;
   if(a>ideal(Vd-resistance*a))r=a;else l=a;
 }
 return .5*(l+r)*1e3;
}
function direct(p,s,Vd,Vg=p.vg){
 if(s.mos){const a=M.opticalCurrent(p,s,Vg,Vd);return a.primary+a.bipolar}
 if(!s.photo||!Vd)return 0;
 const igbt=p.type==="igbt",length=(igbt?p.depth-p.driftStart:p.L)*1e-6,E=Vd/length;
 const v=(mu,max)=>mu*1e-4*E/Math.hypot(1,mu*1e-4*E/max);
 const speed=v(igbt?p.bulkMu:s.mu,p.vsat*1e3)+v(igbt?p.bulkMup:s.mp,p.vsat*800);
 // q times the collected areal excess, weighted with the inverse transit time.
 return igbt?q*s.photo*speed/length:q*s.photo*1e4*speed*p.W*1e-6*1e3;
}
function current(p,s,Vg,Vd){return channel(p,s,Vg,Vd)+direct(p,s,Vd,Vg)}
function transconductance(p,s,Vg,Vd){
 return (channel(p,s,Vg+.0001,Vd)-channel(p,s,Vg-.0001,Vd))/.0002;
}
function nsheet(p,s,Vg){
 if(s.mos)return s.mos.solve(Vg+s.dg,0).ns;
 const v=p.slope*kB*s.T/q;
 return s.C*v*soft((Vg-s.Vt)/v)/q*1e-4;
}
function iv(r,index=r.tIndex){
 const {p,dev:d,signal}=r,s=d.transient(signal[index]);
 const states=[d.initial,s,d.final];
 const u=(vg,vd,x)=>{
   const [before,during,after]=states.map(v=>current(p,v,vg,vd));
   return {x,before,during,after,delta:after-before,photo:during-before};
 };
 const out=[],transfer=[];
 for(let j=0;j<=60;j++){
   const vd=p.vdMax*j/60,vg=p.vgMin+(p.vgMax-p.vgMin)*j/60;
   out.push(u(p.vg,vd,vd));
   const a=u(vg,p.vd,vg);a.g0=transconductance(p,d.initial,vg,p.vd);a.g1=transconductance(p,d.final,vg,p.vd);
   a.n0=nsheet(p,d.initial,vg);a.n1=nsheet(p,d.final,vg);
   transfer.push(a);
 }
 return {out,transfer};
}
function evaluate(r){
 const {p,g,signal}=r,d=prepare(r);
 r.dev=d;
 const igbt=p.type==="igbt";
 if(M.enabled(p))r.collection=M.kinetics(p,signal);
 r.unit=igbt?"А/см²":"мА";
 const Vg=p.vg,Vd=p.vd,before=current(p,d.initial,Vg,Vd),after=current(p,d.final,Vg,Vd);
 let filtered=0,integral=0,bipolarCharge=0,lastGain=0,index=0,peak=0,low=0,filteredIndex=0;
 for(let j=0;j<signal.length;j++){
   const a=signal[j],dt=j?a.t-signal[j-1].t:0,s=d.transient(a);
   if(s.mos)Object.assign(a,M.opticalCurrent(p,s,Vg,Vd));
   a.direct=direct(p,s,Vd);a.channel=channel(p,s,Vg,Vd)-before;
   a.delta=a.channel+a.direct;a.current=before+a.delta;a.mu=s.mu;a.vt=s.Vt;
   filtered=p.rc===0?a.delta:filtered+(a.delta-filtered)*(-Math.expm1(-dt/p.rc));a.filtered=filtered;
   if(s.mos){
     // Integrate the exact carrier outflow, with endpoint-averaged gain.
     const gain=M.opticalCurrent(p,{...s,bodyFlux:1},Vg,Vd).bipolar;
     if(j){
       const prev=signal[j-1];
       bipolarCharge+=q*1e15*.5*(gain+lastGain)*(a.releasedHoles-prev.releasedHoles);
       integral+=.5*(prev.channel+a.channel)*dt;
     }
     lastGain=gain;
   }else integral+=a.delta*dt;
   if(Math.abs(p.delay-a.t)<Math.abs(p.delay-signal[index].t))index=j;
   if(Math.abs(a.delta)>Math.abs(signal[peak].delta))peak=j;
   if(Math.abs(a.filtered)>Math.abs(signal[filteredIndex].filtered))filteredIndex=j;
   if(a.delta<signal[low].delta)low=j;
 }
 r.tIndex=index;
 const prop=s=>({mu:s.mu,vt:s.Vt,gm:transconductance(p,s,Vg,Vd),ns:nsheet(p,s,Vg),
   ...(igbt?{Vce:voltage(p,s,Vg,p.jTest),stored:s.bulk.stored*1e6*p.jTest,tau:s.bulk.tau,tail:s.bulk.turnOff()}: {})});
 r.electrical={before,after,change:after-before,delta:before>1e-15?(after/before-1)*100:null,pre:prop(d.initial),post:prop(d.final),index:peak,
   peak:signal[peak],min:signal[low],filtered:signal[filteredIndex],integral:integral*(igbt?.001:1),qUnit:igbt?"нКл/см²":"фКл"};
 // Both IGBT solvers enumerate each drift cell once, in physical x order.
 const baseIndex=igbt?new Int32Array(g.nz).fill(-1):null;
 if(igbt)d.final.bulk.indices.forEach((cell,j)=>{baseIndex[cell]=j});
 const gn=Array.from(g.z,(z,i)=>{
   const Nt=r.depth[i],f=1/(1+Nt/p.scatter),j=igbt?baseIndex[i]:-1;
   const base=j>=0?(d.initial.bulk.profileAt?.[j].muN??p.bulkMu):p.mu;
   return {z:z*1e6,x:g.x[i]*1e6,medium:g.media[i],Nt,mu0:g.active[i]?base:null,mu:g.active[i]?base*f:null,
    tau:j>=0&&d.final.bulk.profileAt?d.final.bulk.profileAt[j].tauEffective_ns:g.active[i]?1e9/(1e9/p.tau+p.thvel*p.sigma*Nt):null,
    plasma0:j>=0?d.initial.bulk.y[j]*p.jTest*1e-6:null,plasma:j>=0?d.final.bulk.y[j]*p.jTest*1e-6:null};
 });
 if(M.enabled(p)){
   const props=state=>{
     const gm=transconductance(p,state,Vg,Vd),v=state.Vt-.15;
     const i0=channel(p,state,v-.005,Vd),i1=channel(p,state,v+.005,Vd);
     const swing=i1>i0&&i0>0?10/Math.log10(i1/i0):null;
     return {Vt:state.Vt,gm,swing,mu:state.mu,Ioff:channel(p,state,0,Vd),Ion:channel(p,state,p.vgMax,Vd),ns:state.point.ns,field:state.point.field,
      psi:state.point.psi,it:state.point.it_Cm2,oxide:state.mos.oxide,...state.mos.diagnostics()};
   };
   const pre=props(d.initial),post=props(d.final);
   const at=d.transient(signal[peak]);
   const primary=signal[peak].primary,bipolar=signal[peak].bipolar;
   const trap=channel(p,{...at,thermal:1},Vg,Vd)-before;
   const thermal=signal[peak].channel-trap;
   r.mos={pre,post,trap,thermal,primary,bipolar,
     charge_fC:q*1e15*r.collection.out*(-Math.expm1(-Vd/p.collectionBias)),
     bipolar_fC:bipolarCharge};
   r.electrical.integral+=r.mos.charge_fC+bipolarCharge;
   r.check.terminal=r.collection.err;
 }
 r.profiles=gn;
 return r;
}
root.Device={gate,makeBase,prepare,channel,current,direct,igbtCap,voltage,nsheet,transconductance,iv,evaluate};
if(typeof module!=="undefined")module.exports=root.Device;
})(globalThis);
