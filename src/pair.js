/* Two coaxial intensity envelopes, in retarded time. Optical power is in W,
   all fields use SI until the returned dose maps are converted to J/cm^3.
   See the report, section 21, for approximations and diagnostic limits. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js");
const {pi,vec,q,e0,c,clip}=L;
const gauss=x=>Math.abs(x)>2.8?0:Math.exp(-4*Math.LN2*x*x);
const norm=Math.sqrt(pi/(4*Math.LN2));
function second(p){
 return {...p,pulse:"gauss",input:"energy",focusMode:"waist",focus:p.focusB,energy:p.energyB,width:p.widthB,waist:p.waistB};
}
function at(p,t){
 const a=1000*p.energy/(norm*p.width)*gauss(t/p.width);
 const b=1000*p.energyB/(norm*p.widthB)*gauss((t-p.delayB)/p.widthB);
 return {a,b,total:a+b};
}
function beam(p){
 const a=L.beam({...p,pulse:"gauss",input:"energy"}),b=L.beam(second(p));
 const energy=a.energy+b.energy;
 const left=Math.min(-2.8*p.width,p.delayB-2.8*p.widthB);
 const right=Math.max(2.8*p.width,p.delayB+2.8*p.widthB);
 // The maximum of a sum need not be at either centre.
 let peak=0;
 for(const [t,h] of [[0,p.width],[p.delayB,p.widthB]]){
   for(let j=-512;j<=512;j++)peak=Math.max(peak,at(p,t+j*h/256).total);
 }
 const info=v=>({energy:v.energy,peak:v.peak,waist:v.waist,zr:v.zr,na:v.na,F:v.F,I:v.I});
 return {...a,energy,peak,duration:peak?energy/peak:0,avg:energy*p.rep*1e6,
  extent:Math.max(-left,right)/p.width,pair:{left,right,A:info(a),B:info(b)}};
}
function timeline(p,b){
 const {left,right}=b.pair;
 const full=p.fullPump&&p.frontModel==="kinetic"&&p.emWave==="causal";
 const lastZ=Math.min(p.depth,Math.max(p.focus,p.focusB)+p.pumpSpan);
 const flight=full?lastZ*1e-6*b.n/c*1e12:0;
 const end=right+flight+p.tail;
 const scale=[.62,1,1.65][p.quality-1]*(p.frontModel==="kinetic"?p.gridT:1),num=Math.ceil(48*scale);
 const times=new Set([left,right,end,0,p.delayB]);
 if(p.delay>left&&p.delay<end)times.add(p.delay);
 for(const [t,h] of [[0,p.width],[p.delayB,p.widthB]]){
   for(let i=1-num;i<num;i++)times.add(t+2.8*h*i/num);
   // Resolve relaxation even in the dark interval of a widely separated pair.
   for(let d=Math.min(h/22,p.ep/6,.14)/scale;t+d<end;d*=1+(p.frontModel==="kinetic"?.085:.17)/scale)times.add(t+d);
 }
 if(p.frontModel==="kinetic"&&p.emWave==="causal"){
   for(const [center,width] of [[0,p.width],[p.delayB,p.widthB]]){
     const dt=Math.min(.09,width/9)/p.gridT;
     const count=Math.ceil(2.8*width/dt);
     const step=2.8*width/count;
     const downstream=Math.ceil(flight/step);
     if(count+downstream>80000)throw Error("Сократите длительность для временного расчёта.");
     for(let i=-count;i<=count+downstream;i++)times.add(center+(full?step*i:2.8*width*i/count));
   }
 }
 const ts=[...times].sort((a,b)=>a-b).filter((t,i,u)=>!i||t-u[i-1]>1e-10);
 function normalized(t,h,energy){
   const f=ts.map((v,i)=>!i?0:gauss(((v+ts[i-1])*.5-t)/h));
   const integral=f.reduce((s,x,i)=>i?s+x*(ts[i]-ts[i-1])*1e-12:0,0);
   if(!(integral>0))throw Error("Не разрешена длительность компоненты.");
   return f.map(v=>energy*1e-9*v/integral);
 }
 const A=normalized(0,p.width,p.energy),B=normalized(p.delayB,p.widthB,p.energyB);
 return {ts,A,B,pulse:A.map((v,i)=>(v+B[i])/(b.peak||1)),integral:b.duration};
}
// Exact advance for dn/dt = S - gamma*n^2 with constant S on a time slab.
// injected=S*dt; gamma is in m^3/s. Dark decay equals SI Eq. 4-2.
function decay(n,injected,dt,gamma){
 const z=Math.sqrt(gamma*dt*injected),f=z<1e-6?1-z*z/3:Math.tanh(z)/z;
 return (n+injected*f)/(1+gamma*n*dt*f);
}
// Refractive index from the complex Drude permittivity. Supplementary Note 3.
// Evaluate the extinction coefficient without subtracting nearly equal numbers.
function drude(p,b){
 const k0=2*pi/(p.lambda*1e-9),omega=k0*c,ratio=3e14/omega;
 const v=q*q/(e0*.18*9.1093837e-31*(omega**2+9e28));
 return n=>{
   const re=b.n*b.n-v*n,im=v*n*ratio;
   const nr=Math.sqrt((Math.hypot(re,im)+re)*.5);
   return {index:nr-b.n,alpha:k0*im/nr};
 };
}
// Partition each axial slab by the union of both moving annular grids and the
// fixed transport grid. No interpolation of intensity across a focus.
function sections(g,b1,b2){
 const layers=[],N=g.rays;
 for(let i=0;i<g.nz;i++){
   const h1=b1.radius(g.z[i])*b1.uMax/N,h2=b2.radius(g.z[i])*b2.uMax/N;
   const a=[],b=[],cell=[],area=[];
   let j=0,k=0,r=0,lo=0;
   while(j<N||k<N){
     const x=j<N?(j+1)*h1:Infinity,y=k<N?(k+1)*h2:Infinity;
     const hi=Math.min(x,y,g.R[r+1]);
     if(!Number.isFinite(hi)||r>=g.nr)throw Error("Пучок за пределами радиальной сетки.");
     if(hi>lo){a.push(j);b.push(k);cell.push(i*g.nr+r);area.push(pi*(hi-lo)*(hi+lo))}
     if(hi===x)j++;if(hi===y)k++;if(hi===g.R[r+1])r++;
     lo=hi;
   }
   layers.push({a:Int32Array.from(a),b:Int32Array.from(b),cell:Int32Array.from(cell),area:Float64Array.from(area),h1,h2});
 }
 return layers;
}
function make(p,b,g,time){
 const pb=second(p),bb=L.beam(pb),n=g.rays,k0=2*pi/(p.lambda*1e-9);
 const plasma=drude(p,b),wang=p.pairLaw==="wang";
 const front=p.frontModel!=="off"?root.SiFront.scatter(p,b,g):null;
 const linearDrude=q*q/(2*b.n*e0*(k0*c)**2*(9.1093837e-31/(1/.26+1/.39)));
 const slabs=sections(g,b,bb);
 const tags=vec(g.k),birthA=vec(g.k),energyA=vec(g.k),energyB=vec(g.k),fromA=vec(g.k),fromB=vec(g.k);
 const path=(pr,beam)=>({
   prob:L.radialWeights(g,beam,pr),
   wave:pr.propagation==="wave"?root.Wave.lens(pr,beam,g):null,
   power:vec(n),I:vec(n+1),exit:vec(n+1),phase:vec(n+1),
   injected:0,out:0,loss:0,back:0,returned:0
 });
 const A=path(p,b),B=path(pb,bb);
 const state={backWave:p.frontModel==="kinetic"?vec(g.k):null,liquidAbs:0,energyA,energyB,fromA,fromB,impactPairs:0,crossTPA:0,plasmaAbs:0,writeOnSeed:0,seedOnWrite:0};
 const iter=front?.channels?{
   incoming:vec(g.k),electric:vec(g.k),quadratic:vec(g.k),
   maxResidual:0,maxIterations:0,failedSteps:0,steps:0
 }:null;
 const phase={kerr:0,drude:0,wave:A.wave?{edgeFraction:0,maxPhaseStep:0,peakTransmission:0}:null};
 function start(u,power,dt){
   u.injected+=power*dt;
   for(let j=0;j<n;j++)u.power[j]=u.prob[j]*power;
   u.wave?.start(u.power);
 }
 function before(u,i,h){
   u.wave?.half(i,u.power);
   const area=pi*h*h;
   for(let j=0;j<n;j++)u.I[j]=u.power[j]/(area*(2*j+1));
   u.exit.fill(0);u.phase.fill(0);
 }
 function after(u,i){
   for(let j=0;j<n;j++){
     if(u.wave&&u.power[j]>0)u.wave.update(j,u.exit[j]/u.power[j],u.exit[j]>0?u.phase[j]/u.exit[j]:0);
     u.power[j]=u.exit[j];
   }
   u.wave?.half(i,u.power);
 }
 // At a fixed material snapshot, alternate the backward scattering solve
 // with a forward diffraction pass. Only the final pass deposits energy.
 function converge(density,liquid,aIn,bIn){
   let residual=Infinity,j=0;
   const peak=Math.max(aIn/(pi*b.waist**2),bIn/(pi*bb.waist**2));
   const epsilon=peak*2e-6;
   iter.electric.fill(0);iter.quadratic.fill(0);
   while(j<18){
     j++;
     front.update(density,liquid,iter.electric,iter.quadratic);
     iter.incoming.fill(0);
     start(A,aIn,0);start(B,bIn,0);
     for(let i=0;i<g.nz;i++){
       const m=slabs[i],dz=g.dz[i];
       before(A,i,m.h1);before(B,i,m.h2);
       for(let h=0;h<m.area.length;h++){
         const ia=m.a[h],ib=m.b[h],idx=m.cell[h],area=m.area[h];
         const a=A.I[ia],b=B.I[ib],input=a+b;
         if(input<=0)continue;
         const tau=front.att[idx]*dz,proportion=(1-front.R[idx])*Math.exp(-tau);
         const avg=tau<1e-9?1:-Math.expm1(-tau)/tau;
         iter.incoming[idx]+=input*(1-front.R[idx])*avg*(area/g.area[idx%g.nr]);
         const angle=k0*dz*(front.n[idx]-Aindex);
         const pa=a*area*proportion,pb=b*area*proportion;
         A.exit[ia]+=pa;B.exit[ib]+=pb;
         A.phase[ia]+=pa*angle;B.phase[ib]+=pb*angle;
       }
       after(A,i);after(B,i);
     }
     residual=0;
     let magnitude=0;
     for(let i=0;i<g.k;i++){
       const target=iter.incoming[i]*front.moments.kerr[i];
       const quad=iter.incoming[i]*front.moments.tpa[i]/front.moments.kerr[i];
       if(iter.incoming[i]>epsilon||iter.electric[i]>epsilon){
         const dz=g.dz[Math.floor(i/g.nr)];
         magnitude=Math.max(magnitude,k0*Math.abs(p.kerr)*1e-4*dz*target,dz*b.beta*quad);
         residual=Math.max(residual,k0*Math.abs(p.kerr)*1e-4*dz*Math.abs(target-iter.electric[i]),
           dz*b.beta*Math.abs(quad-iter.quadratic[i]));
       }
       iter.electric[i]+=(j===1?1:.65)*(target-iter.electric[i]);
       iter.quadratic[i]+=(j===1?1:.65)*(quad-iter.quadratic[i]);
     }
     if(residual<=p.pumpTol&&(j>1||magnitude<.00001))break;
   }
   iter.steps++;iter.maxResidual=Math.max(iter.maxResidual,residual);
   iter.maxIterations=Math.max(iter.maxIterations,j);
   if(residual>p.pumpTol)iter.failedSteps++;
   front.update(density,liquid,iter.electric,iter.quadratic);
 }
 const Aindex=b.n;
 function step(s,dt,density,dN,dU,F,liquid){
   A.returned=B.returned=0;
   birthA.fill(0);
   let one=0,two=0,passive=0,generated=0,transmitted=0,kerr=0,index=0;
   const aIn=time.A[s]*b.eff,bIn=time.B[s]*b.eff;
   if(aIn+bIn>0){
     if(iter)converge(density,liquid,aIn,bIn);
     else if(front)front.update(density,liquid);
     start(A,aIn,dt);start(B,bIn,dt);
     for(let i=0;i<g.nz;i++){
       const m=slabs[i],dz=g.dz[i];
       before(A,i,m.h1);before(B,i,m.h2);
       for(let j=0;j<m.area.length;j++){
         const ia=m.a[j],ib=m.b[j],idx=m.cell[j],area=m.area[j];
         const a=A.I[ia],w=B.I[ib],raw=a+w;
         if(!(raw>0))continue;
         const si=g.active[i],nc=density[idx],ra=a/raw,rb=w/raw;
         const R=front?front.R[idx]:0,I=raw*(1-R);
         if(R){A.returned+=a*R*area;B.returned+=w*R*area}
         if(!(I>0))continue;
         const optical=!front&&wang&&nc>0?plasma(nc):null;
         const dn=front?front.n[idx]-b.n:optical?optical.index:-linearDrude*nc;
         const fc=front?front.att[idx]:optical?optical.alpha:p.fca*1e-4*nc;
         const alpha=iter?fc:si*(b.alpha+p.parasitic*100+fc);
         const moments=front?.moments;
         if(moments&&raw>1e-10)state.backWave[idx]=Math.max(state.backWave[idx],moments.ratio[idx]);
         const [exit,lin,tpa]=L.attenuation(I,alpha,(iter?0:si*b.beta)*(moments?.tpa[idx]??1)*(liquid&&p.meltOptics==="liquid"?1-liquid[idx]:1),dz);
         const angle=si*k0*dz*((iter?0:p.kerr)*1e-4*(moments?.kerr[idx]??1)*(I+exit)*.5+dn);
         if(!j&&si){kerr+=k0*dz*p.kerr*1e-4*(moments?.kerr[idx]??1)*I;index+=k0*dz*Math.abs(dn)}
         const oa=ra*exit*area,ob=rb*exit*area;
         A.exit[ia]+=oa;B.exit[ib]+=ob;
         A.phase[ia]+=oa*angle;B.phase[ib]+=ob*angle;
         if(phase.wave&&I>0)phase.wave.maxPhaseStep=Math.max(phase.wave.maxPhaseStep,Math.abs(angle));
         const dE=area*dt,du=(lin+tpa)*dE;
         const eg=iter?du*front.channels.spa[idx]:alpha?lin*dE*b.alpha/alpha:0;
         const ee=iter?du*front.channels.tpa[idx]:tpa*dE;
         const plasmaLoss=alpha?lin*dE*fc/alpha:0;
         const fca=iter?du*front.channels.free[idx]:front?plasmaLoss*front.share[idx]:plasmaLoss;
         state.liquidAbs+=iter?du*front.channels.liquid[idx]:plasmaLoss-fca;
         const induced=wang?p.ionShare*fca*Math.max(0,1-nc/5e28)/(1.5*b.m.gap*q):0;
         const pairs=(eg+.5*ee)/b.photon+induced;
         const inv=1/g.volume[idx],fa=nc>0?clip(tags[idx]/nc,0,1):0;
         const ba=fca*rb*fa,ab=fca*ra*(1-fa);
         state.writeOnSeed+=ba;state.seedOnWrite+=ab;state.plasmaAbs+=fca;
         state.impactPairs+=induced;state.crossTPA+=2*ra*rb*ee;
         fromA[idx]+=ba*inv;fromB[idx]+=ab*inv;
         A.loss+=du*ra;B.loss+=du*rb;
         energyA[idx]+=du*ra*inv;energyB[idx]+=du*rb*inv;
         one+=eg;two+=ee;passive+=iter?du-eg-ee:lin*dE-eg;generated+=pairs;
         dN[idx]+=pairs*inv;birthA[idx]+=ra*pairs*inv;dU[idx]+=du*inv;
         F[idx]+=I*dE*dz*inv;
       }
       after(A,i);after(B,i);
     }
     for(const u of [A,B]){
       u.back+=u.returned*dt;
       for(let j=0;j<n;j++){u.out+=u.power[j]*dt;transmitted+=u.power[j]*dt}
       if(u.wave)for(const key of Object.keys(phase.wave))phase.wave[key]=Math.max(phase.wave[key],u.wave.stats[key]);
     }
     phase.kerr=Math.max(phase.kerr,kerr);phase.drude=Math.max(phase.drude,index);
   }
   return {one,two,passive,generated,transmitted};
 }
 function finish(){
   for(const v of [energyA,energyB,fromA,fromB])for(let i=0;i<v.length;i++)v[i]*=1e-6;
   const stats=u=>({entered:u.injected,absorbed:u.loss,transmitted:u.out,reflected:u.back,error:Math.abs(u.injected-u.loss-u.out-u.back)/Math.max(1e-40,u.injected)});
   return {...state,iteration:iter?{residual:iter.maxResidual,maxIterations:iter.maxIterations,failed:iter.failedSteps,steps:iter.steps}:null,reflected:A.back+B.back,enz:front?.enz,A:stats(A),B:stats(B),zA:L.peakZone(g,energyA).z,zB:L.peakZone(g,energyB).z,zBA:L.peakZone(g,fromA).z};
 }
 return {step,phase,tags,birthA,finish,returned:()=>({returnA:A.returned,returnB:B.returned})};
}
root.PulsePair={at,beam,second,timeline,decay,drude,make};
if(typeof module!=="undefined")module.exports=root.PulsePair;
})(globalThis);
