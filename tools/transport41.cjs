"use strict";
// Rebuild deterministic comparisons and the weak-field Si ensemble.
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
const {Worker,isMainThread,parentPort,workerData}=require("node:worker_threads");
const {create,arora,neutralLimit}=require("../src/transport41.js");
const {q,e0,kB,h}=require("../src/physics.js"),V=require("../src/valleys.js");
const {uniform}=require("./free38.cjs");
const {seeds,critical}=require("../src/replicas.js");
const {relative}=require("./bulk40.cjs");
const {csv}=require("../src/experiment.js"),read=require("./study-table.cjs");
const T=300,donor=1.2e13,excess=1e16,charged=1e16,screen=2*excess+donor;
const model=create({temperature_K:T});
const mean=values=>values.reduce((sum,v)=>sum+v,0)/values.length;
const pct=(value,ref)=>100*(value/ref-1);

function designs(){
 const list=[];
 for(const hole of [0,1])for(const field of [.5,1,2])for(const added of [charged,0]){
   list.push({hole,field_kV_cm:field,temperature:T,screen_cm3:screen,ion_cm3:donor+added,
     phononScale:hole?model.phononScaleP:model.phononScaleN,
     particles:4096,pre_ps:2,window_ps:8,dt_fs:2,bin_meV:.125});
 }
 return list;
}

function simulate(spec,seed,polarity){
 assert.ok(polarity===1||polarity===-1);
 const {phononScale,screen_cm3,bin_meV}=spec;
 const result=uniform({...spec,hole:!!spec.hole,field_kV_cm:spec.field_kV_cm*polarity,seed,
   override:{phonons:phononScale,acoustic:phononScale,screen_cm3,bin_meV}});
 const {vx_nm_ps,vz_nm_ps,energy_meV,acoustic,intervalley,optical,impurity,
   imbalance_eV,max_eV,upper}=result;
 return {...spec,seed,polarity,vx_nm_ps,vz_nm_ps,energy_meV,acoustic,intervalley,optical,
   impurity,imbalance_eV,max_eV,upper};
}

function write(name,rows){
 for(const row of rows)for(const v of Object.values(row)){
   assert.ok(typeof v==="string"||Number.isFinite(v),"Invalid cell in "+name);
 }
 fs.writeFileSync(path.resolve(__dirname,"../data/"+name+".csv"),csv(rows)+"\r\n");
}

// Fixed order independent of scheduling. Two workers, one per seed parity.
async function members(){
 const tasks=designs().flatMap(spec=>seeds.flatMap((seed,index)=>[-1,1].map(polarity=>
   ({spec,seed,polarity,index}))));
 const data=await Promise.all([0,1].map(parity=>new Promise((resolve,reject)=>{
   const rows=[],w=new Worker(__filename,{workerData:tasks.filter(t=>t.index%2===parity)});
   w.on("message",row=>{
     rows.push(row);
     if(!parity&&rows.length%seeds.length===0)console.log("Ensemble",rows.length*2,"/",tasks.length);
   });
   w.once("error",reject);
   w.once("exit",status=>{
     if(status||rows.length*2!==tasks.length)reject(Error("Incomplete transport ensemble"));
     else resolve(rows);
   });
 })));
 const count=[0,0];
 return tasks.map(({index})=>data[index%2][count[index%2]++]);
}

// W.R. Thurber et al., NBS SP 400-64, Tables 1 (pp. 8-10) and 5
// (pp. 19-20). Each "Avg." line is one observation. The two adjusted
// temperatures of a single wafer do not count as replicate experiments.
// [printed page, dopant density, majority density, rho(300 K), mu(300 K)].
const observations=[
 [8,2.701e13,2.701e13,163.6,1413],
 [8,3.869e13,3.869e13,115.0,1405],
 [8,6.125e13,6.125e13,71.61,1424],
 [8,1.141e14,1.141e14,38.55,1419],
 [8,3.320e14,3.320e14,13.45,1402],
 [8,4.331e14,4.331e14,10.47,1380],
 [9,4.769e14,4.769e14,9.471,1382],
 [9,7.150e14,7.150e14,6.362,1377],
 [9,1.934e15,1.934e15,2.458,1314],
 [9,2.330e15,2.330e15,2.064,1299],
 [9,3.573e15,3.573e15,1.355,1295],
 [9,4.739e15,4.739e15,1.052,1253],
 [9,6.210e15,6.210e15,.8112,1241],
 [10,6.361e15,6.361e15,.8007,1227],
 [10,1.081e16,1.080e16,.5037,1150],
 [10,1.397e16,1.395e16,.4084,1101],
 [10,2.033e16,2.029e16,.2920,1054],
 [10,2.112e16,2.106e16,.2785,1065],
 [10,3.281e16,3.261e16,.1976,969],
 [10,5.800e16,5.736e16,.1242,885],
 [19,1.325e14,1.325e14,100.10,471.4],
 [19,2.601e14,2.601e14,51.33,467.6],
 [19,6.275e14,6.275e14,21.41,464.7],
 [19,1.477e15,1.477e15,9.224,458.1],
 [19,2.324e15,2.317e15,5.918,455.3],
 [19,4.693e15,4.670e15,3.061,436.8],
 [19,8.002e15,7.938e15,1.820,432.1],
 [20,1.281e16,1.266e16,1.169,421.8],
 [20,1.892e16,1.858e16,.829,405.3],
 [20,2.894e16,2.822e16,.5870,376.8],
 [20,4.194e16,4.051e16,.4193,367.5],
 [20,5.918e16,5.646e16,.3180,347.3],
 [20,8.904e16,8.352e16,.2262,330.4],
 [20,1.374e17,1.259e17,.1623,305.6]
];
function nist(){
 const raw=create({lattice:"raw"});
 return observations.map(([page,dopant_cm3,carrier_cm3,rhoOhmCm,measured])=>{
   const hole=page>10,key=hole?"muP":"muN";
   // Uncompensated wafer. The ionized fraction is encoded by the
   // published free-carrier density, not the chemical dopant density.
   const m=tab=>tab.mobility(hole?0:carrier_cm3,hole?carrier_cm3:0,carrier_cm3)[key];
   const kinetic=m(model),unscaled=m(raw),fit=arora(T,dopant_cm3)[key];
   return {page,table:hole?5:1,hole:+hole,temperature:T,dopant_cm3,carrier_cm3,
     rhoOhmCm,measured,unscaled,kinetic,arora:fit,
     rawPct:pct(unscaled,measured),kineticPct:pct(kinetic,measured),aroraPct:pct(fit,measured)};
 });
}

function temperatures(){
 const rows=[];
 for(const temperature of [253,273,293,300,313,333]){
   const raw=create({temperature_K:temperature,lattice:"raw"});
   const corrected=arora(temperature,0);
   for(const hole of [0,1]){
     // Scharf & Klanner, arXiv:1503.08656, Table 4. Low-field
     // coefficients taken there from Jacoboni et al., not new points.
     const jacoboni=(hole?464:1530)*(temperature/300)**(hole?-2.20:-2.42);
     const unscaled=hole?raw.muRawP:raw.muRawN;
     const kinetic=hole?corrected.muP:corrected.muN;
     rows.push({temperature,hole,jacoboni,unscaled,kinetic,
       rawPct:pct(unscaled,jacoboni),kineticPct:pct(kinetic,jacoboni)});
   }
 }
 return rows;
}

// Zheng, ANU thesis, equation 1.49 and Table 1.2 at 300 K.
// Δn occurs once in this empirical expression, twice in Debye screening.
function zheng300(total){
 return 1800+(1800/8.36-1800)/(1+(4.65e17/total)**.97/8.36);
}
function injection(){
 const rows=[];
 for(const donor_cm3 of [donor,4e13,1e15]){
   for(const excess_cm3 of [1e14,1e15,3e15,1e16,2e16,3e16,1e17,1e18]){
     const ne=donor_cm3+excess_cm3,nh=excess_cm3;
     const r=model.dragSum(ne,nh,donor_cm3),d=model.diagnostics(ne,nh);
     const kinetic=r.muN+r.muP,fit=zheng300(ne);
     rows.push({temperature:T,donor_cm3,excess_cm3,screen_cm3:r.screen_cm3,
       fitRange:+(ne>=3e15&&ne<=3e16),muN:r.muN,muP:r.muP,kinetic,zheng:fit,
       friction_kg_m3_s:r.friction_kg_m3_s,withDrag:r.withDragSum,kineticPct:pct(kinetic,fit),
       dragPct:pct(r.withDragSum,fit),debye_nm:d.debye_nm,debyePopulation:d.debyePopulation,
       bornN:d.bornN,bornHH:d.bornHH,bornLH:d.bornLH,nOverNc:d.nOverNc,pOverNv:d.pOverNv});
   }
 }
 return rows;
}

function scenarios(){
 const rows=[];
 for(const temperature of [300,400]){
   const tab=create({temperature_K:temperature}),raw=create({temperature_K:temperature,lattice:"raw"});
   for(const background of [donor,3e16])for(const p of [0,1e14,1e16,1e17,1e18]){
     const n=background+p,d=tab.diagnostics(n,p);
     for(const initial of [1e10,1e12,1e14,1e16])for(const fraction of [.5,1]){
       const before=background+initial,after=before-initial*fraction;
       const a=tab.mobility(n,p,before),b=tab.mobility(n,p,after);
       const changed=tab.mobility(n+p,2*p,after);
       const direct=raw.ratios(n,p,before,after);
       const inverse=tab.excessInverse(n,p,background,initial);
       rows.push({temperature,background_cm3:background,n_cm3:n,p_cm3:p,screen_cm3:a.screen_cm3,
         initial_cm3:initial,fraction,before_cm3:before,after_cm3:after,muBeforeN:a.muN,muBeforeP:a.muP,
         muAfterN:b.muN,muAfterP:b.muP,gainN_pct:pct(b.muN,a.muN),gainP_pct:pct(b.muP,a.muP),
         rawGainN_pct:pct(direct.ratioN,1),rawGainP_pct:pct(direct.ratioP,1),
         screenOnlyN_pct:pct(changed.muN,b.muN),screenOnlyP_pct:pct(changed.muP,b.muP),
         mixedN_pct:pct(changed.muN,a.muN),mixedP_pct:pct(changed.muP,a.muP),
         initialInvN:inverse.invN,initialInvP:inverse.invP,
         debye_nm:d.debye_nm,debyePopulation:d.debyePopulation,degenerate:+d.degenerate});
     }
   }
 }
 return rows;
}

function convergence(){
 const rows=[];
 for(const temperature of [250,300,400,500]){
   const fine=create({temperature_K:temperature,order:48,screenBins:0});
   for(const [order,screenBins] of [[8,0],[12,0],[24,0],[12,12],[12,24],[12,48]]){
     const tab=create({temperature_K:temperature,order,screenBins});
     const row={temperature,order,screenBins,cases:0,muN:0,muP:0,invN:0,invP:0};
     for(let j=0;j<=96;j++){
       // Nonuniform phases of the log-screen interpolation table.
       const s=10**(12+j*8/96+(j===0||j===96?0:.019*Math.sin(j)));
       for(const background of [donor,3e16,1e18])for(const amount of [1e10,1e16]){
         const evaluate=t=>({...t.mobility(s,0,background+amount),...t.excessInverse(s,0,background,amount)});
         const a=evaluate(tab),r=evaluate(fine);
         for(const name of ["muN","muP","invN","invP"])
           row[name]=Math.max(row[name],Math.abs(a[name]/r[name]-1));
         row.cases++;
       }
     }
     rows.push(row);
   }
 }
 return rows;
}

function stats(values){
 const n=values.length,m=mean(values);
 const sd=Math.sqrt(values.reduce((sum,v)=>sum+(v-m)**2,0)/(n-1));
 return {m,sd,half:critical[n]*sd/Math.sqrt(n)};
}

function collect(data){
 const design=designs();
 assert.equal(data.length,design.length*seeds.length*2,"Incomplete field grid");
 for(const r of data){
   for(const name of ["vx_nm_ps","vz_nm_ps","energy_meV","imbalance_eV","max_eV"])
     assert.ok(Number.isFinite(r[name]),"Invalid field member: "+name);
   for(const name of ["acoustic","intervalley","optical","impurity"])
     assert.ok(Number.isSafeInteger(r[name])&&r[name]>=0,"Invalid collisions: "+name);
   assert.ok(r.max_eV<=4&&r.max_eV>=0&&r.energy_meV>=0&&r.upper===0&&Math.abs(r.imbalance_eV)<1e-7);
 }
 const samples=design.map(spec=>{
   const members=data.filter(r=>Object.entries(spec).every(([k,v])=>
     k==="phononScale"?Math.abs(r[k]/v-1)<1e-12:v===r[k]));
   assert.equal(members.length,2*seeds.length,"Unexpected design");
   const mu=seeds.map(seed=>{
     const pair=members.filter(r=>r.seed===seed).sort((a,b)=>a.polarity-b.polarity);
     assert.ok(pair.length===2&&pair[0].polarity===-1&&pair[1].polarity===1,"Missing opposite field");
     return (spec.hole?1:-1)*50*(pair[1].vx_nm_ps-pair[0].vx_nm_ps)/spec.field_kV_cm;
   });
   return {spec,mu};
 });
 const rows=[];
 for(const hole of [0,1])for(const field of [.5,1,2,0]){
   // E=0 is the intercept of a two-point fit in E² from 1,2 kV/cm.
   // Hold back 0.5 kV/cm for comparison at lower field.
   function mobility(ions){
     const pick=f=>samples.find(({spec:s})=>s.hole===hole&&s.field_kV_cm===f&&s.ion_cm3===ions).mu;
     if(field)return pick(field);
     const low=pick(1),high=pick(2);
     return low.map((x,i)=>(4*x-high[i])/3);
   }
   const before=mobility(donor+charged),after=mobility(donor);
   const change=after.map((x,i)=>x-before[i]);
   const a=stats(before),b=stats(after),delta=stats(change),gain=relative(change,before);
   const target=ions=>model.mobility(excess+donor,excess,ions)[hole?"muP":"muN"];
   const initial=target(donor+charged),final=target(donor);
   rows.push({hole,field_kV_cm:field,extrapolated:+!field,n:seeds.length,temperature:T,
     screen_cm3:screen,before_cm3:donor+charged,after_cm3:donor,
     mcBefore:a.m,mcBeforeHalf:a.half,mcAfter:b.m,mcAfterHalf:b.half,delta:delta.m,deltaHalf:delta.half,
     gain_pct:gain.pct,gainLow_pct:gain.low,gainHigh_pct:gain.high,
     kineticBefore:initial,kineticAfter:final,kineticGain_pct:pct(final,initial),
     beforeError_pct:pct(a.m,initial),afterError_pct:pct(b.m,final)});
 }
 return rows;
}

// Separate non-Born control. Spherical parabolic mass, Debye potential.
// x = kr, range = k λ_D, coupling = ±2/(k a_B*) for |Z| = 1.
// Reference waves s_l = x j_l(x), c_l = -x y_l(x) at the matching surface.
function referenceWaves(x,n){
 const s=new Float64Array(n),c=new Float64Array(n);
 s[0]=Math.sin(x);c[0]=Math.cos(x);
 s[1]=s[0]/x-c[0];c[1]=c[0]/x+s[0];
 for(let l=1;l<n-1;l++){
   s[l+1]=(2*l+1)*s[l]/x-s[l-1];
   c[l+1]=(2*l+1)*c[l]/x-c[l-1];
 }
 return {s,c};
}

// Regular Frobenius expansion at the origin. For higher orders start
// deep inside the centrifugal barrier where x^(l+1) fixes the ratio.
function initialRatio(l,j,step,range,coupling){
 if(l>5)return ((j-1)/j)**(l+1);
 const a=[1];
 for(let n=1;n<=10;n++){
   let term=1,sum=0;
   for(let i=0;i<n;i++){
     sum+=a[n-1-i]*term;term/=-range*(i+1);
   }
   a[n]=(coupling*sum-(n>1?a[n-2]:0))/(n*(2*l+1+n));
 }
 const series=x=>a.reduceRight((s,c)=>x*s+c,0);
 return ((j-1)/j)**(l+1)*series((j-1)*step)/series(j*step);
}

// Numerov for u'' + [1-l(l+1)/x²-coupling*exp(-x/range)/x] u = 0.
// At two adjacent outer nodes solve for cos(delta),sin(delta) up to
// normalization and sign. Squaring adjacent phase differences removes
// any π ambiguity. The result is k² σ_tr / (4π).
function phaseIntegral(range,coupling,{step=.05,radii=12,waves=8}={}){
 if(!(range>0&&range<=250&&Number.isFinite(coupling)&&Math.abs(coupling)<=400&&
     step>=.00005&&step<=.1&&radii>=8&&radii<=24&&waves>=4&&waves<=16))
   throw RangeError("Invalid partial-wave parameters");
 const n=Math.ceil(waves*range)+8;
 const last=Math.ceil(Math.max(radii*range,n+6)/step),d=step*step/12;
 const pa=referenceWaves((last-1)*step,n),pb=referenceWaves(last*step,n);
 const base=new Float64Array(last+1),inv=new Float64Array(last+1);
 for(let j=1;j<=last;j++){
   const x=j*step;
   base[j]=1+d*(1-coupling*Math.exp(-x/range)/x);
   inv[j]=d/(x*x);
 }
 let sum=0,s=0,c=0;
 for(let l=0;l<n;l++){
   const start=l+2,L=l*(l+1);
   let a=initialRatio(l,start,step,range,coupling),b=1;
   let prev=base[start-1]-L*inv[start-1],cur=base[start]-L*inv[start];
   for(let j=start+1;j<=last;j++){
     const next=base[j]-L*inv[j];
     const u=((12-10*cur)*b-prev*a)/next;
     a=b;b=u;prev=cur;cur=next;
     if(Math.abs(b)>1e100){a*=1e-100;b*=1e-100;}
   }
   const cos=a*pb.c[l]-b*pa.c[l],sin=b*pa.s[l]-a*pb.s[l];
   const norm=Math.hypot(sin,cos);
   sum+=l*((sin*c-cos*s)/norm)**2;
   s=sin/norm;c=cos/norm;
 }
 return sum;
}

// Snapshot of passivate41-metrics.csv at x = 8 μm before treatment.
// Keep n,p and charge occupancy fixed while varying the centre count.
const device={
 background:donor,n:1087861750616992.1,p:1077660853163009.4,
 initial:199996666716666.16,remaining:163443238332809.12,negative:1799098088820.7737
};
const controls=[
 {background:donor,p:excess},
 {background:3e16,p:excess},
 {background:donor,p:1e17},
 device
];
const grids=[96,192],bands=[0,6,7];
const screenOf=({background,n,p})=>(n??(background+p))+p;
function crossSection(id,energy_kT,screen_cm3,options={}){
 const b=V.bands[id],theta=kB*T/q,E=theta*energy_kT;
 const hbar=h/(2*Math.PI),m=b.md*9.1093837015e-31,eps=11.7*e0;
 // Match both |k| and group speed to the spherical surrogate at
 // each energy. This gives exactly the existing first-Born rate.
 const k=Math.sqrt(2*m*q*V.gamma(E,b.alpha))/hbar;
 const speed=hbar*k/(m*(1+2*b.alpha*E));
 const range=k*Math.sqrt(eps*kB*T/(screen_cm3*1e6*q*q));
 const coupling=2*q*q/(4*Math.PI*eps*hbar*speed);
 const unit=4*Math.PI*1e18/(k*k),x=4*range*range;
 const step=(options.step??.05)*Math.min(1,range,4/coupling);
 const spec={...options,step};
 return {band:id,energy_kT,screen_cm3,speed_m_s:speed,range,coupling,step,
   born_nm2:unit*coupling**2/8*(Math.log1p(x)-x/(1+x)),
   attract_nm2:unit*phaseIntegral(range,-coupling,spec),
   repel_nm2:unit*phaseIntegral(range,coupling,spec)};
}

function waveMembers(settings=controls){
 const rows=[];
 for(const control of settings)for(const steps of grids)for(const id of bands){
   for(let j=0;j<steps;j++){
     const u=(j+.5)*4/steps;
     const r=crossSection(id,u*u,screenOf(control),{step:steps===grids[0]?.05:.025});
     rows.push({steps,j,...r});
   }
   console.log("Waves",screenOf(control),steps,id);
 }
 return rows;
}

function angularControl(){
 const rows=[];
 for(const control of controls)for(const id of bands)for(const energy of [.25,1,3]){
   for(const [step,radii,waves] of [[.05,12,8],[.025,12,8],[.025,18,8],[.025,18,12]]){
     const r=crossSection(id,energy,screenOf(control),{step,radii,waves});
     rows.push({...r,radii,waves,attractRatio:r.attract_nm2/r.born_nm2,repelRatio:r.repel_nm2/r.born_nm2});
   }
 }
 return rows;
}

// Use the full energy dependence of the transport cross section. A
// positive dopant background attracts electrons and repels holes.
// The signed defect populations are independent of the free carriers.
function waveMobility(data){
 const rows=[],local=[];
 const expected=controls.length*bands.length*grids.reduce((a,b)=>a+b,0);
 assert.equal(data.length,expected);
 for(const control of controls)for(const steps of grids)for(const hole of [0,1]){
   const {background,p}=control,screen_cm3=screenOf(control);
   const phScale=hole?model.phononScaleP:model.phononScaleN;
   const sample=[];
   const theta=kB*T/q;
   let normal=0;
   for(const id of hole?[6,7]:[0]){
     const b=V.bands[id],events=V.mechanisms(id,T,{acoustic:phScale,phonons:phScale});
     const group=data.filter(r=>r.screen_cm3===screen_cm3&&r.band===id&&r.steps===steps)
       .sort((a,b)=>a.j-b.j);
     assert.equal(group.length,steps);
     for(const [j,r] of group.entries()){
       const u=(j+.5)*4/steps,E=theta*u*u;
       assert.ok(j===r.j&&r.energy_kT===u*u&&r.attract_nm2>0&&r.repel_nm2>0&&r.born_nm2>0);
       const w=u*Math.exp(-u*u)*V.dos(b,E);
       const vx2=(b.vx**2+b.vy**2+b.vz**2)*V.gamma(E,b.alpha)/(9*(1+2*b.alpha*E)**2);
       const ph=events.reduce((sum,c)=>sum+c.perDOS*V.dos(V.bands[c.target],E+c.delta),0);
       // N [cm^-3] v [m/s] σ [nm²] to ps^-1.
       const unit=r.speed_m_s*1e-24;
       sample.push({w:w*vx2,ph,born:r.born_nm2*unit,
         pos:(hole?r.repel_nm2:r.attract_nm2)*unit,neg:(hole?r.attract_nm2:r.repel_nm2)*unit});
       normal+=w;
     }
   }
   function mobility(added,fraction,born){
     let sum=0;
     for(const s of sample){
       const back=born?s.born:s.pos;
       const addedRate=born?s.born:fraction*s.pos+(1-fraction)*s.neg;
       sum+=s.w/(s.ph+background*back+added*addedRate);
     }
     return sum*.01/(theta*normal);
   }
   if(control===device){
     const {negative,initial,remaining,n}=device;
     const residual=negative*remaining/initial,clean=hole?420:1200;
     const inverse=N=>model.excessInverse(n,p,background,N)[hole?"invP":"invN"];
     const direct=N=>1/(1/clean+inverse(N));
     for(const born of [1,0]){
       const backgroundMu=mobility(0,0,born);
       const effective=N=>1/(1/clean+1/mobility(N,0,born)-1/backgroundMu);
       const before=effective(negative),after=effective(residual);
       local.push({temperature:T,screen_cm3,n_cm3:n,p_cm3:p,steps,hole,born,
         background_cm3:background,negative_cm3:negative,residual_cm3:residual,clean,
         before,after,gain_ppm:1e6*(after/before-1),
         analyticBefore:direct(negative),analyticAfter:direct(residual),
         analyticGain_ppm:1e6*(direct(residual)/direct(negative)-1)});
     }
     continue;
   }
   for(const amount of [1e12,1e14,charged]){
     const bornBefore=mobility(amount,0,true),bornAfter=mobility(0,0,true);
     const analytic=model.ratios(background+p,p,background+amount,background);
     for(const positive of [0,.5,1]){
       const waveBefore=mobility(amount,positive,false),waveAfter=mobility(0,positive,false);
       rows.push({temperature:T,screen_cm3,steps,hole,background_cm3:background,p_cm3:p,added_cm3:amount,
         positive,bornBefore,bornAfter,waveBefore,waveAfter,
         analyticGain_pct:pct(hole?analytic.ratioP:analytic.ratioN,1),
         bornGain_pct:pct(bornAfter,bornBefore),waveGain_pct:pct(waveAfter,waveBefore)});
     }
   }
 }
 return {rows,local};
}

// Lu, Zhou & Bernardi (2019), Fig. 5. Original 4800×3600 raster embedded
// in the open preprint. Marker centres measured in pixels from the top.
// The plot axes are y=432 (10^7), 3060 (10^5). These are ab initio data,
// for one isolated neutral vacancy per 10^6 atoms, not measurements.
const vacancyDensity=8e-6/(5.43e-8)**3;
const vacancyPoints=[
 [50,1153,1998.5],[60,1200,2049.5],[70,1241,2091.5],[80,1279,2130.5],
 [90,1314,2166.5],[100,1345,2199.5],[110,1375,2229.5],[120,1402,2257.5],
 [130,1428,2283.5],[140,1452,2308.5],[150,1475,2331.5]
];
function referenceVacancy(){
 const points=vacancyPoints.map(([temperature,yN,yP])=>{
   const mu=options=>neutralLimit(temperature,vacancyDensity,options);
   const limit=mu({model:"unitary"}),one=mu({model:"contact",length_nm:1});
   const erginsoy=mu({model:"erginsoy"});
   const read=pixel=>10**(7-(pixel-432)/1314);
   const luN=read(yN),luP=read(yP);
   // In the defect-only limit, μ(a) = μ(∞) + A/a² exactly.
   const nmN=Math.sqrt((one.muN-limit.muN)/(luN-limit.muN));
   const nmP=Math.sqrt((one.muP-limit.muP)/(luP-limit.muP));
   return {temperature,yN,yP,neutral_cm3:vacancyDensity,luN,luP,nmN,nmP,
     erginsoyN:erginsoy.muN,erginsoyP:erginsoy.muP,unitaryN:limit.muN,unitaryP:limit.muP};
 });
 const anchor=points.find(p=>p.temperature===100);
 const contact={model:"contact",lengthN_nm:anchor.nmN,lengthP_nm:anchor.nmP};
 const rows=points.map(r=>{
   const fit=neutralLimit(r.temperature,vacancyDensity,contact);
   return {...r,contactN:fit.muN,contactP:fit.muP,
     contactErrorN_pct:pct(fit.muN,r.luN),contactErrorP_pct:pct(fit.muP,r.luP)};
 });
 return {rows,contact};
}

function neutralDevice(contact){
 const {n,p,background,initial,remaining,negative}=device;
 const rows=[];
 for(const [name,options] of [
   ["none",null],["vacancy100",contact],["contact025",{model:"contact",length_nm:.25}],
   ["contact050",{model:"contact",length_nm:.5}],["erginsoy",{model:"erginsoy"}],
   ["unitary",{model:"unitary"}]
 ]){
   function mobility(r){
     const charged=negative*r,neutral=(initial-negative)*r;
     const a=model.excessInverse(n,p,background,charged);
     const b=options?model.neutralInverse(n,p,background+charged,neutral,options):{invN:0,invP:0};
     return {muN:1/(1/1200+a.invN+b.invN),muP:1/(1/420+a.invP+b.invP),neutral};
   }
   const a=mobility(1),b=mobility(remaining/initial);
   // The reciprocal of the weighted sum of reciprocal rates is concave
   // in the common defect multiplier y. ΔR(y) >= y ΔR(1), 0 <= y <= 1.
   const y=remaining/initial;
   const bound=(clean,pre)=>1e6*(1-y)*(clean/pre-1)/(1+y*(clean/pre-1));
   rows.push({name,temperature:T,n_cm3:n,p_cm3:p,background_cm3:background,
     beforeNeutral_cm3:a.neutral,afterNeutral_cm3:b.neutral,
     beforeN:a.muN,afterN:b.muN,beforeP:a.muP,afterP:b.muP,
     gainN_ppm:1e6*(b.muN/a.muN-1),gainP_ppm:1e6*(b.muP/a.muP-1),
     boundN_ppm:bound(1200,a.muN),boundP_ppm:bound(420,a.muP)});
 }
 return rows;
}

function generate(ensemble,waveData){
 const wave=waveMobility(waveData),vacancy=referenceVacancy();
 const archive={
   transportMC41:collect(ensemble),transport41:scenarios(),transportNIST41:nist(),
   transportTemperature41:temperatures(),transportInjection41:injection(),transportConvergence41:convergence(),
   transportNonBorn41:wave.rows,transportAngular41:angularControl(),transportDevice41:wave.local,
   transportLu41:vacancy.rows,transportNeutral41:neutralDevice(vacancy.contact)
 };
 for(const [name,rows] of Object.entries(archive)){
   write(name,rows);
   console.log(name,rows.length);
 }
}
module.exports={designs,simulate,collect,nist,temperatures,injection,scenarios,convergence,
 phaseIntegral,crossSection,angularControl,waveMobility,waveMembers,device,referenceVacancy,neutralDevice};
if(require.main===module){
 if(!isMainThread){
   for(const {spec,seed,polarity} of workerData)parentPort.postMessage(simulate(spec,seed,polarity));
 }else{
   async function main(){
     const solve=process.argv.includes("--solve");
     const ensemble=solve?await members():read("transportMembers41");
     if(solve)write("transportMembers41",ensemble);
     const waves=solve||process.argv.includes("--waves");
     const data=waves?waveMembers():read("transportWaves41");
     if(waves)write("transportWaves41",data);
     generate(ensemble,data);
   }
   main().catch(error=>{console.error(error);process.exitCode=1;});
 }
}
