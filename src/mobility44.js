"use strict";
// Common 300 K injection for comparing profiles. The screened charge
// cross sections are from the direct 96-node partial-wave solve of 2.22.
// The local cluster potentials act on the NEUTRAL populations only.
const V=require("./valleys.js"),S=require("./scatter43.js"),T=require("./transport41.js");
const R=require("./radial44.js"),read=require("../tools/study-table.cjs");
const {q,kB}=require("./physics.js"),theta=kB*300/q;
const D=S.defaults;
function create(rows=read("atomPotential44"),options={}){
 const charge=read("centreDevice42",288),table=T.create({screenBins:0});
 const potentials=R.calculator(rows,options);
 const kernels=[];
 for(const hole of [false,true]){
   const carrier=hole?"P":"N",scale=table["phononScale"+carrier];
   const nodes=[];
   let norm=0;
   for(const id of hole?[6,7]:[0]){
     const band=V.bands[id],events=V.mechanisms(id,300,{acoustic:scale,phonons:scale});
     const block=charge.filter(r=>r.band===id);
     if(block.length!==96)throw Error("Повреждена таблица экранирования.");
     for(const [j,r] of block.entries()){
       if(r.j!==j||r.steps!==96||r.screen_cm3!==D.n_cm3+D.p_cm3)throw Error("Несогласованная инжекция.");
       const u=(j+.5)*4/r.steps,E=theta*u*u,g=V.gamma(E,band.alpha);
       const w=u*Math.exp(-u*u)*V.dos(band,E);
       norm+=w;
       const v2=(band.vx**2+band.vy**2+band.vz**2)*g/(9*(1+2*band.alpha*E)**2);
       const ph=events.reduce((a,t)=>a+t.perDOS*V.dos(V.bands[t.target],E+t.delta),0);
       const unit=r.speed_m_s*1e-24,k=Math.sqrt(band.md*g/R.kinetic);
       let phases;
       if(options.phases){
         const a=options.phases.find(s=>s.band===id&&s.j===j);
         if(!a||!(Math.abs(a.k_nm-k)<1e-7))throw Error("Несогласованная сетка фаз.");
         const suffix=options.local?"Local":"";
         phases=Object.fromEntries(["vo","vo2","oi"].map(key=>[key,a[key+suffix]]));
         if(!Object.values(phases).every(Number.isFinite))throw Error("Отсутствует приведённая фаза.");
       }
       const {vo,vo2,oi}=potentials.rate(hole,band.md,k,phases);
       const background=ph+D.nd_cm3*unit*(hole?r.repel_nm2:r.attract_nm2);
       nodes.push({id,k,weight:w*v2,energy_eV:E,background,unit,
         negative:hole?r.attract_nm2:r.repel_nm2,vo,vo2,oi});
     }
   }
   kernels.push({carrier,nodes,norm});
 }
 // Inverse mobility increment relative to the phonon+donor calculation.
 // The 1200/420 normalizations do NOT include this oxygen reservoir.
 function mobility(kernel,a,b,o,pVO,pVO2){
   let before=0,after=0,delta=0;
   const ions=a*pVO+b*pVO2;
   for(const r of kernel.nodes){
     const extra=r.unit*(ions*r.negative+a*(1-pVO)*r.vo+b*(1-pVO2)*r.vo2+o*r.oi);
     const v=r.weight/r.background,s=r.background+extra;
     before+=v;after+=r.weight/s;delta+=v*extra/s;
   }
   const mu=D["mu"+kernel.carrier];
   return mu/(1+mu*delta*theta*kernel.norm*100/(before*after));
 }
 function evaluate(c,initial,pop){
   const f=c.vo2StarFraction??0;
   const p=S.occupancy(D.n_cm3,D.p_cm3,D.voAcceptor_eV,c.sigmaN_cm2??D.voN_cm2,c.sigmaP_cm2??D.voP_cm2);
   const p2=f*S.occupancy(D.n_cm3,D.p_cm3,D.vo2Star_eV,c.sigmaN_cm2??D.voN_cm2,c.sigmaP_cm2??D.voP_cm2);
   for(const x of [initial,pop.VO,pop.VO2,pop.O,c.oxygen_cm3])
     if(!Number.isFinite(x)||x<0)throw RangeError("Недопустимая концентрация для расчёта переноса.");
   const result={};
   for(const grid of kernels){
     const k=grid.carrier,calc=(a,b,o)=>mobility(grid,a,b,o,p,p2);
     const o=c.oxygen_cm3,b=calc(initial,0,o),a=calc(pop.VO,pop.VO2,pop.O);
     result["atomInitial"+k]=b;result["atomFinal"+k]=a;
     result["atomPpm"+k]=1e6*(a-b)/b;
     result["atomFixedO"+k]=1e6*(calc(pop.VO,pop.VO2,o)-b)/b;
   }
   return result;
 }
 return {kernels,potentials,evaluate};
}
let fixed,projected;
function evaluate(c,initial,pop){
 fixed??=create();
 projected??=create(read("atomPotential44"),{step:.00025,phases:read("atomPhase44",288)});
 const a=projected.evaluate(c,initial,pop);
 return {...fixed.evaluate(c,initial,pop),atomSPpmN:a.atomPpmN,atomSPpmP:a.atomPpmP};
}
module.exports={create,evaluate};
