"use strict";
// Evaluate the current coupled chemistry and replay the 2.22 archive.
// Fixed injection isolates transport from changes in laser heating.
const S=require("../src/scatter43.js"),V=require("../src/valleys.js"),T=require("../src/transport41.js");
const {q,kB,h}=require("../src/physics.js"),assert=require("node:assert/strict");
const read=require("./study-table.cjs"),{write}=require("./study41.cjs");
const D=S.defaults;
const source=read("oxygen42",21);
const initialByGrid=[1,2,3].map(quality=>{
 const g=require("../src/hydrogen42.js").mesh({...require("../examples/compare42-dry.json"),mode:"pulse",quality});
 return g.initial[g.index];
});
const input=row=>({initial:initialByGrid[row.quality-1],vo:row.vo,vo2:row.vo2});
const device=read("oxygen43-metrics");
const reference=device.find(t=>t.state==="before"),active=device.find(t=>t.state==="both");
assert.equal(reference.electrons_cm3,D.n_cm3);
assert.equal(reference.holes_cm3,D.p_cm3);
const main=row=>({initial:reference.VO,vo:row.VO,vo2:row.VO2,extraNeutral:row.O2i});
const pop=main(active),theta=kB*300/q;
function replay(){
 const calc=S.create();
 return source.map(row=>{
   const d=input(row),s=calc(d);
   for(const [a,b] of [["ppmN","bornPpmN"],["ppmP","bornPpmP"],["waveN","wavePpmN"],["waveP","wavePpmP"]])
     assert.ok(Math.abs(row[a]-s[b])<1e-6);
   return {name:row.name,quality:row.quality,pulses:row.pulses,yieldPair:row.yieldPair,...d,...s};
 });
}
function lu(){
 const rows=read("transportLu41"),anchor=rows.find(t=>t.temperature===100);
 const fit={};
 for(const s of ["N","P"]){
   let lo=.05,hi=.8;
   const key="length"+s+"_nm";
   for(let j=0;j<36;j++){
     const x=(lo+hi)/2;
     const mu=S.freeVacancy(100,anchor.neutral_cm3,{[key]:x});
     if(mu["partial"+s]>anchor["lu"+s])lo=x;else hi=x;
   }
   fit[key]=(lo+hi)/2;
 }
 return rows.map(({temperature,neutral_cm3,luN,luP})=>{
   const a=S.freeVacancy(temperature,neutral_cm3),b=S.freeVacancy(temperature,neutral_cm3,fit);
   return {temperature,neutral_cm3,luN,luP,...a,...fit,fitN:b.partialN,fitP:b.partialP,
     errorN_pct:100*(a.partialN/luN-1),errorP_pct:100*(a.partialP/luP-1),
     fitErrorN_pct:100*(b.partialN/luN-1),fitErrorP_pct:100*(b.partialP/luP-1)};
 });
}
function star(){
 const rows=[];
 for(const T of [0,300,593.15,900,1200,active.Tmax_K,1685,-1]){
   const fraction=T===0?0:T===-1?1:1/(1+Math.exp(.25*q/(kB*T)));
   for(const factor of [.01,1,100]){
     const s=S.create({vo2StarFraction:fraction,vo2StarN_cm2:D.vo2StarN_cm2*factor})(pop);
     rows.push({assumed_K:T,vo2StarFraction:fraction,factor,...s});
   }
 }
 return rows;
}
function sensitivity(){
 const rows=[];
 for(const r of [.15,.235,.32])for(const lmax of [0,1,2,4,8])for(const order of [6,12,24]){
   rows.push({radius_nm:r,lmax,order,...S.create({radius_nm:r,lmax,order})(pop)});
 }
 return rows;
}
function scale(){
 const rows=[];
 for(let j=0;j<=40;j++)rows.push(S.create({vo2Scale:j/10})(pop));
 return rows;
}
// At fixed n,p, bracket an extra species producing zero total mobility gain.
function limits(){
 const calc=S.create(),rows=[];
 for(const species of ["extraNeutral","extraNegative","extraPositive"]){
   for(const suffix of ["N","P"]){
     const key="corePpm"+suffix;
     let lo=0,hi=1e16;
     assert.ok(calc(pop)[key]>0&&calc({...pop,[species]:hi})[key]<0);
     for(let j=0;j<40;j++){
       const mid=(lo+hi)/2;
       if(calc({...pop,[species]:mid})[key]>0)lo=mid;else hi=mid;
     }
     const threshold=(lo+hi)/2;
     rows.push({species,hole:+(suffix==="P"),threshold_cm3:threshold,
       fraction:threshold/pop.initial,...calc({...pop,[species]:threshold})});
   }
 }
 return rows;
}
// Independent check at the nominal screening density. Add every rate
// at its own energy, with no tabular correction to inverse mobility.
function direct(){
 const data=read("centreDevice42",288),rows=[],tab=T.create({screenBins:0});
 for(const hole of [0,1]){
   const suffix=hole?"P":"N",mu=hole?D.muP:D.muN;
   const length=D["length"+suffix+"_nm"],lattice=tab["phononScale"+suffix];
   const bandRows=[];
   let norm=0;
   for(const id of hole?[6,7]:[0]){
     const band=V.bands[id],events=V.mechanisms(id,300,{acoustic:lattice,phonons:lattice});
     const block=data.filter(r=>r.band===id);
     assert.equal(block.length,96);
     for(const [j,r] of block.entries()){
       assert.ok(j===r.j&&r.screen_cm3===D.n_cm3+D.p_cm3);
       const u=(j+.5)*4/r.steps,E=theta*u*u;
       assert.ok(Math.abs(u*u-r.energy_kT)<1e-12);
       const w=u*Math.exp(-u*u)*V.dos(band,E);
       norm+=w;
       const v2=(band.vx**2+band.vy**2+band.vz**2)*V.gamma(E,band.alpha)/(9*(1+2*band.alpha*E)**2);
       const ph=events.reduce((a,t)=>a+t.perDOS*V.dos(V.bands[t.target],E+t.delta),0);
       const unit=r.speed_m_s*1e-24;
       const k=2*Math.PI*1e-9*Math.sqrt(2*band.md*9.1093837015e-31*q*V.gamma(E,band.alpha))/h;
       const background=ph+D.nd_cm3*unit*(hole?r.repel_nm2:r.attract_nm2);
       bandRows.push({weight:w*v2,background,k,unit,negative:unit*(hole?r.attract_nm2:r.repel_nm2),
         vo:unit*S.crossSection(k,length).partial_nm2});
     }
   }
   function mobility(vo,vo2,probability,scale,extraNeutral=0){
     let before=0,after=0,delta=0;
     for(const r of bandRows){
       const extra=extraNeutral*r.vo+vo*(probability*r.negative+(1-probability)*r.vo)+
                   vo2*r.unit*S.crossSection(r.k,scale*length).partial_nm2;
       const a=r.weight/r.background,b=r.background+extra;
       before+=a;after+=r.weight/b;delta+=a*extra/b;
     }
     return mu/(1+mu*delta*theta*norm*100/(before*after));
   }
   const replay=source.filter(t=>t.pulses===200000&&t.quality===1).map(t=>({name:t.name,d:input(t)}));
   const current=device.map(t=>({name:t.state,d:main(t)}));
   for(const {name,d} of [...replay,...current]){
     const probability=S.create()(d).voMinus;
     const b=mobility(d.initial,0,probability,0);
     const after=scale=>mobility(d.vo,d.vo2,probability,scale,d.extraNeutral);
     let directCritical=-1;
     if(after(0)>b&&after(4)<b){
       let lo=0,hi=4;
       for(let j=0;j<28;j++){
         const mid=(lo+hi)/2;
         if(after(mid)>b)lo=mid;else hi=mid;
       }
       directCritical=(lo+hi)/2;
     }
     for(const scale of [0,.5,1,1.5,2,3,4]){
       const s=S.create({vo2Scale:scale})(d);
       const a=after(scale);
       const directPpm=1e6*(a-b)/b,corePpm=s["corePpm"+suffix];
       rows.push({name,hole,scale,before:b,after:a,directPpm,corePpm,errorPpm:corePpm-directPpm,
         directCritical,coreCritical:s["criticalScale"+suffix]});
     }
   }
 }
 return rows;
}
function wells(){
 const rows=[];
 for(const band of [0,6,7])for(const scale of [1,2,3,4]){
   const b=V.bands[band],length=(band?D.lengthP_nm:D.lengthN_nm)*scale;
   for(const E of [.001,.01,theta,.05,.1,.3]){
     const m=b.md*9.1093837015e-31,k=2*Math.PI*1e-9*Math.sqrt(2*m*q*V.gamma(E,b.alpha))/h;
     const result=S.crossSection(k,length);
     const depth_eV=(h*result.u/(2*Math.PI*D.radius_nm*1e-9))**2/(2*m*q);
     rows.push({band,scale,energy_eV:E,k_nm:k,length_nm:length,depth_eV,...result,
       zeroRange_nm2:4*Math.PI/(k*k+1/(length*length))});
   }
 }
 return rows;
}
if(require.main===module){
 for(const [label,build] of Object.entries({Replay:replay,Lu:lu,Star:star,Kernel:sensitivity,
   Scale:scale,Limits:limits,Direct:direct,Well:wells})){
   const records=build();
   for(const row of records)for(const value of Object.values(row))assert.ok(Number.isFinite(value)||typeof value==="string");
   write("scatter"+label+"43",records);console.log(label,records.length);
 }
}
module.exports={replay,lu,star,sensitivity,scale,limits,direct,wells};
