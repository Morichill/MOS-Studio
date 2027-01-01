"use strict";
// Re-integrate archived Yukawa cross sections with separate ionic signs.
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const read=require("./study-table.cjs"),{csv}=require("../src/experiment.js");
const C=require("../src/centres42.js");
const V=require("../src/valleys.js"),{q,kB}=require("../src/physics.js");
const tab=require("../src/transport41.js").create();
const gridN=[1e10,1e12,1e13,1e14,1e15,1e16],gridD=[1.2e13,1e14,1e15,3e15,1e16,3e16];

function waves(steps=192,source){
 const data=(source??read("transportWaves41",3456)).filter(r=>r.steps===steps);
 const gridS=[...new Set(data.map(r=>r.screen_cm3))].sort((a,b)=>a-b);
 function kernel(screen,hole){
   const rows=[],theta=kB*300/q,scale=hole?tab.phononScaleP:tab.phononScaleN;
   let norm=0;
   for(const id of hole?[6,7]:[0]){
     const band=V.bands[id],events=V.mechanisms(id,300,{acoustic:scale,phonons:scale});
     const group=data.filter(r=>r.screen_cm3===screen&&r.band===id).sort((a,b)=>a.j-b.j);
     assert.equal(group.length,steps);
     for(const [j,r] of group.entries()){
       assert.equal(r.j,j);
       const u=(j+.5)*4/steps,E=theta*u*u;
       const w=u*Math.exp(-u*u)*V.dos(band,E);
       const v2=(band.vx**2+band.vy**2+band.vz**2)*V.gamma(E,band.alpha)/(9*(1+2*band.alpha*E)**2);
       const ph=events.reduce((a,c)=>a+c.perDOS*V.dos(V.bands[c.target],E+c.delta),0);
       const unit=r.speed_m_s*1e-24;
       rows.push({w:w*v2,ph,positive:unit*(hole?r.repel_nm2:r.attract_nm2),
         negative:unit*(hole?r.attract_nm2:r.repel_nm2),born:unit*r.born_nm2});
       norm+=w;
     }
   }
   // Difference of integrands before division to resolve the ppm regime.
   return (nd,neg,pos,born=false)=>{
     let before=0,after=0,delta=0;
     for(const r of rows){
       const initial=r.ph+nd*(born?r.born:r.positive);
       const extra=born?(pos+neg)*r.born:neg*r.negative+pos*r.positive;
       const a=r.w/initial,b=initial+extra;
       before+=a;after+=r.w/b;delta+=a*extra/b;
     }
     return delta*theta*norm*100/(before*after);
   };
 }
 const operators=gridS.map(screen=>[kernel(screen,false),kernel(screen,true)]);
 const lookup=[];
 for(const nd of gridD)for(const pair of operators)for(const op of pair)for(const positive of [false,true]){
   lookup.push(gridN.map(n=>{
     const x=op(nd,positive?0:n,positive?n:0);
     return +((x/op(nd,n,0,true)).toPrecision(10));
   }));
 }
 return {gridS,operators,lookup};
}

function write(name,rows){
 for(const row of rows)for(const v of Object.values(row)){
   assert.ok(typeof v==="string"||Number.isFinite(v),"Invalid cell in "+name);
 }
 fs.writeFileSync(path.resolve(__dirname,"../data/"+name+".csv"),csv(rows)+"\r\n");
}
const density=2e14;
function cases(){
 const f=C.create(),rows=[];
 const populations=[
   ["clean",0,0,0,0],["VO",1,0,0,0],["VOH",0,1,0,0],["VO2",0,0,1,0],
   ["VOH2",0,0,0,1],["intermediate",.5,.5,0,0],["mixed",.5,.01,.24,.25],
   ["completed",.5,0,.25,.25],["lost",.5,0,0,0]
 ];
 const ref=f({vo:density});
 for(const [name,a,h,b,g] of populations){
   const state={vo:a*density,voh:h*density,vo2:b*density,voh2:g*density};
   const r=f(state),loss=r.voLoss_s1+r.vohLoss_s1;
   const row={name,n_cm3:C.defaults.n_cm3,p_cm3:C.defaults.p_cm3,...state,...r,
     waveExtrapolated:+r.waveExtrapolated,screenClamped:+r.screenClamped,degenerate:+r.degenerate,
     tauWith10us_ns:1e9/(loss+1e5)};
   for(const kind of ["mu","wave","contact","active","unitary"])for(const s of ["N","P"]){
     const key=kind+s;
     row[key+"_ppm"]=1e6*(r[key]/ref[key]-1);
   }
   rows.push(row);
 }
 return rows;
}

// Each line varies only the two VOH transitions, never the VO control.
// Matching a DLTS energy is not an identification of the atomic defect.
function spectra(){
 const controls=[
   ["reference",{}],
   ["Makarenko2003",{vohDonor_eV:.29}],
   ["Tokuda2000",{vohAcceptor_eV:.31}],
   ["BPW34_energy",{vohAcceptor_eV:.324}],
   ["BPW34_apparent",{vohAcceptor_eV:.324,vohN_cm2:8.11e-13,vohDonorN_cm2:1e-15}],
   ["pSi_P2_candidate",{vohDonorP_cm2:3.2e-14}]
 ];
 const rows=[];
 for(const [name,settings] of controls){
   const c={...C.defaults,...settings},f=C.create(c);
   const a=f({vo:density}),b=f({voh:density}),times=f.step(0);
   rows.push({name,vohDonor_eV:c.vohDonor_eV,vohAcceptor_eV:c.vohAcceptor_eV,
     donorN_cm2:c.vohDonorN_cm2??c.vohN_cm2,donorP_cm2:c.vohDonorP_cm2??c.vohP_cm2,
     acceptorN_cm2:c.vohN_cm2,acceptorP_cm2:c.vohP_cm2,
     plus:b.positive_cm3/density,minus:b.negative_cm3/density,z2:b.charged_cm3/density,
     voLoss_s1:a.voLoss_s1,vohLoss_s1:b.vohLoss_s1,
     maxVOHForCharge:a.charged_cm3/b.charged_cm3,maxVOHForLoss:a.voLoss_s1/b.vohLoss_s1,
     muN:b.muN,muP:b.muP,vohFast_ns:times.vohFast_ns,vohSlow_ns:times.vohSlow_ns});
 }
 return rows;
}
function sensitivity(){
 const rows=[],grid=[1e-17,1e-15,1e-13],nd=C.defaults.nd_cm3;
 for(const p of [1e14,C.defaults.p_cm3,1e16]){
   const n=p===C.defaults.p_cm3?C.defaults.n_cm3:p+nd;
   for(const vohN_cm2 of grid)for(const vohP_cm2 of grid)
   for(const vohDonorN_cm2 of grid)for(const vohDonorP_cm2 of grid){
     const c={n_cm3:n,p_cm3:p,vohN_cm2,vohP_cm2,vohDonorN_cm2,vohDonorP_cm2};
     const f=C.create(c),a=f({vo:density}),b=f({voh:density});
     rows.push({...c,plus:b.positive_cm3/density,minus:b.negative_cm3/density,z2:b.charged_cm3/density,
       voLoss_s1:a.voLoss_s1,vohLoss_s1:b.vohLoss_s1,
       maxVOHForCharge:a.charged_cm3/b.charged_cm3,maxVOHForLoss:a.voLoss_s1/b.vohLoss_s1,
       muN:b.muN,muP:b.muP,waveExtrapolated:+b.waveExtrapolated});
   }
 }
 return rows;
}
function steps(){
 const f=C.create();
 return [0,.0002,.001,.01,.1,1,4,10,30,80,100,300,1000,1e4].map(f.step);
}

// BPW34, 96.6 MeV protons, OCVD at 23 °C, DOI 10.1063/5.0286829,
// Table III. The common baseline induces covariance between rows.
function lifetimes(){
 const measured=[[0,28.23,.11],[4.52e9,27.29,.08],[4.52e10,27.32,.07],[4.52e11,19.13,.04]];
 const [,base,err]=measured[0];
 return measured.map(([fluence_neq_cm2,tau_us,sigma_us])=>{
   const deltaRate_s1=1e6*(1/tau_us-1/base);
   const sigmaRate_s1=fluence_neq_cm2?1e6*Math.hypot(sigma_us/tau_us**2,err/base**2):0;
   return {fluence_neq_cm2,tau_us,sigma_us,deltaRate_s1,sigmaRate_s1};
 });
}
function bpw34(){
 const rows=lifetimes(),N=5.07e9,sigma=8.11e-13; // Table IV, peak P2
 const slope=rows.reduce((s,r)=>s+r.fluence_neq_cm2*r.deltaRate_s1,0)/
             rows.reduce((s,r)=>s+r.fluence_neq_cm2**2,0);
 const effective=rows.at(-1).deltaRate_s1/(N*1e7);
 const loss=c=>C.create(c)({voh:N}).vohLoss_s1;
 return {inverseSlope_s_cm2:1/slope,requiredEffective_cm2:effective,
   oneLevelHypotheticalP_cm2:effective*sigma/(sigma-effective),
   reference_s1:loss({}),apparent_s1:loss({vohAcceptor_eV:.324,vohN_cm2:sigma,vohDonorN_cm2:1e-15})};
}

// Use grid concentrations and mixed signs not present in the lookup.
// Both full wave and exact Born increments use the same energy rule.
function validation(midpoint=false){
 const {gridS,operators}=midpoint?waves(96,read("centreScreen42",864)):waves();
 const coarse=midpoint?null:waves(96),rows=[];
 for(const [s,screen] of gridS.entries())for(const nd of [1.2e13,3e13,3e14,2e15,6e15,2e16,3e16]){
   for(const ions of [3e11,2e12,5e13,7e14,2e15,7e15])for(const pos of [0,.25,.5,.75,1]){
     const neg=ions*(1-pos),plus=ions*pos;
     const correction=C.correction(screen,nd,neg,plus);
     for(const hole of [0,1]){
       const op=operators[s][hole],ref=op(nd,neg,plus),born=op(nd,neg,plus,true);
       const applied=hole?correction.factorP:correction.factorN;
       rows.push({screen_cm3:screen,nd_cm3:nd,ions_cm3:ions,positive:pos,hole,born,wave:ref,
         factor:ref/born,applied,error_pct:100*(applied*born/ref-1),
         ...(midpoint?{}:{coarse_pct:100*(coarse.operators[s][hole](nd,neg,plus)/ref-1)})});
     }
   }
 }
 return rows;
}

function local(){
 const {operators}=waves(),rows=[];
 for(const row of cases().slice(1))for(const hole of [0,1]){
   const d=C.defaults,op=operators[0][hole],clean=hole?d.muP:d.muN;
   const exact=op(d.nd_cm3,row.negative_cm3,row.positive_cm3);
   const wave=clean/(1+clean*exact),applied=hole?row.waveP:row.waveN;
   rows.push({name:row.name,hole,clean,exactWave:wave,applied,error_ppm:1e6*(applied/wave-1)});
 }
 return rows;
}
// Geometric midpoints of the three interpolation intervals. These
// radial solves are a hold-out, never used to construct the table.
function screenRows(device=false){
 const {crossSection}=require("./transport41.cjs");
 const {gridS}=waves(),rows=[];
 const screens=device?[2162369037623477]:gridS.slice(1).map((s,i)=>Math.sqrt(s*gridS[i]));
 for(const screen of screens){
   const steps=96;
   for(const id of [0,6,7])for(let j=0;j<steps;j++){
     const u=(j+.5)*4/steps;
     rows.push({steps,j,...crossSection(id,u*u,screen)});
   }
   console.log("Screen",screen);
 }
 return rows;
}
function deviceControl(){
 const {gridS,operators}=waves(96,read("centreDevice42",288));
 const samples=read("compare42-micro",7),initial=samples[0],rows=[];
 assert.equal(initial.state,"before");
 const {electrons_cm3:n,holes_cm3:p}=read("compare42-metrics",7)[0];
 assert.ok(Math.abs((n+p)/gridS[0]-1)<1e-10,"Refresh device screens after changing injection");
 for(const hole of [0,1]){
   const op=operators[0][hole],clean=hole?C.defaults.muP:C.defaults.muN;
   const ref=x=>clean/(1+clean*op(C.defaults.nd_cm3,x.negative_cm3,x.positive_cm3));
   const first=ref(initial);
   for(const s of samples){
     const wave=ref(s),applied=hole?s.waveP:s.waveN,delta_ppm=1e6*(wave/first-1);
     const applied_ppm=hole?s.wavePpmP:s.wavePpmN;
     rows.push({state:s.state,hole,screen_cm3:gridS[0],used_cm3:s.waveScreen_cm3,
       exactWave:wave,applied,error_ppm:1e6*(applied/wave-1),delta_ppm,applied_ppm,
       deltaError_ppm:applied_ppm-delta_ppm});
   }
 }
 return rows;
}
if(require.main===module){
 if(process.argv.includes("--screen"))write("centreScreen42",screenRows());
 else if(process.argv.includes("--device"))write("centreDevice42",screenRows(true));
 else if(process.argv.includes("--table")){
   console.log(waves().lookup.map(x=>JSON.stringify(x)).join(",\n"));
 }else{
   const files={centres42:cases(),centreLevels42:spectra(),centreSensitivity42:sensitivity(),
     centreStep42:steps(),centreWave42:validation(),centreMidpoint42:validation(true),
     centreLocal42:local(),centreLifetime42:lifetimes(),centreCheck42:deviceControl()};
   console.log("BPW34",bpw34());
   for(const [name,rows] of Object.entries(files)){write(name,rows);console.log(name,rows.length);}
 }
}
module.exports={waves,cases,spectra,sensitivity,steps,validation,local,lifetimes,bpw34,screenRows,deviceControl};
