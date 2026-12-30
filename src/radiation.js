/* Silicon radiation response. Energies in MeV, distances in µm and times in ps.
   STAR columns: kinetic energy, ionizing, other, total, CSDA mass range.
   Photon columns: energy, mass attenuation, mass energy-absorption. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js");
const M=root.MosPhysics||require("./mos.js");
const tables=root.SiliconRadiationData||require("../source/si-radiation.json");
const density=2.33, massPerMicron=density*1e-4, charge=L.q*1e15;
const defaults={species:"proton",energy:10,spread:.1,work:4.5,barrier:4.25,
  vacuumField:0,velocityE:.10,velocityH:.06,pairCost:3.65,fluence:1e6,oxideDose:0,retained:.05,referenceQE:0,referenceI:1,spotA:1.63,spotB:1.63,
  fano:.118,readNoise:0};
const ranges={spread:[.001,100],work:[1,10],barrier:[.1,10],vacuumField:[0,100],
  velocityE:[.0001,.3],velocityH:[.0001,.3],pairCost:[3,5],fluence:[0,1e16],oxideDose:[0,1e8],retained:[0,1],
  referenceQE:[0,1],referenceI:[1e-6,1e9],spotA:[.04,1e5],spotB:[.04,1e5],
  fano:[0,1],readNoise:[0,1e6]};
function bounds(species){
 if(typeof species!=="string"||!Object.hasOwn(tables,species))throw Error("Нет таблицы для этой частицы.");
 const a=tables[species];
 return [a[0][0],a.at(-1)[0]];
}
function validate(settings){
 const limits={...ranges,energy:bounds(settings.species)};
 for(const [key,[lo,hi]] of Object.entries(limits)){
   const value=settings[key];
   if(!Number.isFinite(value)||value<lo||value>hi)throw Error(key+" ∈ ["+lo+" … "+hi+"]");
 }
 return settings;
}
// Upper bound keeps the two Si K-edge limits on separate interpolation intervals.
function lowerRow(table,column,value){
 let lo=0,hi=table.length;
 while(lo<hi){
   const mid=(lo+hi)>>>1;
   if(table[mid][column]<=value)lo=mid+1;else hi=mid;
 }
 return lo-1;
}
function interpolate(table,value,from,to){
 const index=lowerRow(table,from,value);
 if(index<0)return table[0][to]*value/table[0][from];
 const a=table[index],b=table[index+1];
 if(!b||a[from]===value)return a[to];
 const fraction=Math.log(value/a[from])/Math.log(b[from]/a[from]);
 return a[to]*Math.exp(fraction*Math.log(b[to]/a[to]));
}
// Integral of the piecewise-linear ionizing fraction in energy space.
// Deposits telescope under arbitrary subdivision of a silicon column.
function partition(table){
 const fraction=table.map(row=>row[1]/(row[1]+row[2]));
 const sums=[fraction[0]*table[0][0]];
 for(let i=1;i<table.length;i++){
   const width=table[i][0]-table[i-1][0];
   sums.push(sums.at(-1)+width*(fraction[i]+fraction[i-1])/2);
 }
 return energy=>{
   const i=lowerRow(table,0,energy);
   if(i<0)return energy*fraction[0];
   if(i===table.length-1)return sums[i];
   const delta=energy-table[i][0],width=table[i+1][0]-table[i][0];
   return sums[i]+delta*(fraction[i]+.5*delta*(fraction[i+1]-fraction[i])/width);
 };
}
function source(species,energy){
 validate({...defaults,species,energy});
 const table=tables[species];
 if(species==="photon"){
   const mu=interpolate(table,energy,0,1)*massPerMicron;
   const muEn=interpolate(table,energy,0,2)*massPerMicron;
   return {range:null,mu,muEn,LET:null,attenuationLength:1/mu,
     remaining:z=>energy*Math.exp(-mu*z),
     deposit:(z,dz)=>{
       const removed=energy*Math.exp(-mu*z)*(-Math.expm1(-mu*dz));
       const ion=removed*muEn/mu;
       return {ion,other:removed-ion};
     }};
 }
 const range=interpolate(table,energy,0,4)/massPerMicron;
 const ionization=partition(table);
 const remaining=z=>z<=0?energy:z>=range?0:interpolate(table,(range-z)*massPerMicron,4,0);
 return {range,mu:null,muEn:null,attenuationLength:null,remaining,
   LET:interpolate(table,energy,0,1)*1e-3,
   deposit:(z,dz)=>{
     const before=remaining(z),after=remaining(z+dz);
     const ion=L.clip(ionization(before)-ionization(after),0,before-after);
     return {ion,other:before-after-ion};
   }};
}
// Normal CDF via the complementary error function. Avoid subtracting two
// values near one for tracks well outside the rectangular electrode.
function tail(x){
 if(x===0)return .5;
 const t=1/(1+.2316419*x);
 return Math.exp(-x*x/2)/Math.sqrt(2*Math.PI)*t*
   (.319381530+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));
}
function acceptance(length,offset,sigma){
 const a=(Math.abs(offset)-length/2)/sigma,b=(Math.abs(offset)+length/2)/sigma;
 return L.clip((a>0?tail(a):1-tail(-a))-tail(b),0,1);
}
// Absolute photoemission requires an illuminated free surface and a measured
// integrated yield. For an incoherent Gaussian pair integrate every term of
// (I_A + I_B)^m in space and time, including different radii and durations.
function emission(r,settings,m,work){
 const {p,b}=r;
 const outputs={surfaceOrder:m,emissionMoment:null,externalQE:null,emittedElectrons:null,
   emitted_fC:null,average_A:null,surfaceGammaLower:null,emissionLimit:null};
 if(p.shape!=="gauss"||!["gauss","pair"].includes(p.pulse)){
   outputs.emissionLimit="shape";return outputs;
 }
 if(!(b.energy>0)){outputs.emissionLimit="dark";return outputs}
 const coeff=4*Math.LN2,profile=Math.PI/2*Math.sqrt(Math.PI/coeff);
 const wa=settings.spotA*1e-6,wb=settings.spotB*1e-6;
 const ta=p.width*1e-12,tb=p.widthB*1e-12,T=p.delayB*1e-12;
 const ia=(b.pair?b.pair.A.energy:b.energy)/(profile*wa**2*ta);
 const ib=(b.pair?b.pair.B.energy:0)/(profile*wb**2*tb);
 const omega=2*Math.PI*L.c/(p.lambda*1e-9);
 const Up=(ia+ib)*L.q/(2*9.1093837e-31*L.c*L.e0*omega**2);
 outputs.surfaceGammaLower=Math.sqrt(work/(2*Up));
 const ref=settings.referenceI*1e13;
 let sum=0,binomial=1;
 for(let a=0;a<=m;a++){
   const h=m-a,A=a/ta**2,B=h/tb**2;
   const overlap=Math.exp(-coeff*A*B*T*T/(A+B));
   sum+=binomial*(ia/ref)**a*(ib/ref)**h*overlap/((a/wa**2+h/wb**2)*Math.sqrt(A+B));
   binomial*=(m-a)/(a+1);
 }
 const moment=m**1.5*profile*ref*sum/b.energy;
 outputs.emissionMoment=moment;
 const qe=settings.referenceQE*moment;
 if(!settings.referenceQE)outputs.emissionLimit="calibration";
 else if(outputs.surfaceGammaLower<3)outputs.emissionLimit="field";
 else if(m*qe>1)outputs.emissionLimit="saturation";
 else{
   outputs.externalQE=qe;
   outputs.emittedElectrons=qe*b.energy/b.photon;
   outputs.emitted_fC=outputs.emittedElectrons*charge;
   outputs.average_A=outputs.emittedElectrons*L.q*p.rep*1e6;
 }
 return outputs;
}
function thresholds(r,settings){
 const {p,b}=r;
 const lowering=Math.sqrt(L.q*settings.vacuumField*1e6/(4*Math.PI*L.e0));
 const work=settings.work-lowering;
 const order=e=>Math.ceil(e/b.ev);
 const photons=b.energy/b.photon;
 // Vacuum plane-wave scale using the specified nominal waist, before transmission.
 const I=b.pair?Math.max(b.pair.A.I,b.pair.B.I):b.I;
 const field=Math.sqrt(2*I/(L.e0*L.c)),omega=2*Math.PI*L.c/(p.lambda*1e-9);
 const a0=L.q*field/(9.1093837e-31*L.c*omega);
 return {nominal_W_cm2:I*1e-4,a0,ponderomotive_eV:511000*a0*a0/4,
   photon_eV:b.ev,photons,bandOrder:order(b.m.gap),
   oxideOrder:order(settings.barrier),vacuumOrder:order(work),lowering_eV:lowering,
   photoelectron_eV:order(work)*b.ev-work,
   linearPairs:r.one/b.photon,twoPairs:.5*r.two/b.photon,
   secondary:r.pair?.impactPairs||0,quantumYield:photons?r.generated/photons:null,
   responsivity:r.mos&&b.energy?r.mos.charge_fC*1e-15/b.energy:null,
   exposure_nm:p.lambda,...emission(r,settings,order(work),work)};
}
// Impulse response of a separate planar sensor. Each pair induces charge
// q*(distance_e+distance_h)/thickness in the absence of losses.
function ramo(layers,d,settings,tau,bins=160){
 const {velocityE,velocityH}=settings;
 const dt=d/Math.min(velocityE,velocityH)/bins,trace=[];
 let laser=0,particle=0;
 for(let i=0;i<bins;i++){
   const t=i*dt;
   let a=0,b=0;
   for(const layer of layers){
     const electron=Math.min(dt,Math.max(0,layer.x/velocityE-t));
     const hole=Math.min(dt,Math.max(0,(d-layer.x)/velocityH-t));
     const survival=duration=>tau===Infinity?duration:Math.exp(-t/tau)*(-Math.expm1(-duration/tau))*tau;
     const induced=charge*(velocityE*survival(electron)+velocityH*survival(hole))/d;
     a+=layer.laser*induced;b+=layer.particle*induced;
   }
   laser+=a;particle+=b;
   trace.push({t_ps:t+.5*dt,laser_mA:a/dt,particle_mA:b/dt});
 }
 return {trace,dt,laser,particle};
}
// Ionizing dose in SiO2 must be supplied independently from the Si column.
// Effective yield includes prompt recombination, trapping and annealing.
function oxide(p,settings){
 const densityKgCm3=.0022, pairEnergyJ=17*L.q;
 const generated=settings.oxideDose*densityKgCm3/pairEnergyJ*p.tox*1e-7;
 const trapped=generated*settings.retained;
 const Cox=L.e0*p.kox/(p.tox*1e-9);
 return {oxideDose_Gy:settings.oxideDose,retained:settings.retained,oxidePairs_cm2:generated,
   trapped_cm2:trapped,oxideShift_mV:-1000*L.q*1e4*trapped*(1-p.oxidePos)/Cox};
}
// Full-energy events and the mean of attenuated incident photons are distinct.
function photopeak(settings,track,depth){
 const {energy,pairCost,fano,readNoise}=settings;
 const pairs=energy*1e6/pairCost;
 const rms=Math.sqrt(fano*pairs+readNoise**2);
 return {interaction:-Math.expm1(-track.mu*depth),photopeakPairs:pairs,photopeak_fC:pairs*charge,
   fano,readNoise_e:readNoise,sigma_e:rms,FWHM_eV:Math.sqrt(8*Math.LN2)*pairCost*rms};
}
function compare(r,settings=defaults){
 const {p,b,g,field}=r;
 if(b.key!=="si")throw Error("Таблицы торможения относятся к кремнию.");
 validate(settings);
 const track=source(settings.species,settings.energy),sigma=settings.spread;
 const aperture=acceptance(p.L,p.offset,sigma)*acceptance(p.W,0,sigma);
 const area=M.rectWeights(p,g);
 const film=g.back*1e6,slab=Math.min(film,p.photoDepth);
 const profile=[],layers=[];
 let distance=0,ion=0,other=0,laserFeed=0,particleFeed=0;
 let laserSlab=0,particleSlab=0,uniformFeed=0,underGate=0;
 for(let i=0;i<g.nz;i++){
   const step=g.dz[i]*1e6,x=g.x[i]*1e6;
   const deposit=g.active[i]?track.deposit(distance,step):{ion:0,other:0};
   ion+=deposit.ion;other+=deposit.other;
   const particle=deposit.ion*1e6/settings.pairCost;
   let laser=0,inside=0;
   for(let j=0;j<g.nr;j++){
     const a=i*g.nr+j,density=field.pairs[a];
     laser+=density*g.volume[a]*1e6;
     const column=area[j]*p.L*p.W*step*1e-12; // cm³
     inside+=density*column;
     if(g.active[i])underGate+=field.absorbed[a]*column;
   }
   const left=Math.max(0,x-step/2),right=x+step/2;
   let captured=0,optical=0;
   if(x<film&&g.active[i]){
     const sensitivity=p.collection*Math.exp(-left/p.photoDepth)*
       (-Math.expm1(-step/p.photoDepth))*p.photoDepth/step;
     uniformFeed+=particle*sensitivity;
     captured=particle*aperture*sensitivity;
     optical=inside*sensitivity;
     laserFeed+=optical;particleFeed+=captured;
     const stop=Math.min(right,slab);
     if(stop>left){
       const width=stop-left;
       const start=distance+(p.source==="back"?right-stop:0);
       const selected=track.deposit(start,width).ion*1e6/settings.pairCost;
       const layer={x:(left+stop)/2,laser:inside*width/step,particle:selected*aperture};
       layers.push(layer);laserSlab+=layer.laser;particleSlab+=layer.particle;
     }
   }
   profile.push({z_um:g.z[i]*1e6,x_um:x,dz_um:step,laser_pairs_um:laser/step,
     particle_pairs_um:particle/step,laser_feed_um:optical/step,particle_feed_um:captured/step,
     ionizing_keV:deposit.ion*1e3,other_keV:deposit.other*1e3});
   if(g.active[i])distance+=step;
 }
 const response=ramo(layers,slab,settings,p.tau*1000);
 const left=track.remaining(distance),particles=ion*1e6/settings.pairCost;
 const ratio=(a,b)=>b>0?a/b:null;
 const terminal=-Math.expm1(-p.vd/p.collectionBias)/(1+p.collectionTime/(p.tau*1000));
 const areaCm2=p.L*p.W*1e-8,kgPerCm2=distance*massPerMicron*1e-3;
 const equivalentFluence=ratio(laserFeed,uniformFeed*areaCm2);
 const dosePerFluence=ion*1e6*L.q/kgPerCm2;
 const summary={species:settings.species,energy_MeV:settings.energy,spread_um:sigma,
   fluence_cm2:settings.fluence,meanIonDose_Gy:settings.fluence*dosePerFluence,
   uniformFeed_fC:settings.fluence*areaCm2*uniformFeed*charge,matchingFluence_cm2:equivalentFluence,
   matchingDose_Gy:equivalentFluence==null?null:equivalentFluence*dosePerFluence,
   optical_J_kg:underGate/(areaCm2*kgPerCm2),pairCost_eV:settings.pairCost,silicon_um:distance,range_um:track.range,
   attenuation_um:track.attenuationLength,LET_MeV_cm2_mg:track.LET,
   ion_MeV:ion,other_MeV:other,exit_MeV:left,incidentFraction:aperture,
   energyError:Math.abs(ion+other+left-settings.energy)/settings.energy,
   pairs:particles,generated_fC:charge*particles,laserPairs:r.generated,
   laserGenerated_fC:charge*r.generated,laserFeed_fC:charge*laserFeed,feed_fC:charge*particleFeed,
   laserTerminal_fC:r.mos?charge*laserFeed*terminal:null,terminal_fC:r.mos?charge*particleFeed*terminal:null,
   byGeneration:ratio(r.generated,particles),byFeed:ratio(laserFeed,particleFeed),
   laserLET_MeV_cm2_mg:laserSlab*settings.pairCost*1e-6/(massPerMicron*1e3*slab),
   depth_um:slab,laserSlab_fC:charge*laserSlab,slab_fC:charge*particleSlab,
   laserRamo_fC:response.laser,ramo_fC:response.particle,byRamo:ratio(response.laser,response.particle),
   ...thresholds(r,settings),...(p.type==="mos"?oxide(p,settings):{}),
   ...(settings.species==="photon"?photopeak(settings,track,distance):{
     interaction:null,photopeakPairs:null,photopeak_fC:null,fano:null,readNoise_e:null,sigma_e:null,FWHM_eV:null})};
 return {summary,profile,trace:response.trace};
}
root.Radiation={defaults,bounds,ranges,validate,source,acceptance,emission,thresholds,ramo,oxide,photopeak,compare};
if(typeof module!=="undefined")module.exports=root.Radiation;
})(globalThis);
