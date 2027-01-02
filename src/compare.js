"use strict";
// Paired Si IGBT study at fixed bias and T=300 K after treatment.
// The same initial H profile, geometry, dose convention and annealing time
// are used in each branch. The beams are applied before the pulse train.
const P=require("./passivate.js"),K=require("./anneal41.js"),A=require("./hydrogen42.js");
const B=require("./beams42.js"),C=require("./centres42.js");
const defaults=Object.freeze({
  "center_um": 8,
  "sigma_um": 5,
  "density_cm3": 200000000000000,
  "oxygen_cm3": 200000000000000000,
  "hMode": "bulk",
  "hydrogen_cm3": 500000000000000000,
  "hCenter_um": 8,
  "hSigma_um": 1,
  "bath_K": 300,
  "seconds": 10,
  "wavelength_nm": 1550,
  "width_ps": 300,
  "energy_nJ": 50,
  "focus_um": 8.2,
  "waist_um": 0.5,
  "radius_um": 0.2,
  "pulses": 100000,
  "alphaMode": "cold",
  "fca_cm2": 1.45e-17,
  "yieldPair": 0,
  "electron_MeV": 1,
  "proton_MeV": 0.6256,
  "electron_cm2": 10000000000000,
  "proton_cm2": 10000000000,
  "survival": 0.001,
  "mobile": 0.1,
  "current_Acm2": 100,
  "gate_V": 15,
  "tau_ns": 1000,
  "quality": 1,
  "vohN_cm2": 1e-15,
  "vohP_cm2": 1e-15,
  "propagation": "wave"
});
const limits={
 center_um:[2,30],sigma_um:[.5,40],density_cm3:[1e10,1e15],oxygen_cm3:[1e15,1e18],
 hydrogen_cm3:[0,1e18],hCenter_um:[0,30],hSigma_um:[.1,20],bath_K:[300,500],seconds:[.001,1e5],
 wavelength_nm:[460,1600],width_ps:[.2,10000],energy_nJ:[0,1e5],focus_um:[0,50],waist_um:[.5,60],
 radius_um:[.2,30],pulses:[1,1e6],fca_cm2:[0,1e-15],yieldPair:[0,1],electron_MeV:[.1,10],proton_MeV:[.1,15],
 electron_cm2:[0,1e16],proton_cm2:[0,1e16],survival:[0,1],mobile:[0,1],current_Acm2:[1,300],
 gate_V:[8,20],tau_ns:[300,1e4],quality:[1,3],vohN_cm2:[1e-18,1e-12],vohP_cm2:[1e-18,1e-12]
};
const branches=["before","dark","laser","electron","proton","eLaser","pLaser"];
function parse(raw,maxPulses=1e6){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Нужен объект параметров сравнения.");
 for(const key of Object.keys(raw))if(!Object.hasOwn(defaults,key))throw Error("Неизвестный параметр: "+key);
 const c={...defaults,...raw};
 for(const [key,[a,b]] of Object.entries(limits)){
   const v=c[key];
   const max=key==="pulses"?maxPulses:b;
   if(!Number.isFinite(v)||v<a||v>max||(["quality","pulses"].includes(key)&&!Number.isInteger(v)))
     throw Error(key+" ∈ ["+a+" … "+max+"]");
 }
 if(!["none","surface","bulk","layer"].includes(c.hMode))throw Error("Неизвестный источник водорода.");
 if(!["wave","rays"].includes(c.propagation))throw Error("Неизвестная модель распространения.");
 if(c.propagation==="wave"&&c.wavelength_nm<1200)throw Error("Для длины волны менее 1200 нм выберите лучевую модель.");
 if(!["thermal","cold"].includes(c.alphaMode)||c.alphaMode==="thermal"&&c.wavelength_nm>1064)
   throw Error("Температурная оптика доступна при 460–1064 нм.");
 if(c.energy_nJ&&c.seconds+1e-12<2e-5*c.pulses)throw Error("Для модели с охлаждением увеличьте интервал между импульсами до 20 мкс или более.");
 P.parse({current_Acm2:c.current_Acm2,gate_V:c.gate_V});
 return c;
}
function setup(raw){
 const parameters=parse(raw),c={...P.defaults,...parameters,mode:"pulse",species:"VO",side:"front"};
 const g=A.mesh(c),ctx=P.context(c,g);
 const e=B.profile({kind:"electron",energy_MeV:c.electron_MeV,fluence_cm2:c.electron_cm2},g);
 const p=B.profile({kind:"proton",energy_MeV:c.proton_MeV,fluence_cm2:c.proton_cm2},g);
 const initial=K.inventory(c,g);initial.hydrogen.set(g.mobile);
 return {parameters,c,g,ctx,e,p,initial};
}
function locality(c,g,s){
 let best=0,peak=-1,all=0,inSlice=0,delta=0,baseline=0,front=0;
 for(let i=0;i<g.x.length;i++){
   const second=c.vo2StarFraction===undefined?s.hydrogenated[i]:c.vo2StarFraction*s.product[i];
   const x=g.x[i],removed=g.initial[i]-s.parent[i]-second,gain=Math.max(0,removed);
   if(x<1){front+=removed*g.dx[i];continue}
   if(gain>best){best=gain;peak=x}
   all+=gain*g.dx[i];
   const width=Math.max(0,Math.min(x+g.dx[i]/2,c.center_um+.5)-Math.max(x-g.dx[i]/2,c.center_um-.5));
   delta+=width*removed;baseline+=width*g.initial[i];inSlice+=width*gain;
 }
 const scale=Math.PI*c.radius_um**2*1e-12;
 const removed_pct=100*delta/baseline,targetCount=delta*scale;
 const peak_um=best>1e-10*c.density_cm3?peak:-1;
 const share_pct=peak_um<0?0:100*inSlice/all;
 const selective=+(removed_pct>=50&&share_pct>=50&&Math.abs(peak_um-c.center_um)<=.5&&targetCount>=1);
 return {removed_pct,peak_um,share_pct,targetCount,selective,initialCount:baseline*scale,emitterCount:front*scale};
}
function warning(c,beam,h,u,point){
 const flags=["VOH_CAPTURE_ASSUMED","CHANNEL_FIXED","OCCUPANCY_STEADY"];
 if(c.hMode==="layer")flags.push("PRESCRIBED_H_LAYER");
 if(beam)flags.push("BEAM_SURVIVAL_ASSUMED","BEAM_ISOTHERMAL",...beam.flags);
 if(h){
   flags.push("CYCLE_AVERAGE","THERMAL_H","BARE_SILICON");
   if(h.peak>573.15)flags.push("HOT_EXTRAPOLATION");
   if(h.check.drude_rad>.3||h.check.peakPairs_cm3>1e19)flags.push("STRONG_EXCITATION");
   if(h.check.edgeFraction>.01||h.check.maxPhaseStep>.2)flags.push("REFINE_FIELD");
   if(h.check.residualTemperature_K>1)flags.push("COOLING_LIMIT");
   if(u.pulseHazard>.05)flags.push("FAST_PER_PULSE");
   if(c.yieldPair)flags.push("UNCALIBRATED_YIELD");
 }
 if(point.maxField_Vcm>1e4)flags.push("HIGH_FIELD");
 if(point.neutrality>1e-4||point.lookupError>1e-4)flags.push("REFINE_LOOKUP");
 return flags;
}
function microscopic(c,ref){
 return C.create({n_cm3:ref.electrons_cm3,p_cm3:ref.holes_cm3,nd_cm3:1.2e13,muN:1200,muP:420,
   voN_cm2:c.sigmaN_cm2,voP_cm2:c.sigmaP_cm2,vohN_cm2:c.vohN_cm2,vohP_cm2:c.vohP_cm2});
}
function population(s,i){
 return {vo:s.parent[i],voh:s.hydrogenated[i],vo2:s.product[i],voh2:s.dihydride[i]};
}
const ppm=(b,a)=>1e6*(b-a)/a;
// Average local relative changes by thickness (arithmetic
// averaging with dx weights). This is not a Hall or conductivity average.
function layer(c,g,a,ref){
 let length=0,N=0,P=0,positive=0,min=Infinity,max=-Infinity;
 for(let l=0;l<a.cells.length;l++){
   const k=a.b.indices[l],x=g.x[k],w=g.dx[k]*.5;
   const dx=Math.min(x+w,c.center_um+.5)-Math.max(x-w,c.center_um-.5);
   if(dx<=0)continue;
   const v=a.cells[l],b=ref.cells[l],n=ppm(v.muFixedN,b.muFixedN);
   N+=dx*n;P+=dx*ppm(v.muFixedP,b.muFixedP);length+=dx;
   min=Math.min(min,n);max=Math.max(max,n);
   if(n>0)positive+=dx;
 }
 if(Math.abs(length-1)>1e-8)throw Error("Неполная толщина контрольного слоя.");
 return {layerNppm:N/length,layerPppm:P/length,minNppm:min,maxNppm:max,positiveN_pct:100*positive/length};
}
function simulate(raw,options={}){
 const {parameters,c,g,ctx,e,p,initial}=setup(raw),i=g.index;
 const photo=require("./photoH42.js").track();
 const h=A.heat(c,{...options.heat,sampleCarriers:photo.sample}),bath=A.prepare(c,g,null),hot=h?A.prepare(c,g,h):bath;
 const thermal=h?.thermal??[0,c.seconds*1e9].map(time_ns=>({time_ns,axis_K:c.bath_K,surface_K:c.bath_K,mean_K:c.bath_K}));
 const peak=h?.peak??c.bath_K,surface=Math.max(...thermal.map(r=>r.surface_K));
 const before=P.solve(ctx,initial,"before");
 const calc=microscopic(c,before.m),ref=calc(population(initial,i));
 const metrics=[],micro=[],checks={},states={};
 const depth=Array.from(g.x,(x_um,k)=>({x_um,dx_um:g.dx[k],initial_cm3:g.initial[k],H0_cm3:g.mobile[k],
   Tmax_K:hot.Tmax[k],eDamage_cm3:c.survival*e.vacancies[k],pDamage_cm3:c.survival*p.vacancies[k],
   implant_cm3:p.implanted[k],eDose_Jcm3:e.dose[k],pDose_Jcm3:p.dose[k],laserDose_Jcm3:hot.sampled[k],
   ePairs_cm3:e.pairs[k],pPairs_cm3:p.pairs[k],eVac_cm3:e.vacancies[k],pVac_cm3:p.vacancies[k]}));
 for(const state of branches){
   const laser=["laser","eLaser","pLaser"].includes(state);
   const beam=["electron","eLaser"].includes(state)?e:["proton","pLaser"].includes(state)?p:null;
   const u=laser?hot:bath;
   const {s,check}=state==="before"?{s:initial,check:{}}:A.integrate(c,g,u,beam,options.kinetics);
   const a=states[state]=state==="before"?before:P.solve(ctx,s,state,before);
   const m=a.m,r=calc(population(s,i)),local=locality(c,g,s);
   const different=warning(c,beam,laser?h:null,u,m);
   if(r.waveExtrapolated)different.push("WAVE_LOOKUP_LIMIT");
   const row={...m,delta_mV:1000*(m.Vce_V-before.m.Vce_V),ppmN:ppm(r.muN,ref.muN),ppmP:ppm(r.muP,ref.muP),
     ...local,...layer(c,g,a,before),surface_K:laser?surface:c.bath_K,target_K:laser&&h?h.axisPeak:c.bath_K,
     Tmax_K:laser?peak:c.bath_K,flags:different.join("|")};
   if(state==="before")row.surface_K=row.target_K=row.Tmax_K=300;
   micro.push({state,...population(s,i),...r,wavePpmN:ppm(r.waveN,ref.waveN),wavePpmP:ppm(r.waveP,ref.waveP),
     contactPpmN:ppm(r.contactN,ref.contactN),contactPpmP:ppm(r.contactP,ref.contactP),
     unitaryPpmN:ppm(r.unitaryN,ref.unitaryN),unitaryPpmP:ppm(r.unitaryP,ref.unitaryP)});
   metrics.push(row);checks[state]=check;
   for(let k=0;k<depth.length;k++){
     const d=depth[k],active=s.parent[k]+s.hydrogenated[k];
     d[state+"Active"]=active;d[state+"VO"]=s.parent[k];d[state+"VOH"]=s.hydrogenated[k];
     d[state+"VOH2"]=s.dihydride[k];d[state+"VO2"]=s.product[k];d[state+"H"]=s.hydrogen[k];
     d[state+"Removed"]=g.initial[k]-active;
     // No base transport is defined in the first micron.
     d[state+"Nppm"]=null;d[state+"Pppm"]=null;
   }
   for(let l=0;l<a.cells.length;l++){
     const d=depth[a.b.indices[l]],v=a.cells[l],b=before.cells[l];
     d[state+"Nppm"]=ppm(v.muFixedN,b.muFixedN);d[state+"Pppm"]=ppm(v.muFixedP,b.muFixedP);
   }
 }
 const js=new Set([0,c.current_Acm2]);
 for(let k=1;k<=40;k++)js.add(Math.min(300,.99999*ctx.cap.sat)*k/40);
 const iv=Array.from(js).sort((a,b)=>a-b).map(J_Acm2=>{
   const row={J_Acm2};
   for(const state of branches)row[state+"_V"]=states[state].voltage(J_Acm2);
   return row;
 });
 const summary={parameters,metrics,checks,laser:h?.check??null,photoH:photo.summary(),electron:e.summary,proton:p.summary,
   peak_K:peak,hydrogenDiffusion_um:hot.rmsH_um,maxSinglePulseHazard:hot.pulseHazard,
   laserPeak_um:h?h.g.x[h.peakZ??0]*1e6:-1};
 return {summary,tables:{metrics,depth,thermal,iv,micro}};
}
module.exports={defaults,limits,branches,parse,setup,locality,microscopic,population,layer,simulate};
