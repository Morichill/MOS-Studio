"use strict";
// Paired VO oxygen treatments on identical geometry and bias.
const defaults=Object.freeze({
  "center_um": 8,
  "sigma_um": 5,
  "density_cm3": 200000000000000,
  "oxygen_cm3": 200000000000000000,
  "bath_K": 300,
  "seconds": 20,
  "wavelength_nm": 1550,
  "width_ps": 300,
  "energy_nJ": 54,
  "focus_um": 8.2,
  "waist_um": 0.5,
  "radius_um": 0.2,
  "pulses": 200000,
  "alphaMode": "cold",
  "fca_cm2": 1.45e-17,
  "yieldPair": 1e-10,
  "survival": 0.001,
  "current_Acm2": 100,
  "gate_V": 15,
  "tau_ns": 1000,
  "quality": 1,
  "propagation": "wave",
  "fpBarrier_eV": 6.88,
  "fpAttempt_s1": 10000000000000,
  "fpOrder": 1,
  "fpRef_cm3": 10000000000000000000,
  "vo2Scale": 1,
  "vo2StarFraction": 0,
  "bind_eV": 1.6,
  "reverseScale": 1,
  "barrierVO_eV": 1.8,
  "iReturn": 0
});
const A=require("./oxide43.js"),X=require("./compare.js"),F=require("./source43.js");
const K=require("./anneal41.js"),P=require("./passivate.js"),G=require("./hydrogen42.js");
const S=require("./scatter43.js");
const branches=["before","dark","ideal","thermal","photo","both"];
const extra={...F.limits,bind_eV:[.5,4],reverseScale:[0,100],barrierVO_eV:[1.2,2.4],
  vo2Scale:[0,4],vo2StarFraction:[0,1],iReturn:[0,1]};
function parse(raw){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Ожидается объект параметров кислородного отжига.");
 for(const key of Object.keys(raw))if(!["refinement","beta_cmGW"].includes(key)&&!Object.hasOwn(defaults,key))throw Error("Неизвестный параметр: "+key);
 if(Object.hasOwn(raw,"beta_cmGW")&&(!Number.isFinite(raw.beta_cmGW)||(raw.beta_cmGW<0&&raw.beta_cmGW!==-1)||raw.beta_cmGW>1e5))
   throw RangeError("beta_cmGW ∈ {−1} или [0 … 100000]");
 if(Object.hasOwn(raw,"refinement")&&(!Number.isInteger(raw.refinement)||raw.refinement<0||raw.refinement>4))
   throw RangeError("refinement ∈ [0 … 4]");
 const p={...defaults,...raw};
 X.parse(Object.fromEntries(Object.entries(p).filter(([k])=>Object.hasOwn(X.defaults,k))),1e7);
 F.create(p);
 for(const [k,[a,b]] of Object.entries(extra))if(!Number.isFinite(p[k])||p[k]<a||p[k]>b)
   throw RangeError(k+" ∈ ["+a+" … "+b+"]");
 return p;
}
function setup(raw){
 const parameters=parse(raw),c={...P.defaults,...parameters,mode:"pulse",side:"front",species:"VO",hMode:"none"};
 const g=G.mesh(c),ctx=P.context(c,g),initial=K.inventory(c,g);
 Object.assign(initial,{oldVO:g.initial.slice()});
 for(const name of ["newVO","oldVO2","newVO2","annihilated","O2i"])initial[name]=new Float64Array(g.x.length);
 return {parameters,c,g,ctx,initial};
}
function microscopic(c,reference){
 return S.create({n_cm3:reference.electrons_cm3,p_cm3:reference.holes_cm3,vo2Scale:c.vo2Scale,
   vo2StarFraction:c.vo2StarFraction,voN_cm2:c.sigmaN_cm2,voP_cm2:c.sigmaP_cm2});
}
function population(s,k){
 return {VO:s.parent[k],VO2:s.product[k],oldVO:s.oldVO[k],newVO:s.newVO[k],oldVO2:s.oldVO2[k],
   newVO2:s.newVO2[k],O:s.oxygen[k],created:s.created[k],annihilated:s.annihilated[k],O2i:s.O2i[k]};
}
function micro(calc,g,s){
 const i=g.index;
 return calc({initial:g.initial[i],vo:s.parent[i],vo2:s.product[i],extraNeutral:s.O2i[i]});
}
const ppm=(a,b)=>1e6*(a-b)/b;
function flags(c,h,u,r,check,m){
 const list=["FIXED_CHANNEL","OXYGEN_CAPTURE_LIMIT","VO2_CORE_ASSUMED"];
 if(h){
   list.push("BARE_SILICON","CYCLE_AVERAGE","HOT_KINETICS_UNCALIBRATED");
   if(h.peak>573.15)list.push("HOT_EXTRAPOLATION");
   if(u.pulseHazard>.05)list.push("FAST_PER_PULSE");
   if(h.check.drude_rad>.3||h.check.peakPairs_cm3>1e19)list.push("STRONG_EXCITATION");
   if(h.check.edgeFraction>.01||h.check.maxPhaseStep>.2)list.push("REFINE_FIELD");
   if(h.check.residualTemperature_K>1)list.push("COOLING_LIMIT");
   if(h.fpCapped)list.push("YIELD_CAPPED");
   if(["photo","both"].includes(m.state)&&c.yieldPair)list.push("PHOTO_YIELD_ASSUMED");
   if(["thermal","both"].includes(m.state)&&c.fpAttempt_s1)list.push("FP_BARRIER_ASSUMED");
 }
 if(check.maxSupply>.01)list.push("FINITE_OXYGEN");
 if(c.vo2StarFraction)list.push("STAR_FRACTION_ASSUMED");
 if(c.refinement){
   list.push("CLUSTER_LOCAL_POTENTIAL","FIXED_INJECTION_300K");
   if(c.iReturn)list.push("NO_DIMER_CROSS_SECTION");
 }
 if(r.waveExtrapolated)list.push("WAVE_LOOKUP_LIMIT");
 if(m.neutrality>1e-4||m.lookupError>1e-4)list.push("REFINE_LOOKUP");
 if(m.maxField_Vcm>1e4)list.push("HIGH_FIELD");
 return list.join("|");
}
function simulate(raw,options={}){
 const {parameters,c,g,ctx,initial}=setup(raw),i=g.index;
 const h=A.heat(c,options.heat),bath=A.prepare(c,g,null),hot=h?A.prepare(c,g,h):bath;
 const thermal=h?.thermal??[0,c.seconds*1e9].map(time_ns=>({time_ns,axis_K:c.bath_K,surface_K:c.bath_K,mean_K:c.bath_K}));
 const before=P.solve(ctx,initial,"before"),calc=microscopic(c,before.m);
 const metrics=[],checks={},states={};
 const depth=Array.from(g.x,(x_um,k)=>{
   let thermalFP=0,photoFP=0;
   for(let j=0;j<hot.rings;j++){
     thermalFP+=hot.weight[j]*hot.thermal[j*hot.n+k];photoFP+=hot.weight[j]*hot.photo[j*hot.n+k];
   }
   return {x_um,dx_um:g.dx[k],initial_cm3:g.initial[k],Tmax_K:hot.Tmax[k],thermalFP,photoFP};
 });
 for(const state of branches){
   const cold=state==="before"||state==="dark",u=cold?bath:hot;
   const {s,check}=state==="before"?{s:initial,check:{}}:A.integrate(c,g,u,state,options.kinetics);
   const a=states[state]=state==="before"?before:P.solve(ctx,s,state,before);
   const m=a.m,r=micro(calc,g,s),local=X.locality(c,g,s);
   const T=state==="before"?300:c.bath_K;
   const row={...m,Nt_cm3:s.parent[i]+c.vo2StarFraction*s.product[i],delta_mV:1000*(m.Vce_V-before.m.Vce_V),
     ppmN:ppm(m.muFixedN,before.m.muFixedN),ppmP:ppm(m.muFixedP,before.m.muFixedP),
     ...local,...X.layer(c,g,a,before),...population(s,i),...r,
     Tmax_K:cold?T:h?.peak??T,surface_K:cold?T:Math.max(...thermal.map(t=>t.surface_K)),
     target_K:cold?T:h?.axisPeak??T,flags:flags(c,cold?null:h,u,r,check,m)};
   if(c.refinement)Object.assign(row,require("./mobility44.js").evaluate(c,g.initial[i],row));
   metrics.push(row);checks[state]=check;
   for(let k=0;k<depth.length;k++){
     const d=depth[k],v=population(s,k);
     for(const [key,value] of Object.entries(v))d[state+key]=value;
     d[state+"Removed"]=d.initial_cm3-v.VO-c.vo2StarFraction*v.VO2;
     d[state+"Nppm"]=d[state+"Pppm"]=null;
   }
   for(let j=0;j<a.cells.length;j++){
     const d=depth[a.b.indices[j]],v=a.cells[j],b=before.cells[j];
     d[state+"Nppm"]=ppm(v.muFixedN,b.muFixedN);d[state+"Pppm"]=ppm(v.muFixedP,b.muFixedP);
   }
 }
 const js=new Set([0,c.current_Acm2]);
 for(let j=1;j<=40;j++)js.add(Math.min(300,.99999*ctx.cap.sat)*j/40);
 const iv=Array.from(js).sort((a,b)=>a-b).map(J_Acm2=>{
   const row={J_Acm2};
   for(const state of branches)row[state+"_V"]=states[state].voltage(J_Acm2);
   return row;
 });
 const summary={parameters,metrics,checks,laser:h?.check??null,peak_K:h?.peak??c.bath_K,
   laserPeak_um:h?h.g.x[h.peakZ??0]*1e6:-1,maxSinglePulseHazard:hot.pulseHazard,
   captureLength_um:1e4*Math.sqrt(1/(K.cap*c.oxygen_cm3)),thermalFP:depth[i].thermalFP,photoFP:depth[i].photoFP};
 return {summary,tables:{metrics,depth,thermal,iv}};
}
module.exports={defaults,branches,parse,setup,simulate,microscopic,micro,population};
