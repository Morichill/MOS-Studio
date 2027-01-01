"use strict";
// Paired cooled-device experiment. All coordinates refer to the emitter side.
const L=require("./physics.js"),P=require("./plasma.js"),D=require("./device.js");
const K=require("./anneal41.js"),H=require("./heating41.js"),T=require("./traps41.js");
const {create}=require("./transport41.js"),{tail}=require("./igbt.js");
const defaults=Object.freeze({
  "mode": "bath",
  "species": "VO",
  "center_um": 8,
  "sigma_um": 5,
  "density_cm3": 200000000000000,
  "oxygen_cm3": 200000000000000000,
  "hydrogen_cm3": 0,
  "bath_K": 573.15,
  "seconds": 1800,
  "wavelength_nm": 1550,
  "energy_nJ": 1.5,
  "width_ps": 0.2,
  "waist_um": 1.4,
  "focus_um": 8,
  "side": "front",
  "pulses": 1,
  "radius_um": 3,
  "sigmaN_cm2": 2e-16,
  "sigmaP_cm2": 1.5e-14,
  "current_Acm2": 100,
  "gate_V": 15,
  "tau_ns": 1000,
  "quality": 2,
  "yieldPair": 0,
  "alphaMode": "cold",
  "fca_cm2": 0
});
const ranges={
 center_um:[1,315],sigma_um:[.05,60],density_cm3:[0,1e16],oxygen_cm3:[1e15,1e18],
 hydrogen_cm3:[0,1e18],bath_K:[300,1600],seconds:[1e-6,1e6],wavelength_nm:[400,1600],
 energy_nJ:[0,1e5],width_ps:[.2,1e4],waist_um:[.5,60],focus_um:[0,351],pulses:[1,1e6],
 radius_um:[.5,60],sigmaN_cm2:[0,1e-12],sigmaP_cm2:[0,1e-12],current_Acm2:[1,300],
 gate_V:[8,20],tau_ns:[300,1e4],quality:[1,3],yieldPair:[0,1],fca_cm2:[0,1e-15]
};
const channel={mu:400,Vt:5,T:300};
function parameters(c){
 return {...L.preset("power"),tau:c.tau_ns,jTest:c.current_Acm2,vg:c.gate_V,quality:c.quality,damage:"off",sigma:0};
}
function parse(raw){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Ожидается объект параметров отжига.");
 for(const key of Object.keys(raw))if(!Object.hasOwn(defaults,key))throw Error("Неизвестный параметр отжига: "+key);
 const c={...defaults,...raw};
 if(!["bath","pulse"].includes(c.mode)||!["VO","V2"].includes(c.species)||!["front","back"].includes(c.side))
   throw Error("Проверьте mode, species и side.");
 if(c.species==="V2"){
   for(const k of ["sigmaN_cm2","sigmaP_cm2"])if(!Object.hasOwn(raw,k))c[k]=1e-15;
 }
 for(const [key,[a,b]] of Object.entries(ranges)){
   const v=c[key];
   if(!Number.isFinite(v)||v<a||v>b||(["quality","pulses"].includes(key)&&!Number.isInteger(v)))
     throw Error(key+" ∈ ["+a+" … "+b+"]");
 }
 if(c.hydrogen_cm3&&(c.species!=="VO"||c.mode!=="bath"))throw Error("Водород доступен только при изотермическом отжиге VO.");
 if(c.yieldPair&&c.mode!=="pulse")throw Error("Создание центров на пару доступно только для импульсов.");
 if(!["cold","thermal"].includes(c.alphaMode))throw Error("Проверьте alphaMode.");
 if(c.mode!=="pulse"&&(c.fca_cm2||c.alphaMode!=="cold"))throw Error("Оптика доступна только в импульсном режиме.");
 if(c.alphaMode==="thermal"&&(c.wavelength_nm<460||c.wavelength_nm>1064))
   throw Error("Температурная оптика доступна при λ от 460 до 1064 нм.");
 const sat=D.igbtCap(parameters(c),channel,c.gate_V).sat;
 if(c.current_Acm2>sat)throw Error("Ток выше предела канала ("+sat.toPrecision(4)+" А/см²). Повысьте Uзэ или уменьшите J.");
 return c;
}
function context(c,g=K.grid(c),tab=create()){
 const p=parameters(c);
 const grid={x:g.x.map(v=>v*1e-6),dz:g.dx.map(v=>v*1e-6),nz:g.x.length};
 const cap=D.igbtCap(p,channel,c.gate_V);
 return {c,g,tab,p,grid,cap};
}
function solve(ctx,s,state,reference,options={}){
 const {c,g,tab,p,grid,cap}=ctx,J=p.jTest;
 const b=P.base(p,grid,L.vec(grid.nz),false,{material:host=>T.make(c,s,tab,host,options)});
 const point=b.at(J),a=b.material;
 const j=b.indices.reduce((u,k,i)=>Math.abs(g.x[k]-c.center_um)<Math.abs(g.x[b.indices[u]]-c.center_um)?i:u,0);
 const peak=b.indices[j];
 let en=0,hp=0,mn=0,mp=0,neutrality=0,lookupError=0;
 const cells=b.indices.map((k,i)=>{
   const n=a.ne[i],h=a.ph[i],e=n*b.dx[i],r=h*b.dx[i];
   en+=e;hp+=r;mn+=e*b.mn[i];mp+=r*b.mp[i];
   const t=a.inspect(i,n,h),ref=reference?.cells[i];
   const fixed=ref?a.inspect(i,ref.n,ref.h):t;
   neutrality=Math.max(neutrality,Math.abs(n-h-b.don[i]-t.charge)/(n+h+b.don[i]));
   lookupError=Math.max(lookupError,Math.abs(t.muN/b.mn[i]-1),Math.abs(t.muP/b.mp[i]-1));
   return {n,h,muN:b.mn[i],muP:b.mp[i],z2:t.z2,charge:t.charge,muFixedN:fixed.muN,muFixedP:fixed.muP,
     tau_ns:1e9*point.x[i]/a.reco[i],n0:a.eqN[i],p0:a.eqP[i]};
 });
 const at=cells[j];
 const voltage=J0=>D.voltage(p,{...channel,bulk:{drop:()=>J0===J?point.v:b.at(J0).v}},p.vg,J0);
 const m={state,Vce_V:voltage(J),Q_uCcm2:point.Q*1e6,muN:at.muN,muP:at.muP,muBaseN:mn/en,muBaseP:mp/hp,
   base_V:point.v,channel_V:2*J/cap.gm/(cap.u+Math.sqrt(Math.max(0,cap.u**2-2*J/cap.gm))),muChannel:channel.mu,
   Nt_cm3:K.active(s,peak,c),charged_cm3:at.z2*T.scale,tauLocal_ns:at.tau_ns,x_um:g.x[peak],
   electrons_cm3:at.n*T.scale,holes_cm3:at.h*T.scale,netCharge_cm3:at.charge*T.scale,
   muFixedN:at.muFixedN,muFixedP:at.muFixedP,eqN_cm3:at.n0*T.scale,eqP_cm3:at.p0*T.scale,
   drift_V:point.vd,stop_V:point.vf,maxField_Vcm:point.maxField,
   balance:Math.abs(point.inj-point.front-point.loss)/point.inj,residual:point.err,neutrality,lookupError};
 return {b,point,cells,m,j,voltage};
}
function treatment(c,g,settings={}){
 const r=c.mode==="bath"?K.bath(c,g,settings):H.apply(c,g,settings.heat??H.pulse(c,settings));
 const {vacancyError,oxygenError,hydrogenError}=r.check;
 if(!(Math.max(vacancyError,oxygenError,hydrogenError)<1e-5))throw Error("Нарушен баланс центров. Проверьте температуру, время и сетку.");
 return r;
}
function flags(c,r,metrics,micro){
 const a=["PROFILE_INPUT","FROZEN_CHANNEL","QUASISTATIC_TRAPS"];
 if(c.species==="V2")a.push("V2O_ACTIVE","ASSUMED_CAPTURE");
 if(c.hydrogen_cm3)a.push("HYDROGEN","VOH_ACTIVE");
 if(c.yieldPair)a.push("UNCALIBRATED_YIELD");
 if(c.mode==="pulse"){
   a.push("COOL_BETWEEN_SHOTS","BARE_SILICON");
   a.push(c.alphaMode==="thermal"?"THERMAL_OPTICS":"COLD_OPTICS");
   if(c.fca_cm2)a.push("FCA");
   if(c.alphaMode==="thermal"&&r.peak>473)a.push("OPTICAL_EXTRAPOLATION");
   if(r.check.peakPairs_cm3>1e19||Math.abs(r.check.drude_rad)>.3||Math.abs(r.check.kerr_rad)>.3)a.push("STRONG_EXCITATION");
   if(r.check.migration_um>.1*c.sigma_um)a.push("MIGRATION_LIMIT");
 }
 if(r.peak>(c.species==="VO"?573.15:558.15)+1e-6)a.push("HOT_EXTRAPOLATION");
 if(!c.sigmaN_cm2&&!c.sigmaP_cm2)a.push("ELECTRICALLY_DISABLED");
 if(metrics.some(m=>m.maxField_Vcm>1e4))a.push("HIGH_FIELD");
 if(metrics.some(m=>m.neutrality>1e-4||m.lookupError>1e-4))a.push("REFINE_LOOKUP");
 if(metrics.some(m=>m.eqP_cm3>m.eqN_cm3))a.push("INVERSION");
 if(micro.debyePopulation<10)a.push("DILUTE_LIMIT");
 if(micro.bornN>1||micro.bornHH>1)a.push("BORN_LIMIT");
 if(micro.degenerate)a.push("DEGENERATE");
 return a;
}
const pct=(b,a)=>100*(b-a)/a;
function changes(after,before){
 return {deltaN_pct:pct(after.muN,before.muN),deltaP_pct:pct(after.muP,before.muP),
   deltaFixedN_pct:pct(after.muFixedN,before.muFixedN),deltaFixedP_pct:pct(after.muFixedP,before.muFixedP)};
}
function simulate(raw,settings={}){
 const c=parse(raw),ctx=context(c),{g,tab}=ctx;
 const r=treatment(c,g,settings),s=r.s;
 const empty=K.inventory(c,g);empty.parent.fill(0);
 const clean=solve(ctx,empty,"clean"),before=solve(ctx,K.inventory(c,g),"before"),after=solve(ctx,s,"after",before);
 const states=[clean,before,after];
 const metrics=states.map(a=>a.m),mid=before.m;
 const micro=tab.diagnostics(mid.electrons_cm3,mid.holes_cm3);
 const warnings=flags(c,r,metrics,micro);
 const depth=before.b.indices.map((k,i)=>{
   const a=clean.cells[i],b=before.cells[i],v=after.cells[i];
   const {time_s,pulse,...chem}=K.sample(c,{index:k},s,0);
   return {x_um:g.x[k],initial_cm3:g.initial[k],...chem,Tmax_K:r.Tmax[k],
     cleanN:a.muN,beforeN:b.muN,afterN:v.muN,cleanP:a.muP,beforeP:b.muP,afterP:v.muP,
     cleanHoles:a.h*T.scale,beforeHoles:b.h*T.scale,afterHoles:v.h*T.scale,
     ...changes(v,b),dx_um:g.dx[k],beforeElectrons:b.n*T.scale,afterElectrons:v.n*T.scale,
     beforeZ2_cm3:b.z2*T.scale,afterZ2_cm3:v.z2*T.scale,beforeTau_ns:b.tau_ns,afterTau_ns:v.tau_ns};
 });
 const x=depth[before.j],diagnostics=[{Tmax_K:r.peak,target_K:r.axisPeak,converted_pct:x.converted_pct,
   delta_mV:1e3*(after.m.Vce_V-mid.Vce_V),...changes(after.m,mid),flags:warnings.join("|")}];
 const stop=Math.min(300,.99999*ctx.cap.sat);
 const currents=new Set([0,c.current_Acm2]);
 for(let i=1;i<=60;i++)currents.add(stop*i/60);
 const iv=[...currents].sort((a,b)=>a-b).map(J_Acm2=>({J_Acm2,clean_V:clean.voltage(J_Acm2),
   before_V:before.voltage(J_Acm2),after_V:after.voltage(J_Acm2)}));
 const tables={metrics,depth,thermal:r.thermal,kinetics:r.kinetics,iv,tail:tail(states,c.quality),diagnostics};
 const summary={parameters:c,flags:warnings,diagnostics:diagnostics[0],metrics,check:r.check,micro};
 return {summary,tables};
}
module.exports={defaults,parse,parameters,context,treatment,solve,simulate,changes};
