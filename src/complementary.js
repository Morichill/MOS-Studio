"use strict";
// Exact charge conjugation of the nondegenerate transport model. A physical
// p-channel device has n-type body, p+ contacts and donor-like sites.
// The dual problem has positive drive, negative acceptors and exchanged
// material parameters. The optical and thermal problems are unchanged.
const J=require("./junction.js");
const defaults={...J.defaults,channel:"p",gate_V:-.55,drain_V:-.5,work_V:.72,
  donors_cm3:J.defaults.acceptors_cm3,acceptors_cm3:J.defaults.donors_cm3};
function opposite(r,keys){
 for(const k of keys)if(r[k]!=null){
   if(!Number.isFinite(r[k]))throw Error("Invalid signed parameter "+k);
   r[k]=-r[k]||0;
 }
}
function exchange(a,k,j){const v=a[k];a[k]=a[j];a[j]=v}
function flip(device){
 const p={...device};
 opposite(p,["gate_V","drain_V","body_V","back_V","level_eV","fixed_cm2","work_V"]);
 for(const [a,b] of [["acceptors_cm3","donors_cm3"],["sigma_n","sigma_p"],
   ["mobility_n","mobility_p"],["speed_n","speed_p"]])exchange(p,a,b);
 return p;
}
function invertAge(a){
 const b={...a};
 opposite(b,["vg0_V","vg1_V","vd1_V","oxideSheet_cm2"]);
 return b;
}
function dual(raw){
 const p={...defaults,...raw.device};
 if(p.stack==="bulk"&&!Object.hasOwn(raw.device,"body"))p.body="tied";
 delete p.channel;
 const cfg={...raw,device:flip(p)};
 if(raw.heat?.fca)cfg.heat={...raw.heat,fca:require("./intraband.js").invert(raw.heat.fca)};
 if(raw.aging!==undefined){
   if(!raw.aging||typeof raw.aging!=="object"||Array.isArray(raw.aging))throw Error("Invalid aging");
   cfg.aging=invertAge(raw.aging);
 }
 return cfg;
}
function physical(config){
 const cfg={...config,device:{...flip(config.device),channel:"p"}};
 if(config.heat?.fca)cfg.heat={...config.heat,fca:require("./intraband.js").invert(config.heat.fca)};
 if(cfg.aging)cfg.aging=invertAge(cfg.aging);
 return cfg;
}
function reflectTransient(r,rows){
 if(!r)return;
 if(r.fca){
   exchange(r.fca,"sigma_n_cm2","sigma_p_cm2");exchange(r.fca,"electron_fJ","hole_fJ");
 }
 for(const v of Object.values(r.ports))opposite(v,["dc_mA","peak_mA","last_mA","Q_fC","transport_fC",
   "displacement_fC","gain","readPeak_mA","readQ_fC","readLast_mA"]);
 opposite(r.circuit,["supply_V","peak_mV","supply_fC","final_mV"]);
 exchange(r,"maxExcessH","maxExcessN");exchange(r,"minExcessH","minExcessN");exchange(r,"finalH","finalN");
 for(const k of ["Out","Loss","Error"])exchange(r.balance,"n"+k,"p"+k);
 opposite(r.balance,["sumQ_fC"]);
 if(r.cycles)for(const v of r.cycles){
   opposite(v,["peak_mA","readPeak_mA","final_mA","QD_fC","total_fC"]);
   v.beforeN=v.beforeH;v.afterN=v.afterH;delete v.beforeH;delete v.afterH;
 }
 const keys=["surface_mV","bodySignal_mV","kcl_mA","gauss_fC","load_mV","supply_mA"];
 for(const k of "SDGB")keys.push("dI"+k+"_mA","read"+k+"_mA","Q"+k+"_fC","transport"+k+"_mA","disp"+k+"_mA");
 for(const row of rows){
   opposite(row,keys);exchange(row,"excess_e","excess_h");
   exchange(row,"nLoss","pLoss");exchange(row,"nOut","pOut");
 }
}
function convert(result){
 result.config=physical(result.config);
 const {dc,transient,post,aging}=result.report;
 if(dc){
   dc.current_mA=dc.current_mA.map(v=>-v);dc.charge_fC=dc.charge_fC.map(v=>-v);
   opposite(dc,["surface_V","kcl_mA","gauss_fC"]);
 }
 reflectTransient(transient,result.trace);
 reflectTransient(post,result.post);
 if(aging){
   opposite(aging,["shift_mV","before_mA","after_mA","criterion_mA","oxideSheet_cm2"]);
   for(const v of [aging.before,aging.after])opposite(v,["threshold_V","at_V","low_mA","high_mA"]);
   for(const v of [...result.transfer,...result.output])opposite(v,["gate_V","drain_V","before_mA","after_mA","delta_mA"]);
 }
 for(const v of result.fields){
   opposite(v,["potential_V","peakPhi_mV","doping_cm3"]);
   exchange(v,"n_cm3","p_cm3");
   if("peakDn_cm3" in v)exchange(v,"peakDn_cm3","peakDp_cm3");
   if("finalDn_cm3" in v)exchange(v,"finalDn_cm3","finalDp_cm3");
 }
 return result;
}
module.exports={dual,physical,convert};
