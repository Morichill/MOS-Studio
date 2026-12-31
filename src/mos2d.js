"use strict";
// Reproducible, browser-free nMOS experiment. No global preset mutation.
const J=require("./junction.js"),D=require("./drift.js"),I=require("./illumination.js");
const T=require("./transient.js"),A=require("./aging.js");
const P=require("./complementary.js");
function settings(raw={}){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid MOS experiment");
 if(raw.device?.channel==="p")return P.physical(settings(P.dual(raw)));
 for(const k of Object.keys(raw))if(!["device","light","time","aging","mode","heat"].includes(k))throw Error("Unknown experiment."+k);
 const {mode=raw.aging===undefined?"pulse":"all"}=raw;
 if(!["optics","pulse","sweep","all"].includes(mode))throw Error("Invalid experiment.mode");
 if(raw.aging!==undefined&&mode!=="sweep"&&mode!=="all")throw Error("Aging requires sweep or all");
 const device=J.settings(raw.device),light=I.settings(raw.light),time=T.settings(raw.time);
 const p={mode,device,light,time};
 if(time.shotSeed&&mode!=="pulse")throw Error("A sampled pulse requires mode pulse");
 if(raw.heat!==undefined){
   if(mode!=="pulse"&&mode!=="all")throw Error("Heat requires pulse or all");
   p.heat=require("./mosheat.js").settings(raw.heat);
 }
 if(mode==="sweep"||mode==="all")p.aging=A.settings(raw.aging);
 if(p.aging?.testPulse&&mode!=="all")throw Error("A second sensitivity measurement requires mode all");
 return p;
}
function diagnose(config,opt,r,aging){
 const notes=[],p=config.device,l=config.light;
 if(opt.NA>1)notes.push("FOCUS_REQUIRES_IMMERSION");
 if(opt.NA>opt.n)notes.push("FOCUS_OUTSIDE_PROPAGATING_CONE");
 if(opt.local_cm3>1e18||opt.boundTPA>.05||opt.phaseEstimate>.1||opt.adiabatic_K>10)
   notes.push("CHECK_STRONG_FIELD");
 if(opt.born>0&&opt.born<100)notes.push("SMALL_PAIR_COUNT");
 if(p.donors_cm3>3e18)notes.push("CHECK_DEGENERACY");
 if(p.gate_nm<100)notes.push("CHECK_NONLOCAL_TRANSPORT");
 if(l.side==="back"&&l.handle_um>0&&opt.alpha>1)notes.push("PASSIVE_HANDLE");
 if(l.second)notes.push("INTENSITY_SUM");
 if(r){
   if(r.shot)notes.push("SINGLE_REALIZATION");
   if(r.fca&&Math.max(r.fca.maxOpticalDepth,r.fca.share)>.05)notes.push("CHECK_FCA_DEPLETION");
   if(r.thermal&&r.thermal.maxError_fJ>Math.max(1e-10,1e-7*r.thermal.injected_fJ))notes.push("CHECK_HEAT_BALANCE");
   if(Object.values(r.ports).some(v=>Math.abs(v.last_mA)>Math.max(1e-10,.01*Math.abs(v.peak_mA))))notes.push("TAIL_OPEN");
   if(Object.values(r.ports).some(v=>Math.abs(v.readLast_mA)>Math.max(1e-10,.01*Math.abs(v.readPeak_mA))))notes.push("MONITOR_OPEN");
   if(r.circuit.error_mA>1e-8||r.balance.kcl_mA>1e-8||r.balance.gauss_fC>1e-7||
      Math.max(...["nError","pError","trapError","generationError"].map(k=>Math.abs(r.balance[k])))>Math.max(1e-4,1e-6*opt.born))
     notes.push("CHECK_BALANCE");
 }
 if(aging){
   if(aging.shift_mV===null)notes.push("THRESHOLD_OUTSIDE_SWEEP");
   if(aging.volCount||aging.itCount||aging.oxideSheet_cm2)notes.push("SCENARIO_ONLY");
   if(config.aging.pulses>1&&(6*Math.max(l.fwhm_ps,l.second?.fwhm_ps??0)+(l.second?Math.abs(l.delay_ps):0))*1e-12*config.aging.rate_Hz>1)
     notes.push("OVERLAPPING_EXPOSURES");
 }
 return notes;
}
function simulate(raw){
 if(raw?.device?.channel==="p")return P.convert(simulate(P.dual(raw)));
 const config=settings(raw),{device:p,light:l,time:t,aging:a,mode}=config;
 const g=J.makeGrid(p),opt=I.illuminate(p,g,l,!!config.heat?.fca);
 const report={optics:opt.report,mesh:{nx:g.nx,nz:g.nz,thickness_nm:g.thickness,
   minDx_nm:Math.min(...g.dx),minDz_nm:Math.min(...g.dz)}};
 const result={config,report,trace:[],fields:[],transfer:[],output:[]};
 if(mode!=="optics"){
   const d=D.make(p,g),dc=d.dc();
   report.dc={current_mA:dc.current,charge_fC:dc.charge_fC,sheet_cm2:dc.sheet_cm2,mobility:dc.mu,
     surface_V:dc.surface_V,kcl_mA:dc.kcl_mA,gauss_fC:dc.gauss_fC};
   if(mode!=="sweep"){
     const pulse=T.trace(p,g,l,t,opt,d,dc,config.heat);
     result.trace=pulse.rows;result.fields=pulse.fields;
     report.transient=pulse.report;
   }else if(t.detail==="full"){
     result.fields=d.profile(dc).map((a,i)=>({...a,generated_cm3:opt.pairs[i]*1e18,dose_J_cm3:opt.dose[i]}));
   }
   if(a){
     const aged=A.sweep(p,g,a,opt,d,dc,result.fields);
     report.aging=aged.report;report.afterStats=aged.afterStats;
     if(a.testPulse){
       const post=T.trace(p,g,l,t,opt,aged.damaged,aged.after,config.heat);
       result.post=post.rows;
       report.post=post.report;
       report.afterStats=aged.damaged.stats();
     }
     if(t.detail!=="summary"){result.transfer=aged.transfer;result.output=aged.output}
   }
   report.solver=d.stats();
 }
 report.flags=diagnose(config,opt.report,report.transient,report.aging);
 if(report.post)report.postFlags=diagnose(config,opt.report,report.post,report.aging);
 return result;
}
function metrics({config,report}){
 const {device:p,light:l,time:t}=config;
 const {optics:o,transient:r,dc,aging:a,flags}=report;
 const port=r?.ports.D,source=r?.ports.S;
 return {pChannel:+(p.channel==="p"),soi:+(p.stack==="soi"),floating:+(p.body==="floating"),gate_V:p.gate_V,drain_V:p.drain_V,
   lambda_nm:l.lambda_nm,energy_pJ:l.energy_pJ,fwhm_ps:l.fwhm_ps,second_pJ:l.second?.energy_pJ??0,delay_ps:l.delay_ps,
   offset_um:l.offset_um,width_um:p.width_um,born:r?.shot?.born??o.born*t.cycles,opa:r?.shot?.opa??o.opa*t.cycles,
   tpa:r?.shot?.tpa??o.tpa*t.cycles,mixed:r?.shot?.mixed??o.mixed*t.cycles,
   charge_fC:r?.shot?r.shot.born*1.602176634e-4:o.charge_fC*t.cycles,dose_J_cm3:o.peakDose_J_cm3,local_cm3:o.local_cm3,z_nm:o.peakZ_nm,
   dc_mA:dc?.current_mA[1],peak_mA:port?.peak_mA,peak_ps:port?.peak_ps,read_mA:port?.readPeak_mA,
   QD_fC:port?.Q_fC,QS_fC:source?.Q_fC,readS_mA:source?.readPeak_mA,final_mA:port?.last_mA,
   source_mA:source?.peak_mA,gain:port?.gain,excessH:r?.finalH,body_mV:r?.maxSurface_mV,
   bandwidth_GHz:t.bandwidth_GHz,tail_ps:t.tail_ps,load_mV:r?.circuit?.peak_mV??0,
   shift_mV:a?.shift_mV,threshold_V:a?.before.threshold_V,post_V:a?.after.threshold_V,
   beforeMu:dc?.mobility,afterMu:a?.afterMu,open:+flags.includes("TAIL_OPEN"),
   strong:+flags.includes("CHECK_STRONG_FIELD"),conditional:+flags.includes("SCENARIO_ONLY")};
}
module.exports={settings,simulate,metrics,diagnose};
