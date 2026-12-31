"use strict";
// Paired estimates on a common time window. The equivalence checks are
// numerical diagnostics, not a population test of the device model.
const {get,save,stats,mean,combined,reference,early}=require("./stat38.cjs");
const {dopants,works}=require("./cases38.cjs");
const {inventory}=require("./body38.cjs"),P=require("../src/pic.js");
const read=require("./study-table.cjs");
const group=(key,n=4)=>Array.from({length:n},(_,i)=>get(key+"_s"+i));
function steps(compare,extra=false){
 const rows=[];
 for(const vg of [0,1]){
   const tag="_v"+vg;
   const standard=group("t_rf"+vg*10+"d6");
   for(const [integrator,keys] of [
      ["explicit",["c_step4"+tag,null,"c_step1"+tag,...(extra?["r_half"+tag,"r_quarter"+tag]:[])]],
      ["split",["k_s4"+tag,"k_s2"+tag,"k_s1"+tag,"k_s05"+tag]],
      ["joint",["c_joint"+tag,...(extra?["r_together"+tag]:[])]]]){
     let last;
     for(const name of keys){
       const cohort=name?group(name):standard;
       const cfg=cohort[0].config;
       const change=compare(last??cohort,cohort);
       const direct=compare(standard,cohort);
       const {peakDelta:p,peakHalfDelta:px,chargeDelta:q,chargeHalfDelta:qx}=change;
       const worst=Math.max(Math.abs(p)+px,Math.abs(q)+qx);
       rows.push({gate_V:vg,integrator,dt_fs:cfg.emc.dt_fs,n:cohort.length,
         nx:cfg.device.nx+2*cfg.device.access,nz:cfg.device.nz,weight:cfg.emc.weight,
         previous_fs:last?.[0].config.emc.dt_fs??null,...change,
         fromReferencePeak:direct.peakDelta,fromReferenceCharge:direct.chargeDelta,
         maxPct:last?worst:null,equivalent5:last?+(worst<5):null});
       last=cohort;
     }
   }
 }
 save(extra?"steps-extra":"steps",rows);
 return rows;
}
function sensitivity(){
 const final=read("teng-charge37").at(-1),rows=[],results=[];
 for(const d of dopants)for(const w of works){
   const design={acceptors_cm3:d*1e17,work_V:-w/100};
   const pair=[];
   for(const gate_V of [0,1]){
     const runs=group("d_"+d+"w"+w+"_v"+gate_V,2);
     const transfer=runs.map(run=>run.branches[0].summary);
     const {device:p}=runs[0].config,device=P.prepare(p);
     const geo=inventory(device.g,p,device.dc);
     const trace=combined(runs),point=trace.reduce((p,r)=>p.read_mA>r.read_mA?p:r);
     const obs=reference(gate_V,.6),lab=final["vg"+gate_V+"_pC"];
     const charge=stats(transfer.map(s=>s.finalRead_fC*.001));
     const peak=stats(runs.map(s=>early(s).peak));
     const x={...design,gate_V,drain_V:.6,n:runs.length,
        neutral_nm:geo.neutral,neutralMax:geo.peak,dc_mA:mean(runs.map(r=>r.summary.dc_mA)),
        pairs:runs[0].summary.pairs,at_ps:point.time_ps,closed:+(point.time_ps<19.7),
        peak_mA:point.read_mA,peakSD_mA:peak.sd,lab_mA:obs.observed_mA,
        read_pC:charge.avg,sd_pC:charge.sd,lab_pC:lab,
        errPeak:100*(point.read_mA/obs.observed_mA-1),errCharge:100*(charge.avg/lab-1),
        transferH:mean(transfer.map(b=>b.transferH)),finalH:mean(transfer.map(b=>b.finalH)),
        final_mA:mean(transfer.map(b=>b.finalRead_mA)),kcl_mA:Math.max(...transfer.map(b=>b.kcl_mA)),
        balance:Math.max(...transfer.map(b=>b.errorParticles)),gauss:Math.max(...transfer.map(b=>b.gauss_fC))};
     pair.push(x);rows.push(x);
   }
   const [off,on]=pair;
   const errors=pair.flatMap(r=>[r.errPeak,r.errCharge]).map(Math.abs);
   const maxPeak=Math.max(Math.abs(off.errPeak),Math.abs(on.errPeak));
   const maxCharge=Math.max(Math.abs(off.errCharge),Math.abs(on.errCharge));
   results.push({...design,off_nm:off.neutral_nm,on_nm:on.neutral_nm,
     off_mA:off.peak_mA,on_mA:on.peak_mA,off_pC:off.read_pC,on_pC:on.read_pC,
     meanPct:mean(errors),worstPct:Math.max(...errors),maxPeak,maxCharge});
 }
 for(const a of results){
   a.frontier=+!results.some(b=>b.maxPeak<=a.maxPeak&&b.maxCharge<=a.maxCharge&&
      (b.maxPeak<a.maxPeak||b.maxCharge<a.maxCharge));
 }
 save("scan",rows);save("frontier",results);
 return results;
}
function precision(compare){
 const samples={};
 const ids={reference:"t_rf10d6",step1:"c_step1_v1",fine:"c_fine_v1",joint:"c_joint_v1",
   s2:"k_s2_v1",s1:"k_s1_v1"};
 const rows=[];
 for(const [kind,id] of Object.entries(ids)){
   const extra=Array.from({length:8},(_,i)=>get("j_"+kind+"_s"+(4+i)));
   samples[kind]=[...group(id),...extra];
 }
 for(const [kind,base] of [["step1","reference"],["fine","reference"],["joint","reference"],
    ["s2","reference"],["s1","s2"],["s1","step1"]]){
   for(const n of [4,8,12]){
     const a=samples[base].slice(0,n),b=samples[kind].slice(0,n);
     const diff=compare(a,b);
     const worst=Math.max(Math.abs(diff.peakDelta)+diff.peakHalfDelta,Math.abs(diff.chargeDelta)+diff.chargeHalfDelta);
     rows.push({kind,base,n,...diff,worst,equivalent5:+(worst<5)});
   }
 }
 save("precision",rows);
 return rows;
}
function binary(){
 const rows=[],summary=[];
 for(const {id,vg,vd} of require("./cases37.cjs").biases){
   const ref=reference(vg,vd);
   const sample=(vg===0||vg===1)&&[.1,.6,1].includes(vd);
   const standard=combined(group("t_"+id,2)).filter(r=>r.time_ps<=20);
   const control=Math.max(...standard.map(r=>r.read_mA));
   for(const pairs of sample?["packets","electrons","mobile"]:["mobile"]){
     const runs=group("a_"+pairs+"_"+id,2),trace=combined(runs);
     const point=trace.reduce((p,r)=>p.read_mA>r.read_mA?p:r);
     const ledgers=runs.flatMap(r=>[r.background,...r.blocks]);
     const sum=k=>ledgers.reduce((s,b)=>s+(b[k]??0),0);
     const row={...ref,mode:pairs,n:2,control_mA:control,peak_mA:point.read_mA,
       error:100*(point.read_mA/ref.observed_mA-1),time_ps:point.time_ps,closed:+(point.time_ps<19.7),
       read_fC:trace.at(-1).read_fC,sd_mA:point.std_mA,dc_mA:mean(runs.map(r=>r.summary.dc_mA)),
       ee:sum("ee"),eh:sum("eh"),hh:sum("hh"),trials:sum("pairTrials"),
       pairError:Math.max(...ledgers.map(b=>b.pairError_eV??0)),
       dropped:sum("omittedWeight")/(sum("mobileWeight")||1),pairs:runs[0].summary.pairs};
     rows.push(row);
   }
 }
 const val=rows.filter(v=>!v.selected&&v.mode==="mobile");
 for(const k of ["peak_mA","control_mA"]){
   summary.push({key:k,...require("./stat38.cjs").score(val,k),open:val.filter(r=>!r.closed).length});
 }
 save("binary",rows);save("binary-score",summary);
 return rows;
}
module.exports={steps,sensitivity,precision,binary};
