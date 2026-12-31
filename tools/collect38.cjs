"use strict";
const A=require("node:assert/strict");
const read=require("./study-table.cjs");
const {biases}=require("./cases37.cjs");
const {sets,checks,cut_ps,mechanisms,stricter}=require("./cases38.cjs");
const {save,get,stats,combined,score,early,reference,outcome,mean,sd}=require("./stat38.cjs");
const {sample,observation}=require("../src/scope.js");
const sequences=(id,n=4)=>Array.from({length:n},(_,i)=>get(id+"_s"+i));
function individual(names){
 const list=names.map(name=>{
   const d=get(name),{flags,...r}=d.summary,{device:p}=d.config;
   const ledgers=[...d.blocks,d.background];
   const sum=k=>ledgers.reduce((s,b)=>s+(b[k]??0),0);
   const w=d.summary.steps*d.summary.dt_fs>=20000&&d.config.emc.end_ps>=20?early(d):null;
   const c=d.config.emc;
   return {name,gate_V:p.gate_V,drain_V:p.drain_V,lambda_nm:d.config.light.lambda_nm,
     energy_pJ:d.config.light.energy_pJ,nx:p.nx+2*p.access,nz:p.nz,acceptors_cm3:p.acceptors_cm3,
     donors_cm3:p.donors_cm3,work_V:p.work_V,integrator:c.integrator,interactions:c.pairs,fieldMode:c.fieldMode,
     resistance_ohm:c.resistance_ohm,capacitance_fF:c.capacitance_fF,...r,
     peak20_mA:w?.peak??null,read20_fC:w?.charge??null,holes20:w?.holes??null,dark20_mA:w?.dark??null,
     max_eV:Math.max(...ledgers.map(b=>b.max_eV)),max_ps:d.trace.at(-1).end_ps,
     impurity:sum("impurity"),acoustic:sum("acoustic"),f:sum("f"),g:sum("g"),optical:sum("optical"),
     ee:sum("ee"),eh:sum("eh"),hh:sum("hh"),pairTrials:sum("pairTrials"),
     omittedWeight:sum("omittedWeight"),mobileWeight:sum("mobileWeight"),
     pairError_eV:Math.max(...ledgers.map(b=>b.pairError_eV??0)),
     upper:sum("upperTable"),flights:sum("flights"),flags:flags.join("|")};
 });
 return list;
}
function teng(n=4){
 const traces=[],rows=[],phases=[],individual=[];
 for(const {id,vg,vd} of biases){
   const runs=sequences("t_"+id,n),{trace,metrics}=outcome(runs);
   const ref=reference(vg,vd);
   const v0=reference(0,.6).observed_mA/.6,v1=reference(1,.6).observed_mA/.6;
   // Interpolate the effective photo-conductance between two anchor
   // points. This explicit null model has no Monte Carlo parameters.
   const linear_mA=vd*((1-vg)*v0+vg*v1);
   const pct=v=>100*(v/ref.observed_mA-1);
   rows.push({...ref,...metrics,linear_mA,rawPct:pct(metrics.raw_mA),fitPct:pct(metrics.fit_mA),
     ddPct:pct(ref.dd_mA),linearPct:pct(linear_mA),peakBias_mA:metrics.peakMean_mA-metrics.raw_mA});
   for(const r of trace)traces.push({gate_V:vg,drain_V:vd,...r});
   for(const run of runs){
     for(const {time_ps,read_mA,read_fC} of run.trace){
       individual.push({gate_V:vg,drain_V:vd,seed:run.summary.seed,time_ps,read_mA,read_fC});
     }
   }
   if(!ref.selected)continue;
   const lab=read("teng-current37").map(r=>({time_ps:r.time_ps,read_mA:r["vg"+vg+"_mA"]}));
   const sampled=observation(lab,{leading_ps:150,after_ps:1500,spacing_ps:10});
   const sim=a=>sample(trace,metrics.raw_ps+a);
   for(const r of lab.filter(r=>r.time_ps>=-100&&r.time_ps<=30)){
     const t=r.time_ps;
     phases.push({gate_V:vg,time_ps:t,observed_mA:r.read_mA,calculated_mA:sim(t),
       signalFit_mA:sampled.fit_mA,signalMax_mA:sampled.raw_mA,figure5_mA:ref.observed_mA,
       modelMax_mA:metrics.raw_mA,modelFit_mA:metrics.fit_mA});
   }
 }
 const val=rows.filter(v=>!v.selected),scores=[];
 for(const key of ["raw_mA","fit_mA","sampleMean_mA","dd_mA","dd_rc_mA","linear_mA"]){
   for(const v of ["all",0,.4,.6,1]){
     const group=val.filter(r=>v==="all"||r.gate_V===v);
     scores.push({key,subset:"gate"+v,...score(group,key)});
   }
   for(const v of [.1,.2,.4,.6,.8,1]){
     scores.push({key,subset:"drain"+v,...score(val.filter(r=>r.drain_V===v),key)});
   }
 }
 if(n===4){
   save("teng",rows);save("transients",traces);save("peaks",phases);save("scores",scores);save("seeds",individual);
 }
 return {rows,traces,phases,scores};
}
function borzdov(production=false,extended=false){
 const samples=production?(extended?8:6):4,prefix=production?"u_":"b_";
 const targets=read("icmne37"),previous=read("match-fine37"),decay=read("icmne-decay37");
 const rows=[],output=[],shapes=[];
 for(const goal of targets){
   const {lambda_nm,drain_V}=goal,items=sequences(prefix+lambda_nm+"v"+100*drain_V,samples);
   const trace=combined(items);
   const prior=previous.find(r=>r.lambda_nm===lambda_nm&&r.drain_V===drain_V&&r.kind==="rays");
   const dc=mean(items.map(r=>r.summary.dc_mA));
   // Absolute ICMNE time: the rectangular 1-ps exposure starts at 1 ps.
   // Fixed 0.5-ps averaging and peak search from 1 to 3 ps for all biases.
   const windows=[];
   for(let j=0;j+10<=trace.length;j++){
     const slice=trace.slice(j,j+10),t=1.5+mean(slice.map(r=>r.time_ps));
     if(t<0)continue;
     const signal=items.map(d=>mean(d.trace.slice(j,j+10).map(r=>r.deltaD_mA)));
     const r={lambda_nm,drain_V,time_ps:t,dc_mA:dc,delta_mA:mean(signal),sd_mA:sd(signal),
       fractional:mean(signal)/dc,deltaH:mean(slice.map(r=>r.deltaH)),
       deltaN:mean(slice.map(r=>r.deltaN)),body_mV:mean(slice.map(r=>r.body_mV))};
     windows.push(r);output.push(r);
   }
   const peak=windows.filter(v=>v.time_ps>=1&&v.time_ps<=3).reduce((a,b)=>a.delta_mA>b.delta_mA?a:b);
   const direct=mean(items.map(r=>r.summary.drainPeak_mA));
   const fixed=windows.find(v=>Math.abs(v.time_ps-2)<1e-8);
   // The centre of the averaging window is fixed at pulse switch-off,
   // independently of the noise and of the published time of maximum.
   const atTwo=items.map(d=>mean(d.trace.filter(v=>v.time_ps>.25&&v.time_ps<.75).map(v=>v.deltaD_mA))/d.summary.dc_mA);
   const fixedStats=stats(atTwo);
   rows.push({lambda_nm,drain_V,selected:prior.training,observed:goal.fractional,dd:prior.fractional,
     emc:peak.fractional,emcHalf:peak.sd_mA*require("../src/replicas.js").critical[samples]/Math.sqrt(items.length)/dc,
     dc_mA:dc,pairs:items[0].summary.pairs,peak_ps:peak.time_ps,paper_ps:goal.peak_ps,
     unwindowed:direct/dc,deltaH:peak.deltaH,deltaN:peak.deltaN,
     error:100*(peak.fractional/goal.fractional-1),n:samples,weight:items[0].config.emc.weight,
     fixed:fixed.fractional,fixedMean:fixedStats.avg,fixedHalf:fixedStats.half});
   for(const obs of decay.filter(r=>r.lambda_nm===lambda_nm&&r.drain_V===drain_V)){
     const best=windows.find(r=>Math.abs(r.time_ps-obs.t_ps)<1e-7);
     if(!best)continue;
     shapes.push({lambda_nm,drain_V,time_ps:obs.t_ps,observed:obs.fractional,emc:best.fractional,
       deltaH:best.deltaH,signalSD:best.sd_mA/dc});
   }
 }
 if(extended){save("extra",rows);save("extra-trace",output)}
 else if(production){save("weak",rows);save("weak-trace",output)}
 else{save("borzdov",rows);save("gate",output);save("decay",shapes)}
 return {rows,output,shapes};
}
function compareWindow(base,cohort){
 const calc=d=>early(d,20);
 const a=base.map(calc),b=cohort.map(calc),result={};
 for(const k of ["peak","charge","dark","holes"]){
   const m=mean(a.map(v=>v[k]));
   const s=stats(b.map(v=>v[k]));
   const diff=stats(b.map((v,i)=>v[k]-a[i][k]));
   const percent=100*diff.avg/m,half=100*diff.half/Math.abs(m);
   Object.assign(result,{[k]:s.avg,[k+"Half"]:s.half,[k+"Delta"]:percent,[k+"HalfDelta"]:half});
 }
 return result;
}
function convergence(extra=false){
 const rows=[];
 for(const vg of [0,1]){
   const base=sequences("t_rf"+vg*10+"d6");
   const list=extra?Object.keys(stricter):["reference",...Object.keys(checks)];
   for(const kind of list){
     const cohort=kind==="reference"?base:sequences((extra?"r_":"c_")+kind+"_v"+vg);
     const {device:p,emc:c,groups}=cohort[0].config;
     const outcome=compareWindow(base,cohort);
     const {peakDelta,peakHalfDelta,chargeDelta,chargeHalfDelta}=outcome;
     rows.push({gate_V:vg,kind,n:base.length,nx:p.nx+2*p.access,nz:p.nz,dt_fs:c.dt_fs,weight:c.weight,
       groups,relax_ps:c.relax_ps,...outcome,
       equivalent5:+(Math.abs(peakDelta)+peakHalfDelta<5&&Math.abs(chargeDelta)+chargeHalfDelta<5)});
   }
 }
 save(extra?"refine":"convergence",rows);
 return rows;
}
function tails(){
 const rows=[],profiles=[],signals=[];
 const charge=read("teng-charge37"),current=read("teng-current37");
 const raw=read("teng-charge37").at(-1);
 for(const geom of ["base","pd"])for(const vg of [0,1]){
   const cohort=sequences("h_"+geom+"_v"+vg,2);
   const average=combined(cohort);
   const trace=average.map(r=>({time_ps:r.time_ps,read_mA:r.read_mA}));
   const direct75=sample(trace,75);
   for(let j=0;j<cut_ps.length;j++){
     const cut=cut_ps[j],curves=cohort.map(d=>d.branches[j]),summary=curves.map(d=>d.summary);
     const last=stats(summary.map(s=>s.finalRead_fC));
     const overlap=curves.map(b=>cut<75?sample(b.rows,75):null);
     const lab=raw["vg"+vg+"_pC"];
     rows.push({geom,gate_V:vg,cut_ps:cut,n:cohort.length,read_pC:last.avg/1e3,sd_pC:last.sd/1e3,
       observed_pC:lab,difference:100*(last.avg/1e3/lab-1),I75_mA:direct75,continued75_mA:cut<75?mean(overlap):null,
       final_mA:mean(summary.map(s=>s.finalRead_mA)),deltaH:mean(summary.map(s=>s.finalH)),
       initialH:mean(summary.map(s=>s.transferH)),maxError:Math.max(...summary.map(s=>s.errorParticles)),
       kcl_mA:Math.max(...summary.map(s=>s.kcl_mA)),gauss_fC:Math.max(...summary.map(s=>s.gauss_fC))});
     const qseries=[];
     for(const r of average.filter(r=>r.end_ps<=cut)){
       profiles.push({geom,gate_V:vg,cut_ps:cut,mc:1,time_ps:r.time_ps,read_mA:r.read_mA,end_ps:r.end_ps,read_fC:r.read_fC});
       qseries.push({time_ps:r.end_ps,read_mA:r.read_fC*.001});
     }
     for(const [i,r] of curves[0].rows.entries()){
       A.equal(r.time_ps,curves[1].rows[i].time_ps);
       const read_fC=mean(curves.map(c=>c.rows[i].read_fC));
       profiles.push({geom,gate_V:vg,cut_ps:cut,mc:0,time_ps:r.time_ps,
         read_mA:mean(curves.map(c=>c.rows[i].read_mA)),end_ps:r.time_ps,read_fC});
       qseries.push({time_ps:r.time_ps,read_mA:read_fC*.001});
     }
     if(cut===90){
       const wave=profiles.filter(r=>r.geom===geom&&r.gate_V===vg&&r.cut_ps===cut);
       const offset=trace.reduce((p,r)=>r.read_mA>p.read_mA?r:p).time_ps;
       for(const obs of charge.filter(r=>r.time_ps>=-100)){
         const t=obs.time_ps;
         const measured=current.find(r=>r.time_ps===t);
         signals.push({geom,gate_V:vg,time_ps:t,align_ps:offset,lab_pC:obs["vg"+vg+"_pC"],
            model_pC:sample(qseries,t),aligned_pC:sample(qseries,t+offset),
            lab_mA:measured?.["vg"+vg+"_mA"]??null,model_mA:sample(wave,t),aligned_mA:sample(wave,t+offset)});
       }
     }
   }
 }
 save("handoff",rows);save("tail",profiles);save("long",signals);
 return rows;
}
function series(set,prefix="p_",choose=sets[set]){
 const rows=[];
 for(const {id,vg,vd} of biases){
   const keys=choose.filter(k=>k.startsWith(prefix+id+"_s"));
   if(!keys.length)continue;
   const {metrics}=outcome(keys.map(get));
   rows.push({...reference(vg,vd),...metrics});
 }
 save(set,rows);
 return rows;
}
// The component decomposition uses the SAME filter state and endpoint
// for all terms. A peak of a bin average is a different observable.
function partition(){
 const rows=[],timeSeries=[];
 for(const kind of Object.keys(mechanisms))for(const vg of [0,1])for(const vd of [.1,.6,1]){
   const base=sequences("m_"+kind+"_v"+vg+"d"+vd*10,2);
   const trace=combined(base);
   const peak=trace.reduce((p,r)=>r.endRead_mA>p.endRead_mA?r:p);
   const best=trace.reduce((p,r)=>r.read_mA>p.read_mA?r:p);
   const extremum=trace.reduce((p,r)=>Math.abs(r.endRead_mA)>Math.abs(p.endRead_mA)?r:p);
   const ref=reference(vg,vd),dark=mean(base.map(a=>a.summary.dc_mA));
   const id={kind,gate_V:vg,drain_V:vd};
   for(const r of trace){
     const {end_ps,endRead_mA,electron_mA,hole_mA,displacement_mA,external_mA,return_mA}=r;
     const closure=electron_mA+hole_mA+displacement_mA+external_mA-endRead_mA;
     A.ok(Math.abs(closure)<1e-10);
     timeSeries.push({...id,end_ps,endRead_mA,electron_mA,hole_mA,displacement_mA,external_mA,return_mA});
   }
   const {light,device}=base[0].config;
   rows.push({...id,n:base.length,energy_pJ:light.energy_pJ,donors_cm3:device.donors_cm3,
      pairs:base[0].summary.pairs,observed_mA:ref.observed_mA,dc_mA:dark,
      binMax_mA:best.read_mA,binSD_mA:best.std_mA,at_ps:peak.end_ps,
      endRead_mA:peak.endRead_mA,electron_mA:peak.electron_mA,hole_mA:peak.hole_mA,
      displacement_mA:peak.displacement_mA,external_mA:peak.external_mA,
      limit_mA:peak.limit_mA,return_mA:peak.return_mA,returnDark_mA:peak.return_mA+peak.electron_mA,
      meanMargin_mA:peak.limit_mA-dark,body_mV:peak.body_mV,deltaH:peak.deltaH,
      node_mV:mean(base.map(a=>a.summary.node_mV)),read_fC:trace.at(-1).read_fC,
      signed_mA:extremum.endRead_mA,signed_ps:extremum.end_ps,min_mA:Math.min(...trace.map(r=>r.read_mA))});
 }
 save("mechanisms",rows);save("partition",timeSeries);
 return rows;
}
const tasks={teng,borzdov,convergence,tail:tails,mechanisms:partition,geometry:()=>series("geometry"),partial:()=>series("partial"),
 refine:()=>convergence(true),weakSignal:()=>borzdov(true),weakExtra:()=>borzdov(true,true),
 steps:()=>require("./limits38.cjs").steps(compareWindow),
 density:()=>require("./limits38.cjs").sensitivity(),
 binary:()=>require("./limits38.cjs").binary(),
 precision:()=>require("./limits38.cjs").precision(compareWindow),
 extension:()=>require("./limits38.cjs").steps(compareWindow,true),
 cases:()=>save("cases",individual(sets.release))};
if(require.main===module){
 const standard=["teng","borzdov","convergence","tail","geometry","partial","mechanisms","weakSignal","steps","binary","cases"];
 for(const k of (process.argv.length===2?standard:process.argv.slice(2))){
   if(!Object.hasOwn(tasks,k))throw Error("Unknown group "+k);
   tasks[k]();console.log("collected",k);
 }
}
module.exports={teng,borzdov,convergence,compareWindow,tails,series,individual,partition};
