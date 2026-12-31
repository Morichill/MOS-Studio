"use strict";
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const X=require("../src/experiment.js"),M=require("../src/mos2d.js");
const {cases,groups,biases}=require("./cases37.cjs"),{dir}=require("./study37.cjs");
const read=require("./study-table.cjs");
const {fit}=require("../src/setfit.js");
function save(name,rows){
 if(!rows.length)throw Error("Empty "+name);
 const cols=Object.keys(rows[0]);
 for(const row of rows){
   assert.deepEqual(Object.keys(row),cols);
   for(const [key,v] of Object.entries(row))if(typeof v==="number")
     assert.ok(Number.isFinite(v),name+" "+(row.name??"")+" "+key);
 }
 const file=path.resolve(__dirname,"../data",name+"37.csv");
 fs.writeFileSync(file,X.csv(rows).replaceAll("\r\n","\n")+"\n");
 console.log(name,rows.length);
}
function normalized(parameters){
 return {...parameters,device:{wellDepth_nm:0,...parameters.device},light:{interference:"wave",...parameters.light}};
}
function get(key){
 const r=JSON.parse(fs.readFileSync(path.join(dir,key+".json"),"utf8"));
 // v2.17 load parameters default to the ideal voltage source.
 r.config=M.settings(r.config);
 assert.deepEqual(r.config,M.settings(cases[key]),key);
 if(r.report.flags.includes("CHECK_BALANCE"))throw Error("Unbalanced "+key);
 return r;
}
function pack(name,r){
 const v=r.report,t=v.transient,o=v.optics,z=t?.balance,p=r.config.device,l=r.config.light;
 return {name,...M.metrics(r),Nx:v.mesh.nx,Nz:v.mesh.nz,Nt:t?.steps,samples:r.config.time.samples,
   Ebulk_nm:v.mesh.thickness_nm,box_nm:p.box_nm,gate_nm:p.gate_nm,oxide_nm:p.oxide_nm,waist_um:l.waist_um,
   focus_um:l.focus_um,side:l.side,shape:l.shape,temperature_K:p.temperature_K,
   resistance:r.config.time.resistance_ohm,capacitance:r.config.time.capacitance_fF,terminal:r.config.time.terminal,
   tie_ps:p.tie_ps,back_V:p.back_V,alpha_cm:o.alpha,beta_cm_GW:o.beta*1e9,R:o.R,T:o.T,eff:o.eff,A:o.abs,
   closure:o.closure,adiabatic_K:o.adiabatic_K,boundTPA:o.boundTPA,phase:o.phaseEstimate,
   deposited_pJ:o.deposited_pJ,gauss_fC:z?.gauss_fC,kcl_mA:z?.kcl_mA,residual_fC:z?.sumQ_fC,
   nError:z?.nError,pError:z?.pError,trapError:z?.trapError,generatedError:z?.generationError,
   circuitError_mA:t?.circuit?.error_mA??0,dtCuts:v.solver?.backtracks,iterations:v.solver?.maxNewton,
   lastTime_ps:t?.end_ps,flags:v.flags.join("|")};
}
function collect(name,...keys){
 save(name,keys.flatMap(k=>groups[k]).map(s=>pack(s,get(s))));
}
function native(){
 const data=[...groups.reference,...groups.complementary].map(name=>({name,r:get(name)}));
 save("metrics",data.map(({name,r})=>({name,...M.metrics(r)})));
 for(const key of ["trace","fields","transfer","output","post"])
   save(key,data.flatMap(({name,r})=>r[key].map(row=>({name,...row}))));
}
function calibrated(){
 const profiles=read("teng-current37",351),charge=read("teng-charge37",1101);
 const results=[],curves=[];
 for(const gate_V of [0,1]){
   const points=profiles.map(r=>[r.time_ps,r["vg"+gate_V+"_mA"]]);
   const mean=points.slice(0,30).reduce((a,v)=>a+v[1]/30,0);
   const at=t=>1000*charge.find(r=>r.time_ps===t)["vg"+gate_V+"_pC"];
   const zero=at(-500),target=at(10000)-zero;
   const nominal=gate_V?347.4067:0;
   for(const slow_ns of gate_V?[nominal,173,1000]:[0,347.4067])
     for(const train_ps of [500,1500,2500,3000])
       for(const baseline_mA of [0,mean]){
         const {summary,curve}=fit({points,slow_ns,train_ps,baseline_mA});
         const q=summary.window_fC;
         results.push({gate_V,...summary,zero_fC:zero,target_fC:target,error_fC:q-target,
           biasPercent:100*(q/target-1)});
         if(train_ps===1500&&slow_ns===nominal&&!baseline_mA)
           for(const row of curve)curves.push({gate_V,...row,figure2_fC:at(row.time_ps),
             referenced_fC:at(row.time_ps)-zero,integralError_fC:row.integrated_fC+zero-at(row.time_ps)});
       }
 }
 save("fit",results);save("comparison",curves);
}
function fingers(){
 const raw=read("teng-bias37",24),charge=read("teng-charge37",1101),summary=[],traces=[],elements=[];
 for(const {id,vg,vd} of biases){
   const data=Array.from({length:10},(_,i)=>get(id+"_"+i));
   const sum=f=>2*data.reduce((s,d)=>s+f(d.report),0);
   const target=raw.find(b=>b.gate_V===vg&&b.drain_V===vd);
   const obs=vd===.6&&(vg===0||vg===1)?charge.at(-1)["vg"+vg+"_pC"]:null;
   const row={...target,dc_mA:sum(v=>v.dc.current_mA[1]),generated:sum(v=>v.optics.born),
     primary_fC:sum(v=>v.optics.charge_fC),readBound_mA:sum(v=>Math.abs(v.transient.ports.S.readPeak_mA)),
     bound_mA:sum(v=>Math.abs(v.transient.ports.S.peak_mA)),
     prediction_pC:-sum(v=>v.transient.ports.S.Q_fC)*.001,measured_pC:obs,
     ratio:null,read_mA:null,raw_mA:null,end_mA:null};
   if(obs!==null)row.ratio=row.prediction_pC/obs;
   if(vd===.6){
     for(const [j,d] of data.entries())elements.push({gate_V:vg,index:j,offset_um:d.config.light.offset_um,
       generated:d.report.optics.born,Q_fC:-d.report.transient.ports.S.Q_fC,peak_mA:-d.report.transient.ports.S.peak_mA});
     const trace=data[0].trace.map(({t_ps},i)=>{
       function readAt(k){
         return -2*data.reduce((s,d)=>{
           assert.equal(d.trace[i].t_ps,t_ps);
           return s+d.trace[i][k];
         },0);
       }
       return {gate_V:vg,t_ps,mA:readAt("dIS_mA"),read_mA:readAt("readS_mA"),Q_fC:readAt("QS_fC")};
     });
     row.read_mA=Math.max(...trace.map(v=>v.read_mA));row.raw_mA=Math.max(...trace.map(v=>v.mA));
     row.end_mA=trace.at(-1).mA;
     assert.ok(Math.abs(trace.at(-1).Q_fC*.001-row.prediction_pC)<1e-8);
     traces.push(...trace);
   }
   summary.push(row);
 }
 save("rf",summary);save("rftrace",traces);save("fingers",elements);
}
function variations(){
 const {variants}=require("./cases37.cjs");
 const q=read("teng-charge37").at(-1),i=read("teng-current37").find(r=>r.time_ps===0);
 const rows=[];
 for(const name of ["base",...Object.keys(variants)]){
   const row={name};
   for(const v of [0,1]){
     const id=name==="base"?"rf"+v*10+"d6":name+"V"+v;
     const data=Array.from({length:10},(_,k)=>get(id+"_"+k));
     const peak=Math.max(...data[0].trace.map((_,j)=>-2*data.reduce((s,d)=>s+d.trace[j].readS_mA,0)));
     const sum=f=>data.reduce((s,d)=>s+2*f(d.report),0);
     const Q=-sum(r=>r.transient.ports.S.Q_fC)*.001;
     const expected=q["vg"+v+"_pC"];
     row["gen"+v]=sum(r=>r.optics.born);
     row["dark"+v+"_mA"]=sum(r=>r.dc.current_mA[1]);
     row["peak"+v+"_mA"]=peak;row["target"+v+"_mA"]=i["vg"+v+"_mA"];
     row["Q"+v+"_pC"]=Q;row["target"+v+"_pC"]=expected;
     row["error"+v]=Q/expected-1;
     row["strong"+v]=+data.some(d=>d.report.flags.includes("CHECK_STRONG_FIELD"));
   }
   rows.push(row);
 }
 const nearest=rows.filter(v=>!v.strong0&&!v.strong1).sort((a,b)=>Math.abs(a.error0)-Math.abs(b.error0))[0];
 for(const row of rows)row.selected=+(row===nearest);
 save("variants",rows);
}
function thermal(){
 const list=[...groups.reference,...groups.thermal];
 const points=[];
 save("heat",list.map(name=>{
   const r=get(name),t=r.report.transient,h=t.thermal,o=r.report.optics;
   assert.ok(h.maxError_fJ<1e-8);
   if(groups.reference.includes(name)||name.endsWith("_total")||name==="soi_immobile"||name==="soi_slow")
     for(const a of r.trace)points.push({name,t_ps:a.t_ps,dT_K:a.dT_K,channel_K:a.channel_K,
       hot_fJ:a.hot_fJ,lattice_fJ:a.lattice_fJ,outHeat_fJ:a.outHeat_fJ,work_fJ:a.work_fJ});
   return {name,...h,absorbed_fJ:o.deposited_pJ*1e3,work_fJ:t.work_fJ,
     peak_mA:t.ports.D.peak_mA,QD_fC:t.ports.D.Q_fC,source:r.config.heat.source,flags:r.report.flags.join("|")};
 }));
 save("heat-trace",points);
}
function ageing(){
 save("aging",[...groups.reference,...groups.age].map(name=>{
   const r=get(name),a=r.report.aging,v=r.config.aging;
   return {name,...v,before_mA:a.before_mA,after_mA:a.after_mA,beforeMu:a.beforeMu,afterMu:a.afterMu,
     volCount:a.volCount,itCount:a.itCount,peak_cm3:a.peak_cm3,peak_cm2:a.peak_cm2,
     peakZ_nm:a.peakZ_nm,centerZ_nm:a.centerZ_nm,fraction:a.energyFraction,before_V:a.before.threshold_V,
     after_V:a.after.threshold_V,shift_mV:a.shift_mV,gmBefore_mS:a.before.maxGm_mS,gmAfter_mS:a.after.maxGm_mS,
     swing_mV:a.after.swing_mV,Ion_mA:a.after.high_mA,Ioff_mA:a.after.low_mA,
     kcl_mA:Math.max(...r.output.concat(r.transfer).map(v=>v.kcl_mA))};
 }));
}
function shots(){
 const all=[],summary=[];
 for(const name of groups.shots){
   const {samples,summary:v}=JSON.parse(fs.readFileSync(path.join(dir,name+".json"),"utf8"));
   const s=v.stats;
   assert.equal(samples.length,cases[name].shots);
   assert.ok(v.maxPairError<1e-4&&v.maxKcl_mA<1e-8);
   all.push(...samples.map(r=>({name,...r})));
   summary.push({name,shots:v.shots,N:v.continuous.born,Nmean:s.born.mean,Nsd:s.born.sd,
     zero:v.zeros/v.shots,Pzero:v.poissonZero,meanField_fC:v.continuous.QD_fC,mean_fC:s.QD_fC.mean,
     sd_fC:s.QD_fC.sd,se_fC:s.QD_fC.standardError,p05:s.QD_fC.p05,median:s.QD_fC.median,p95:s.QD_fC.p95,
     maxKcl_mA:v.maxKcl_mA,maxPairError:v.maxPairError});
 }
 save("shots",all);save("noise",summary);
}
function history(){
 const points=[],rows=[];
 for(const name of groups.burst){
   const r=get(name),v=r.config.time;
   for(const c of r.report.transient.cycles)points.push({name,period_ps:v.period_ps,energy_pJ:r.config.light.energy_pJ,...c});
 }
 save("bursts",points);
 for(const name of [...groups.reference,...groups.post]){
   const r=get(name),v=r.report,a=v.aging,t=v.transient.ports.D,b=v.post.ports.D;
   assert.ok(!v.postFlags.includes("CHECK_BALANCE"));
   rows.push({name,shift_mV:a.shift_mV,initial_mA:a.before_mA,aged_mA:a.after_mA,
     peak_mA:t.peak_mA,nextPeak_mA:b.peak_mA,read_mA:t.readPeak_mA,nextRead_mA:b.readPeak_mA,
     QD_fC:t.Q_fC,postQD_fC:b.Q_fC,change:100*(b.Q_fC/t.Q_fC-1),
     kcl_mA:v.post.balance.kcl_mA,nError:v.post.balance.nError,pError:v.post.balance.pError,flags:v.postFlags.join("|")});
 }
 save("retest",rows);
}
function metal(){
 const primary=read("teng-bias37",24),wave=read("teng-current37",351),points=[],rows=[];
 for(const {id,vg,vd} of biases){
   const selected=vd===.6&&(vg===0||vg===1);
   const name=selected?"metalFilmV"+vg:"metal"+id;
   const data=Array.from({length:10},(_,i)=>get(name+"_"+i));
   const observed=primary.find(v=>v.gate_V===vg&&v.drain_V===vd);
   const pulse=data[0].trace.map(({t_ps},j)=>{
     const getAt=k=>-2*data.reduce((s,d)=>s+d.trace[j][k],0);
     return {gate_V:vg,t_ps,mA:getAt("dIS_mA"),read_mA:getAt("readS_mA"),Q_fC:getAt("QS_fC")};
   });
   const peak=pulse.reduce((a,b)=>a.read_mA>=b.read_mA?a:b);
   const target=observed.peak_mA;
   const Q=-.002*data.reduce((s,d)=>s+d.report.transient.ports.S.Q_fC,0);
   const entry={...observed,selected:+selected,model_mA:peak.read_mA,peak_ps:peak.t_ps,error_mA:peak.read_mA-target,
     absPercent:100*Math.abs(peak.read_mA/target-1),Q_pC:Q,local_cm3:data[0].report.optics.local_cm3,
     bound:data[0].report.optics.boundTPA,dt_ps:null,rms_mA:null};
   if(selected){
     const key="vg"+vg+"_mA";
     const aligned=wave.map(r=>{
       const t=r.time_ps+peak.t_ps;
       const next=pulse.findIndex(a=>a.t_ps>=t);
       let model=0;
       if(next>0){
         const before=pulse[next-1],after=pulse[next];
         model=before.read_mA+(after.read_mA-before.read_mA)*(t-before.t_ps)/(after.t_ps-before.t_ps);
       }
       return {gate_V:vg,t_ps:r.time_ps,observed_mA:r[key],model_mA:model};
     });
     entry.dt_ps=peak.t_ps;
     entry.rms_mA=Math.sqrt(aligned.reduce((s,v)=>s+(v.observed_mA-v.model_mA)**2,0)/aligned.length);
     points.push(...aligned);
   }
   rows.push(entry);
 }
 save("metal",rows);save("metaltrace",points);
}
function layers(){
 const planes=[],summary=[];
 for(const name of groups.layers){
   const {rows,summary:{parameters,flags,...r}}=JSON.parse(fs.readFileSync(path.join(dir,name+".json"),"utf8"));
   const {axis,bins,...input}=cases[name],p=M.settings(input);
   assert.deepEqual(normalized(parameters),{...p,time:{...p.time,detail:"trace"},axis,bins:bins??p.device.nz});
   summary.push({name,axis,energy_pJ:p.light.energy_pJ,...r,flags:flags.join("|")});
   for(const {per_um,...v} of rows){
     const normalized=1000*v.QD_fC/(v.to_nm-v.from_nm);
     if(per_um!==undefined)assert.equal(per_um,normalized);
     planes.push({name,axis,...v,per_um:normalized});
   }
 }
 save("layers",planes);
 save("partition",summary);
}
function network(){
 const measured=read("teng-bias37",24),bus=[],traces=[],details=[];
 for(const name of [...groups.network,...groups.probeBus]){
   const run=JSON.parse(fs.readFileSync(path.join(dir,name+".json"),"utf8"));
   const {summary:{parameters,flags,...s},rows}=run;
   const {fingers,pitch_um,...raw}=cases[name];
   assert.deepEqual(normalized(parameters),{...M.settings(raw),fingers,pitch_um,reverse:false});
   assert.ok(!flags.includes("CHECK_BALANCE"),name);
   const {gate_V,drain_V}=raw.device;
   const datum=measured.find(v=>v.gate_V===gate_V&&v.drain_V===drain_V);
   const peak=-s.readPeak_mA;
   bus.push({name,gate_V,drain_V,measured_mA:datum.peak_mA,model_mA:peak,
     absPercent:100*Math.abs(peak/datum.peak_mA-1),Q_pC:-s.read_fC*.001,
     resistance:raw.time.resistance_ohm,capacitance:raw.time.capacitance_fF,...s,flags:flags.join("|")});
   if(drain_V===.6&&(gate_V===0||gate_V===1)){
     for(const r of rows)traces.push({name,...r});
     for(const r of run.details)details.push({name,...r});
   }
 }
 save("bus",bus);save("bus-trace",traces);save("bus-fingers",details);
}
function intraband(){
 const records=groups.intraband.map(name=>{
   const r=get(name),t=r.report.transient,h=t.thermal,o=r.report.optics,a=r.config.heat;
   assert.ok(h.maxError_fJ<1e-8);
   return {name,...a.fca,exponent:a.mobilityExponent,energy_pJ:r.config.light.energy_pJ,
     fwhm_ps:r.config.light.fwhm_ps,born:o.born,pair_fJ:o.deposited_pJ*1e3,...t.fca,
     injected_fJ:h.injected_fJ,peak_K:h.peak_K,peak_ps:h.peak_ps,x_nm:h.x_nm,z_nm:h.z_nm,
     peakChannel_K:h.peakChannel_K,maxError_fJ:h.maxError_fJ,peak_mA:t.ports.D.peak_mA,
     QD_fC:t.ports.D.Q_fC,kcl_mA:t.balance.kcl_mA,flags:r.report.flags.join("|")};
 });
 save("intraband",records);
}
// Integrate excess carriers in the channel, over the complete film and
// in the upper 10 nm. Clip cells at the cut, not at their centre.
function channel(){
 const results=[],profiles=[];
 for(const name of groups.borzdov){
   if(cases[name].time.detail!=="full")continue;
   const base=get(name),d=base.config.device;
   for(const time of [2,10,25,40]){
     const r=time===2||time===40?base:get(name+"_"+time);
     const peak=time===2,port=r.report.transient.ports.D;
     const sample=peak?r.trace.find(t=>t.t_ps===port.peak_ps):r.trace.at(-1);
     assert.ok(Math.abs(sample.t_ps+1.5-time)<1e-8,name+" "+time);
     const layer=new Map();
     let totalP=0,totalN=0,holes=0,electrons=0,near=0,positive=0,moment=0;
     for(const a of r.fields){
       const volume=1e-18*d.width_um*a.dx_nm*a.dz_nm;
       const h=volume*(peak?a.peakDp_cm3:a.finalDp_cm3),e=volume*(peak?a.peakDn_cm3:a.finalDn_cm3);
       totalP+=h;totalN+=e;
       if(Math.abs(a.x_nm)>=d.gate_nm/2)continue;
       holes+=h;electrons+=e;
       near+=h*Math.min(1,Math.max(0,.5+(10-a.z_nm)/a.dz_nm));
       positive+=Math.max(h,0);moment+=a.z_nm*Math.max(h,0);
       const z=a.z_nm;
       if(!layer.has(z))layer.set(z,{name,time,z_nm:z,dz_nm:a.dz_nm,holes:0,electrons:0});
       const v=layer.get(z);v.holes+=h;v.electrons+=e;
     }
     assert.ok(Math.abs(totalP-sample.excess_h)<1e-6&&Math.abs(totalN-sample.excess_e)<1e-6);
     results.push({name,time,totalP,totalN,holes,electrons,near,positive,
       centroid_nm:positive>0?moment/positive:null,delta_mA:sample.dID_mA});
     for(const v of layer.values())profiles.push({...v,hPerNm:v.holes/v.dz_nm,ePerNm:v.electrons/v.dz_nm});
   }
 }
 save("channel",results);save("channel-depth",profiles);
}
function borzdov(){
 const results=[],traces=[];
 for(const name of groups.borzdov){
   const run=get(name),r=pack(name,run),opt=run.report.optics;
   const center=1+.5*r.fwhm_ps;
   const trace=run.trace.map(t=>({name,t_ps:t.t_ps+center,current_mA:r.dc_mA+t.dID_mA,
     excess_mA:t.dID_mA,holes:t.excess_h,electrons:t.excess_e,captured:t.captured}));
   const getAt=time=>{
     const i=trace.findIndex(t=>t.t_ps>=time);
     const a=trace[i-1],b=trace[i];
     return a.excess_mA+(b.excess_mA-a.excess_mA)*(time-a.t_ps)/(b.t_ps-a.t_ps);
   };
   const peak=trace.reduce((a,b)=>a.current_mA>b.current_mA?a:b);
   results.push({name,variant:name.split("_")[1],lambda_nm:r.lambda_nm,drain_V:r.drain_V,
     width_ps:r.fwhm_ps,intensity:opt.gateIntensity_W_m2,abs:opt.abs,born:r.born,dc_mA:r.dc_mA,
     maximum_mA:peak.current_mA,increment_mA:peak.excess_mA,time_ps:peak.t_ps,
     fractional:peak.excess_mA/r.dc_mA,ratio10:getAt(10)/peak.excess_mA,ratio25:getAt(25)/peak.excess_mA,
     holes40:trace.at(-1).holes,QD_fC:r.QD_fC,kcl_mA:r.kcl_mA,flags:r.flags});
   if(run.fields.length)traces.push(...trace);
 }
 save("borzdov",results);save("borzdov-trace",traces);
}
function interpolate(rows,t,key){
 const i=rows.findIndex(x=>x.t_ps>=t);
 assert.ok(i>0);
 const a=rows[i-1],b=rows[i];
 return a[key]+(b[key]-a[key])*(t-a.t_ps)/(b.t_ps-a.t_ps);
}
function match(){
 const published=read("icmne37",6),decay=read("icmne-decay37",30);
 const rows=[],samples=[];
 for(const name of groups.match){
   const run=get(name),d=run.config.device,l=run.config.light,obs=published.find(r=>
     r.lambda_nm===l.lambda_nm&&r.drain_V===d.drain_V);
   const peak=Math.max(...run.trace.map(x=>x.dID_mA)),dc=run.report.dc.current_mA[1];
   const relative=peak/dc,amplitude=relative/obs.fractional-1;
   const fit=l.lambda_nm===532&&d.drain_V===.5;
   let ss=0,count=0;
   for(const a of decay.filter(r=>r.lambda_nm===l.lambda_nm&&r.drain_V===d.drain_V)){
     const ratio=interpolate(run.trace,a.t_ps-1.5,"dID_mA")/peak;
     ss+=(ratio-a.ratio)**2;count++;
     samples.push({name,t_ps:a.t_ps,observed:a.ratio,ratio});
   }
   rows.push({name,key:name.split("_")[1],training:+fit,kind:l.interference,lambda_nm:l.lambda_nm,
     drain_V:d.drain_V,work_V:d.work_V,donors_cm3:d.donors_cm3,oxide_nm:d.oxide_nm,
     observed:obs.fractional,dc_mA:dc,peak_mA:peak,fractional:relative,error:amplitude,
     shape:count?Math.sqrt(ss/count):null,score:fit?Math.sqrt((amplitude**2+ss/count)/2):null,
     kcl_mA:run.report.transient.balance.kcl_mA});
 }
 // Only training scores enter the ranking. Freeze one stack per model.
 const best=["wave","rays"].map(kind=>rows.filter(r=>r.kind===kind&&r.training).sort((a,b)=>a.score-b.score)[0].key);
 const check=[];
 for(const v of rows){
   v.selected=+best.includes(v.key);
   if(!v.selected)continue;
   const fine="fine_"+v.name;
   assert.ok(groups.fineMatch.includes(fine),"Update locked case for "+fine);
   const data=get(fine);
   const fraction=Math.max(...data.trace.map(x=>x.dID_mA))/data.report.dc.current_mA[1];
   check.push({name:fine,kind:v.kind,training:v.training,lambda_nm:v.lambda_nm,drain_V:v.drain_V,
     observed:v.observed,initial:v.fractional,fractional:fraction,
     change:fraction/v.fractional-1,error:fraction/v.observed-1,kcl_mA:data.report.transient.balance.kcl_mA});
 }
 save("match",rows);save("match-shape",samples);save("match-fine",check);
}
function wafer(){
 const table=[],traces=[];
 for(const name of [...groups.wafer,...groups.well]){
   const run=get(name),p=run.config.device,m=pack(name,run);
   const t=run.report.transient,b=t.balance,q=t.ports;
   table.push({name,depth_um:p.bulk_nm*.001,well_nm:p.wellDepth_nm,tie_ps:p.tie_ps,srh_ns:p.srh_ns,
     Nx:m.Nx,Nz:m.Nz,samples:m.samples,born:m.born,gain:m.gain,dc_mA:m.dc_mA,peak_mA:m.peak_mA,
     Q1_fC:interpolate(run.trace,1000,"QD_fC"),Q10_fC:interpolate(run.trace,10000,"QD_fC"),
     Q100_fC:interpolate(run.trace,100000,"QD_fC"),QD_fC:m.QD_fC,QS_fC:m.QS_fC,QB_fC:q.B.Q_fC,
     QG_fC:q.G.Q_fC,nLoss:b.nLoss,nOut:b.nOut,body_mV:m.body_mV,
     work_fJ:t.work_fJ,kcl_mA:m.kcl_mA,residual_fC:m.residual_fC,nError:m.nError,pError:m.pError,flags:m.flags});
   if(m.Nz===48&&p.srh_ns===20&&p.tie_ps===25){
     for(const a of run.trace)traces.push({name,t_ps:a.t_ps,dID_mA:a.dID_mA,body_mV:a.bodySignal_mV,
       dIS_mA:a.dIS_mA,dIB_mA:a.dIB_mA,QD_fC:a.QD_fC,QS_fC:a.QS_fC,QB_fC:a.QB_fC,
       holes:a.excess_h,electrons:a.excess_e});
   }
 }
 save("wafer",table);save("wafer-trace",traces);
}
function main(args){
 const stages={
   vector:()=>collect("vector","vector"),
   complementary:()=>collect("complementary","complementary","pgate"),
   native,history,metal,calibrated,fingers,variations,thermal,ageing,shots,layers,network,intraband,borzdov,channel,match,wafer,
   controls:()=>collect("controls","reference","grid","window"),
   refinement:()=>collect("refined","refine","ultra","limit","substrate"),
   depthTail:()=>collect("substrate","depthTail"),
   bolometer:()=>collect("bolometer","bolometer"),
   spectrum:()=>collect("series","energy","gate","position","duration","spectrum","shape","load","pair","single","device","body"),
   technology:()=>collect("technology","technology")
 };
 for(const key of args.length?args:Object.keys(stages))stages[key]();
}
if(require.main===module)main(process.argv.slice(2));
module.exports={get,pack,save,collect};
