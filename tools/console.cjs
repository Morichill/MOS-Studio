#!/usr/bin/env node
"use strict";
const fs=require("node:fs");
const path=require("node:path");
const L=require("../src/physics.js"),X=require("../src/experiment.js");
const {solve}=require("../src/march.js"),{record}=require("./wang-analysis.cjs");
const material=require("../src/incubation.js");
const S=require("../src/screening.js");
const bands=require("../src/bands.js");
const read=require("./study-table.cjs");
function input(file){
 const raw=fs.readFileSync(file,"utf8").replace(/^\uFEFF/,"");
 const v=JSON.parse(raw);
 if(!v||typeof v!=="object"||Array.isArray(v))throw Error("Ожидается объект JSON");
 return v;
}
async function main(args){
 const {workerData,parentPort}=require("node:worker_threads");
 if(workerData?.operation==="mos-emc-replica")return require("../src/replicas.js").worker(workerData.raw,parentPort);
 if(!args.length||args[0]==="--help"){
   console.log([
     "MOS Studio 2.24 · автономные расчёты · Node.js 22+",
     "node MOS-Solve.cjs oxygen examples/oxygen43.json output/oxygen",
     "node MOS-Solve.cjs compare examples/compare42.json output/compare",
     "node MOS-Solve.cjs passivate examples/passivate41.json output/passivation",
     "node MOS-Solve.cjs igbt examples/igbt40.json output/igbt",
     "node MOS-Solve.cjs igbt-scan examples/scan40.json output/sweep",
     "node MOS-Solve.cjs contacts examples/contact39.json output/supply",
     "node MOS-Solve.cjs decay examples/decay39.json output/decay examples/decay39.csv",
     "node MOS-Solve.cjs emc examples/teng38.json output/emc",
     "node MOS-Solve.cjs emc examples/contact39.json output/contact",
     "node MOS-Solve.cjs emc examples/repeat38.json output/repeated",
     "node MOS-Solve.cjs emc examples/relax38.json output/hybrid",
     "node MOS-Solve.cjs emc examples/borzdov38.json output/borzdov",
     "node MOS-Solve.cjs mos2d examples/soi37.json output/soi",
     "node MOS-Solve.cjs mos2d examples/bulk37.json output/bulk",
     "node MOS-Solve.cjs setfit examples/teng37.json output/fit",
     "node MOS-Solve.cjs shots examples/shots37.json output/shots",
     "node MOS-Solve.cjs layers examples/layers37.json output/layers",
     "node MOS-Solve.cjs identify examples/identify37.json output/identify",
     "node MOS-Solve.cjs identify examples/calibration37.json output/iv examples/calibration37.csv",
     "node MOS-Solve.cjs array examples/array37.json output/array",
     "node MOS-Solve.cjs focus examples/focus37.json output/optics",
     "node MOS-Solve.cjs bands examples/bands36.json output/bands",
     "node MOS-Solve.cjs field examples/field36.json output/pair",
     "node MOS-Solve.cjs plasma examples/plasma35.json output/plasma",
     "node MOS-Solve.cjs field examples/dense35.json output/dense",
     "node MOS-Solve.cjs device examples/mos1550.json output/si",
     "node MOS-Solve.cjs field examples/field33.json output/field",
     "node MOS-Solve.cjs record examples/record33.json output/record",
     "node MOS-Solve.cjs memory examples/record33.json output/memory",
     "node MOS-Solve.cjs train examples/train34.json output/train",
     "Папка результата должна быть новой. Параметры, сводка и таблицы сохраняются локально."
   ].join("\n"));
   return;
 }
 const [mode,file,out,csv]=args;
 if(!["device","record","memory","field","train","plasma","bands","mos2d","setfit","shots","focus","layers","identify","array","emc","contacts","decay","igbt","igbt-scan","passivate","compare","oxygen"].includes(mode)||
    (args.length!==3&&!(["identify","decay"].includes(mode)&&args.length===4)))throw Error("Проверьте аргументы с --help");
 const settings=input(file);
 let summary,tables;
 if(fs.existsSync(out))throw Error("Папка результата уже существует");
 if(mode==="oxygen"){
   ({summary,tables}=require("../src/oxygen.js").simulate(settings));
 }else if(mode==="compare"){
   ({summary,tables}=require("../src/compare.js").simulate(settings));
 }else if(mode==="passivate"){
   ({summary,tables}=require("../src/passivate.js").simulate(settings));
 }else if(mode==="igbt-scan"){
   ({summary,tables}=require("../src/igbt.js").sweep(settings));
 }else if(mode==="igbt"){
   ({summary,tables}=require("../src/igbt.js").simulate(settings));
 }else if(mode==="mos2d"){
   const {partition,...raw}=settings;
   const M=require("../src/mos2d.js"),r=M.simulate(raw);
   summary={...r.report,parameters:r.config};
   tables={metrics:[M.metrics(r)]};
   for(const k of ["trace","fields","transfer","output"])if(r[k].length)tables[k]=r[k];
   if(r.report.transient?.cycles)tables.cycles=r.report.transient.cycles;
   if(r.post?.length)tables.post=r.post;
   if(partition!==undefined){
     if(!partition||typeof partition!=="object"||Array.isArray(partition)||
        Object.keys(partition).some(k=>!["axis","bins"].includes(k))||!r.report.transient)
       throw Error("Invalid partition request");
     const {device,light,time,heat}=r.config;
     const parts=require("../src/layers.js").partition({device,light,time,heat,...partition});
     summary.partition=parts.summary;
     tables.layers=parts.rows.map(v=>({...v,mid_nm:(v.from_nm+v.to_nm)/2}));
     tables.currents=parts.currents;
   }
 }else if(mode==="decay"){
   const D=require("../src/decay.js");
   if(!csv||fs.statSync(csv).size>2097152)throw Error("Expected a time_ps,charge_pC CSV up to 2 MiB");
   const measured=D.parse(fs.readFileSync(csv,"utf8"));
   const result=D.evaluate(settings,measured);
   summary={parameters:result.parameters,metrics:result.metrics,mode:"POST_PEAK_REGRESSION"};
   tables={measured,metrics:result.metrics,windows:result.trace,profile:result.profile};
 }else if(mode==="contacts"){
   const {replicas,continuation,...raw}=settings;
   const cfg=require("../src/emc.js").settings(raw);
   if(replicas!==undefined)require("../src/replicas.js").plan(settings);
   if(continuation!==undefined)require("../src/relax.js").settings(continuation,cfg);
   const probe=require("../src/contacts.js").inspect(cfg);
   summary={...probe.summary,parameters:cfg,mode:"CONTACT_SUPPLY_ONLY"};
   tables={metrics:[probe.summary],contacts:probe.rows,implant:probe.profile};
 }else if(mode==="emc"){
   const calculate=Object.hasOwn(settings,"replicas")?require("../src/replicas.js").repeat:
      Object.hasOwn(settings,"continuation")?require("../src/relax.js").run:require("../src/emc.js").simulate;
   let last=-1;
   const run=await calculate(settings,f=>{
     const value=Math.round(100*f);
     if(value>last){console.error("EMC",value,"%");last=value}
   });
   const {flags,...scalars}=run.summary;
   summary={...run.summary,parameters:run.config,background:run.background,blocks:run.blocks};
   tables={metrics:[scalars]};
   if(run.config.emc.contactDonors_cm3||run.config.emc.reservoir==="fd"||run.config.emc.detail==="mechanisms"){
     const probe=require("../src/contacts.js").inspect(run.config);
     summary.contacts=probe.summary;
     tables.contacts=probe.rows;
     tables.implant=probe.profile;
   }
   if(run.members){
     tables.replicas=run.members;
     summary.replicaPlan=run.parameters;
   }
   if(run.continuation){
     summary.continuation={...run.continuation.summary,parameters:run.continuation.parameters};
     tables.relaxation=run.continuation.rows;
   }
   if(run.trace.length>=20&&run.trace.at(-1).time_ps>=20&&run.config.emc.bandwidth_GHz){
     const scope=require("../src/scope.js");
     summary.observation=scope.observation(run.trace);
     tables.phases=scope.acquisition(run.trace);
   }
   if(run.trace.length)tables.trace=run.trace;
   if(run.fields.length)tables.fields=run.fields;
   if(run.spectrum?.length)tables.spectrum=run.spectrum;
   tables.valleys=[run.background,...run.blocks].flatMap((b,i)=>b.populations.map((number,band)=>
     ({group:i-1,band,carriers:number,kinetic_eV:b.kinetic[band],mean_eV:number?b.kinetic[band]/number:null})));
 }else if(mode==="array"){
   const r=require("../src/multigate.js").simulate(settings);
   summary=r.summary;tables={terminal:r.rows,fingers:r.details};
 }else if(mode==="identify"){
   if(csv!==undefined){
     if(Object.hasOwn(settings,"points"))throw Error("Use points in JSON or a CSV file, not both");
     if(fs.statSync(csv).size>262144)throw Error("CSV exceeds 256 KiB");
     settings.points=require("../src/identify.js").observations(fs.readFileSync(csv,"utf8"));
   }
   const r=require("../src/identify.js").identify(settings,(i,cost)=>console.error("Step",i,cost));
   summary=r.summary;tables={points:r.rows,iterations:r.history,sensitivity:r.sensitivity};
 }else if(mode==="layers"){
   const r=require("../src/layers.js").partition(settings,(i,n)=>console.error("CPU",i,"/",n));
   summary=r.summary;tables={layers:r.rows,currents:r.currents};
 }else if(mode==="focus"){
   const r=require("../src/focus.js").scan(settings);
   summary=r.summary;tables={scan:r.points};
   if(r.depth.length)tables.depth=r.depth;
 }else if(mode==="shots"){
   const r=require("../src/ensemble.js").ensemble(settings,(i,n)=>{if(i%10===0)console.error("CPU",i,"/",n)});
   summary=r.summary;tables={shots:r.samples};
 }else if(mode==="setfit"){
   const result=require("../src/setfit.js").fit(settings);
   summary=result.summary;tables={fit:result.curve};
 }else if(mode==="device"){
   if(settings.format!=="MOS-Studio/2"||!settings.params)throw Error("Ожидается проект MOS-Studio/2");
   const p={...L.preset(settings.params.type),...settings.params};
   const result=X.run(p);
   summary=X.summary(result);
   tables={axial:X.axial(result,p.probeR),signal:result.signal};
   const {transfer,out:output}=globalThis.Device.iv(result);
   Object.assign(tables,{transfer,output});
 }else if(mode==="bands"){
   const {density_cm3,gammaPair=1.7e-9,...params}=settings;
   if(!Number.isFinite(density_cm3))throw Error("Укажите density_cm3");
   const law=bands.make(params,gammaPair);
   summary={...law.point(density_cm3*1e6),gammaPair,parameters:law.p};
   tables={bands:bands.curve(law)};
 }else if(mode==="plasma"){
   const {density_cm3,length_um,...params}=settings;
   const law=S.calculator(params);
   summary={...S.state(law,density_cm3,length_um),parameters:law.p};
   tables={optics:S.curve(law,length_um)};
 }else if(mode==="train"){
   const {sample,...options}=settings;
   const summaryRow=read("exposure34").find(r=>r.name===sample);
   if(!summaryRow)throw Error("Неизвестный опыт. Проверьте sample в exposure34.csv");
   const select=key=>read(key).filter(r=>r.name===sample);
   const r=material.simulate(summaryRow,select("history34"),select("layers34"),options);
   summary=r.summary;tables={series:r.series,depth:r.depth};
 }else if(mode==="field"){
   const {defects,...field}=settings;
   const params=material.settings(defects);
   const tracking=material.tracker(params);
   const r=solve(field,(step,n)=>console.error("CPU",step,"/",n),tracking);
   summary={...r.summary,nonthermal:tracking.result(),defects:params};tables={profile:r.profile};
   if(field.plasma){
     const law=S.calculator(field.plasma);
     summary.atPeak=S.state(law,r.summary.nMax_cm3);
     tables.optics=S.curve(law);
   }
   if(field.bands){
     const law=bands.make(field.bands,field.gammaPair);
     summary.bandsAtPeak=law.point(r.summary.nMax_cm3*1e6);
     tables.bands=bands.curve(law);
   }
   tables.centres=r.profile.map(row=>({z_um:row.z_um,...material.point(row.dose_J_cm3,params)}));
   // A single, numeric, self-contained file for import into the Windows viewer.
   const keys=["A","B","fs","ps","delay","end","nz","nr","steps","absorbed_nJ","Hratio",
     "balance","bidirectional","selfConsistent","Tmax_K","zT_um","edgeRatio"];
   const meta=Object.fromEntries(keys.map(k=>[k,+summary[k]]));
   tables.view=r.profile.map(row=>({...row,...meta}));
 }else{
   if(Object.keys(settings).some(k=>!["B","ps","fs","mix","bare","seed","shift"].includes(k)))
     throw Error("Неизвестный параметр пороговой модели");
   const {scan,...result}=mode==="memory"
     ?require("./memory33.cjs").scanMemory(read("overlap33-joint"),read("overlap33-joint-700"),settings)
     :record(settings);
   summary=result;tables={response:[result.positive,...scan]};
 }
 fs.mkdirSync(path.dirname(out),{recursive:true});
 fs.mkdirSync(out);
 const json=(name,v)=>fs.writeFileSync(path.join(out,name+".json"),JSON.stringify(v,null,2)+"\n");
 json("input",settings);json("summary",summary);
 for(const [name,v] of Object.entries(tables))fs.writeFileSync(path.join(out,name+".csv"),X.csv(v)+"\r\n");
 console.log(JSON.stringify(summary,null,2));
}
if(require.main===module)main(process.argv.slice(2)).catch(e=>{console.error(e.message);process.exitCode=1});
module.exports={main};
