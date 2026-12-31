"use strict";
// Repeated kinetic experiments use independent deterministic streams.
// Results are folded in seed order, independently of worker scheduling.
const E=require("./emc.js"),R=require("./relax.js");
const {Worker}=require("node:worker_threads");
const seeds=[2027,33811,87383,102251,153601,240007,323131,468859,632513,711749,857629,935507];
const critical=[0,0,12.7062047,4.3026527,3.1824463,2.7764451,2.5705818,2.4469119,
 2.3646243,2.3060041,2.2621572,2.2281389,2.2009852];
const mean=arr=>arr.reduce((s,v)=>s+v,0)/arr.length;
const sd=arr=>{
 const m=mean(arr);
 return Math.sqrt(arr.reduce((s,v)=>s+(v-m)*(v-m),0)/(arr.length-1));
};
function plan(input){
 const {replicas,continuation,...raw}=input;
 if(!replicas||Array.isArray(replicas)||typeof replicas!=="object"||
    Object.keys(replicas).some(k=>!["count","workers"].includes(k)))throw Error("Invalid replica settings");
 const {count,workers=1}=replicas;
 if(!Number.isInteger(count)||count<2||count>12||!Number.isInteger(workers)||workers<1||
    workers>count||workers>8)throw Error("Use 2 to 12 replicas and 1 to 8 workers, at most one worker per replica");
 const cfg=E.settings(raw),{emc:c,light:l,device:p}=cfg;
 if(continuation!==undefined)R.settings(continuation,cfg);
 const first=Math.min(-3*l.fwhm_ps,l.second?l.delay_ps-3*l.second.fwhm_ps:0);
 const points=Math.ceil((c.end_ps-first)*1000/(c.dt_fs*Math.round(c.bin_fs/c.dt_fs)))+2;
 const space=c.detail==="full"?cfg.groups*p.nz*(p.nx+2*p.access):0;
 if(c.detail==="summary"||points*count>350000||space*count>300000||
    c.capacity*(cfg.groups+1)*workers>5e6)
   throw Error("Replica memory budget exceeded or no trace. Reduce the workload and enable traces");
 const random=seeds.slice(0,count).map(n=>(c.seed-1+n-seeds[0])%4294967295+1);
 return {count,workers,seeds:random};
}
function worker(raw,port){
 try{
   const run=Object.hasOwn(raw,"continuation")?R.run:E.simulate;
   const value=run(raw,progress=>port.postMessage({progress}));
   port.postMessage({value});
 }catch(error){port.postMessage({error:error.message})}
}
function execute(file,raw,onProgress){
 const task=new Worker(file,{workerData:{operation:"mos-emc-replica",raw}});
 const done=new Promise((resolve,reject)=>{
   let complete=false;
   task.on("message",m=>{
     if(m.error){complete=true;reject(Error("Seed "+raw.emc.seed+": "+m.error))}
     else if(m.value){complete=true;resolve(m.value)}
     else onProgress(m.progress);
   });
   task.once("error",reject);
   task.once("exit",code=>{
     if(!complete)reject(Error("EMC worker stopped before publishing a result, exit "+code));
   });
 });
 return {task,done};
}
function numeric(rows,worst=[]){
 const out={};
 for(const [key,value] of Object.entries(rows[0])){
   if(value===null){out[key]=null;continue}
   if(typeof value!=="number")continue;
   const data=rows.map(r=>r[key]);
   if(!data.every(Number.isFinite))throw Error("Non-numeric replica field "+key);
   out[key]=worst.includes(key)?Math.max(...data):data.every(v=>v===value)?value:mean(data);
 }
 return out;
}
function combine(tables){
 if(tables.some(t=>t.length!==tables[0].length))throw Error("Replica tables differ in length");
 return tables[0].map((r,i)=>{
   const list=tables.map(t=>t[i]);
   for(const key of ["time_ps","end_ps","x_nm","z_nm","group"]){
     if(list.some(x=>x[key]!==r[key]))throw Error("Replica coordinates differ");
   }
   const out=numeric(list);
   if(Number.isFinite(r.read_mA))out.std_mA=sd(list.map(x=>x.read_mA));
   return out;
 });
}
function ledger(items){
 const average=field=>items[0][field].map((_,i)=>mean(items.map(b=>b[field][i])));
 const result={populations:average("populations"),kinetic:average("kinetic")};
 for(const key of ["group","fingers","expected","generated","components"]){
   if(Object.hasOwn(items[0],key))result[key]=items[0][key];
 }
 // Event counters are totals, not rounded averages.
 for(const k of ["acoustic","f","g","optical","impurity","ee","eh","hh","pairTrials","upperTable"]){
   if(Object.hasOwn(items[0],k))result[k]=items.reduce((s,b)=>s+b[k],0);
 }
 result.max_eV=Math.max(...items.map(b=>b.max_eV));
 return result;
}
const flags=items=>[...new Set(items.flatMap(b=>b.flags))];
function merge(runs,parameters){
 const trace=combine(runs.map(r=>r.trace)),fields=combine(runs.map(r=>r.fields));
 const list=runs.map(r=>r.summary);
 const peak=trace.reduce((p,r)=>p.read_mA>=r.read_mA?p:r);
 const peaks=list.map(s=>s.peak_mA),charge=list.map(s=>s.read_fC);
 const t=critical[runs.length]/Math.sqrt(runs.length);
 const summary=numeric(list,["kcl_mA","load_mA","node_mV","errorParticles","errorKinetic_eV","maxFlight_nm","maxParticles"]);
 Object.assign(summary,{seed:list[0].seed,replicas:runs.length,
   peak_mA:peak.read_mA,peak_ps:peak.time_ps,min_mA:trace.reduce((p,r)=>Math.min(p,r.read_mA),Infinity),
   drainPeak_mA:trace.reduce((p,r)=>Math.max(p,r.deltaD_mA),-Infinity),
   peakMean_mA:mean(peaks),peakSD_mA:sd(peaks),peakHalf_mA:sd(peaks)*t,
   readHalf_fC:sd(charge)*t,flags:flags(list)});
 const result={summary,trace,fields,spectrum:combine(runs.map(r=>r.spectrum)),config:runs[0].config,parameters,
   background:ledger(runs.map(r=>r.background)),
   blocks:runs[0].blocks.map((_,i)=>ledger(runs.map(r=>r.blocks[i]))),
   members:runs.map(r=>({...r.summary,flags:r.summary.flags.join("|"),
     finalRead_fC:r.continuation?.summary.finalRead_fC??null}))};
 if(runs[0].continuation){
   const parts=runs.map(r=>r.continuation.summary);
   const compact=numeric(parts,["errorParticles","kcl_mA","gauss_fC"]);
   compact.finalHalf_fC=t*sd(parts.map(r=>r.finalRead_fC));compact.flags=flags(parts);
   result.continuation={summary:compact,rows:combine(runs.map(r=>r.continuation.rows)),
     parameters:runs[0].continuation.parameters};
 }
 return result;
}
async function repeat(input,progress=()=>{},file=process.argv[1]){
 const params=plan(input),{workers,seeds}=params;
 const {replicas,...raw}=input;
 const jobs=new Set(),results=[],fractions=seeds.map(()=>0);
 let next=0,stopped=false;
 async function consume(){
   while(!stopped&&next<seeds.length){
     const n=next++;
     const settings={...raw,emc:{...raw.emc,seed:seeds[n]}};
     const {task,done}=execute(file,settings,value=>{fractions[n]=value;progress(mean(fractions))});
     jobs.add(task);
     try{results[n]=await done}finally{jobs.delete(task)}
   }
 }
 try{await Promise.all(Array.from({length:workers},consume))}
 catch(err){
   stopped=true;
   await Promise.all([...jobs].map(t=>t.terminate()));
   throw err;
 }
 return merge(results,params);
}
module.exports={plan,repeat,worker,merge,seeds,critical};
