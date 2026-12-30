"use strict";
const fs=require("node:fs");
const path=require("node:path");
const {Worker,isMainThread,workerData,parentPort}=require("node:worker_threads");
const X=require("../src/experiment.js");
const {localize}=require("../src/localization.js");
const L=globalThis.Laser;
const cases={
 reference:{}, radial:{gridR:4}, material2:{gridT:2}, material4:{gridT:4},
 optical2:{opticalTicks:2}, axial:{gridZ:2,pumpDiffraction:4},
 joint:{gridZ:2,gridR:4,gridT:2,pumpDiffraction:4},
 pade:{gridR:4,pumpPade:true,pumpDiffraction:4},
 window:{gridT:2,pumpSpan:19.2}
};
for(const delayB of [-10,-4,-2,0,2,4,10])cases["delay"+delayB]={energyB:700,delayB};
const smoke=isMainThread?process.argv[2]==="--smoke":workerData.smoke;
const folder=path.resolve(__dirname,smoke?"../.build/strong-smoke":"../.build/strong");
const params=name=>({...L.preset("wangPupil"),pumpRadial4:true,pumpDiffraction:8,gridR:3,...cases[name]});
function calculate(name){
 const p=params(name);
 if(smoke)Object.assign(p,{focus:5,focusB:5,probeZ:5,pumpSpan:2,depth:10,
   widthB:.4,delayB:.1,chirpB:0,energy:.01,energyB:.02,tail:3,gridR:1,pumpDiffraction:1});
 let last=-1;
 const log=path.join(folder,name+".log");
 fs.writeFileSync(log,"");
 const r=X.run(p,(_,f)=>{
   const progress=f==null?100:Math.floor(f*20)*5;
   if(progress>last){
     fs.appendFileSync(log,new Date().toISOString()+" "+progress+"%\n");
     parentPort.postMessage({progress});
     last=progress;
   }
 });
 const s=X.summary(r),h=localize(r.g,r.field.tMax),u=localize(r.g,r.field.absorbed);
 const row={name,delay_ps:p.delayB,A_nJ:p.energy,B_nJ:p.energyB,gridZ:p.gridZ,gridR:p.gridR,
   gridT:p.gridT,opticalTicks:p.opticalTicks,substeps:p.pumpDiffraction,
   nz:s.pumpZCells,nr:s.pumpRCells,step_fs:s.pumpStep_fs,materialSteps:r.signal.length-1,
   absorbed_nJ:s.absorbed_nJ,reflected_nJ:r.pair.reflected*1e9,TPA_nJ:s.TPA_nJ,
   nMax_cm3:s.nMax_cm3,Tmax_K:s.Tmax_K,zT_um:r.peaks.tMax.z,rT_um:r.peaks.tMax.r,
   heatCenter_um:h.center_um,heatQ10_um:h.q10_um,heatQ50_um:h.q50_um,heatQ90_um:h.q90_um,
   coreAbs_nJ:u.integral*1e15,coreCenter_um:u.center_um,coreQ50_um:u.q50_um,
   Hmax_J_cm3:s.hPeak_J_cm3,Hratio:s.hPeak_J_cm3/r.fusion.onset,
   Vformal_um3:s.aFormal_um3,Vvalid_um3:s.aResidual_um3,lag:s.pumpLag,phase:r.phase.wave.maxPhaseStep,
   edge:r.phase.wave.edgeFraction,status:r.status,flags:s.flags,balance:Math.max(...Object.values(r.check))};
 if(!(row.balance<1e-6&&Number.isFinite(row.Hratio)))throw Error("Invalid result: "+name);
 return row;
}
async function run(){
 const requested=process.argv.slice(2);
 if(requested[0]==="--collect"||requested[0]==="--checkpoint"){
   const names=Object.keys(cases).filter(name=>requested[0]==="--collect"||fs.existsSync(path.join(folder,name+".json")));
   const rows=names.map(name=>JSON.parse(fs.readFileSync(path.join(folder,name+".json"),"utf8")));
   if(!rows.length)throw Error("No completed results");
   if(rows.some((v,i)=>v.name!==names[i]))throw Error("Wrong checkpoint name");
   return publish(rows);
 }
 const names=smoke?["reference","optical2"]:requested.length?requested:Object.keys(cases);
 if(!names.every(n=>Object.hasOwn(cases,n))||new Set(names).size!==names.length)throw Error("Invalid or repeated case.");
 const jobs=Number(process.env.MOS_JOBS||2);
 if(!Number.isInteger(jobs)||jobs<1||jobs>12)throw Error("MOS_JOBS expects 1…12.");
 fs.mkdirSync(folder,{recursive:true});
 let next=0;
 const results=[];
 async function processQueue(){
   while(next<names.length){
     const i=next++,name=names[i];
     const row=await new Promise((resolve,reject)=>{
       const worker=new Worker(__filename,{workerData:{name,smoke}});
       let completed=false;
       worker.on("message",row=>{
         if(row.progress!=null){console.log(name,row.progress+"%");return}
         completed=true;resolve(row);
       });
       worker.on("error",reject);
       worker.once("exit",code=>{if(code!==0||!completed)reject(Error(name+" failed: "+code))});
     });
     results[i]=row;
     const file=path.join(folder,name+".json");
     fs.writeFileSync(file+".tmp",JSON.stringify(row,null,2));
     fs.renameSync(file+".tmp",file);
     console.log(name,"done",row.Tmax_K,row.zT_um);
   }
 }
 await Promise.all(Array.from({length:Math.min(jobs,names.length)},processQueue));
 if(smoke){
   if(results[0].name!=="reference"||results[1].name!=="optical2"||
     Math.abs(results[0].step_fs/results[1].step_fs-2)>1e-12)throw Error("Worker result mismatch");
   console.log("Independent material and optical clocks passed.");
 }else if(!requested.length)publish(results);
}
function publish(results){
   const output=results.map(row=>{
     const name=row.name,p=params(name);
     const grid=L.mesh(p,L.beam(p));
     if(!Object.hasOwn(cases,name)||!(row.balance<1e-6&&row.Hratio>0)||row.delay_ps!==p.delayB||
       row.B_nJ!==p.energyB||row.A_nJ!==p.energy||row.gridT!==p.gridT||row.substeps!==p.pumpDiffraction||
       row.nz!==grid.pump.sizes.length||row.nr!==grid.nr||Math.abs(row.step_fs-grid.pump.tick*1e15)>1e-10||
       (row.status===3&&row.Vvalid_um3!=null)||
       !(row.heatQ10_um<=row.heatQ50_um&&row.heatQ50_um<=row.heatQ90_um)||
       row.gridZ!==p.gridZ||row.gridR!==p.gridR||row.opticalTicks!==p.opticalTicks)
       throw Error("Inconsistent row: "+name);
     return {...row,pade:+p.pumpPade,right_um:grid.pump.right*1e6};
   });
   const file=path.resolve(__dirname,"../data/strong32.csv");
   fs.writeFileSync(file+".tmp",X.csv(output)+"\r\n");
   fs.renameSync(file+".tmp",file);
   const pending=Object.keys(cases).filter(name=>!output.some(v=>v.name===name));
   fs.writeFileSync(path.join(path.dirname(file),"strong32-status.json"),JSON.stringify({
     planned:Object.keys(cases),completed:output.map(v=>v.name),pending
   },null,2)+"\n");
   console.log({completed:output.length,pending});
}
module.exports={cases,params};
if(!isMainThread)parentPort.postMessage(calculate(workerData.name));
else if(require.main===module)run().catch(error=>{console.error(error);process.exitCode=1});
