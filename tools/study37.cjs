"use strict";
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {Worker,isMainThread,parentPort}=require("node:worker_threads");
const {cases,groups}=require("./cases37.cjs");
const M=require("../src/mos2d.js");
const dir=path.join(__dirname,"../.build/mos37");
function execute(name){
 const t=Date.now(),file=path.join(dir,name);
 const data=cases[name].fingers?require("../src/multigate.js").simulate(cases[name]):
   cases[name].axis?require("../src/layers.js").partition(cases[name]):
   cases[name].shots?require("../src/ensemble.js").ensemble(cases[name],(i,n)=>{
   if(i%8===0)fs.writeFileSync(file+".log",[i,n,Date.now()-t].join(" "));
 }):M.simulate(cases[name]);
 if(data.report?.flags.some(v=>["CHECK_HEAT_BALANCE","CHECK_BALANCE"].includes(v)))
   throw Error("Balance test failed "+JSON.stringify(data.report.transient.balance));
 fs.writeFileSync(file+".tmp",JSON.stringify(data));
 fs.renameSync(file+".tmp",file+".json");
 return {name,seconds:(Date.now()-t)/1000,charge:data.report?.transient?.ports.D.Q_fC??
   data.summary?.full_fC??data.summary?.device_fC??data.summary?.stats.QD_fC.mean,flags:data.report?.flags??data.summary?.flags??[]};
}
function batch(args){
 fs.mkdirSync(dir,{recursive:true});
 const names=args.length?args.flatMap(k=>Object.hasOwn(groups,k)?groups[k]:[k]):Object.keys(cases);
 const jobs=Number(process.env.MOS_JOBS||Math.min(os.availableParallelism(),3));
 if(!Number.isInteger(jobs)||jobs<1||jobs>8||names.some(k=>!Object.hasOwn(cases,k))||new Set(names).size!==names.length)
   throw Error("Invalid case or number of workers");
 let next=0;
 function worker(){
   const w=new Worker(__filename);
   function submit(){
     if(next>=names.length){w.postMessage(null);return}
     const name=names[next++];
     console.log("start",name,new Date().toISOString());
     w.postMessage(name);
   }
   w.on("message",result=>{
     if(result.error){console.error(result.name,result.error);process.exitCode=1}
     else console.log("done",JSON.stringify(result));
     submit();
   });
   w.once("error",err=>{console.error(err);process.exitCode=1});
   submit();
 }
 for(let i=0;i<Math.min(jobs,names.length);i++)worker();
}
if(!isMainThread)parentPort.on("message",name=>{
 if(name===null){parentPort.close();return}
 try{parentPort.postMessage(execute(name))}
 catch(e){parentPort.postMessage({name,error:e.stack})}
});
else if(require.main===module)batch(process.argv.slice(2));
module.exports={dir,batch,execute};
