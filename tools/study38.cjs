"use strict";
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {Worker,isMainThread,parentPort}=require("node:worker_threads");
const {cases,sets,cut_ps}=require("./cases38.cjs"),E=require("../src/emc.js");
const dir=path.resolve(__dirname,"../.build/emc38");
// A missing, interrupted or incompatible result is never used as a seed.
// The version string identifies the carrier and field update rules.
const solver="EMC-38.1";
function cuts(name){
 if(sets.tail.includes(name))return cut_ps;
 if(sets.density.includes(name))return [20];
 return null;
}
function load(name){
 const file=path.join(dir,name+".json");
 if(!fs.existsSync(file))return null;
 const data=JSON.parse(fs.readFileSync(file,"utf8"));
 // Prior checkpoints used an unscaled phonon operator for both signs.
 // The legacy operator is explicit, self-consistent and has a unit hole rate.
 if(data.solver==="EMC-38.1"&&!Object.hasOwn(data.config.emc,"snapshot_ps"))data.config=E.settings(data.config);
 if(data.solver!==solver||JSON.stringify(data.config)!==JSON.stringify(E.settings(cases[name]))||
    (cuts(name)&&JSON.stringify(data.branches?.map(x=>x.summary.handoff_ps))!==JSON.stringify(cuts(name))))
   throw Error("Incompatible checkpoint for "+name);
 return data;
}
function execute(name){
 const start=Date.now(),file=path.join(dir,name);
 function progress(v){
   if(v<1)fs.writeFileSync(file+".progress",JSON.stringify([v,(Date.now()-start)/1000]));
 }
 const result=cuts(name)?require("../src/relax.js").branches(cases[name],cuts(name),{},progress):
   E.simulate(cases[name],progress);
 const r=result.summary;
 if(r.kcl_mA>1e-6||r.errorParticles>1e-3||r.errorKinetic_eV>1e-3||r.load_mA>1e-7||
    !Number.isFinite(r.peak_mA))throw Error("Failed a conservation check for "+name);
 const seconds=(Date.now()-start)/1000;
 fs.writeFileSync(file+".tmp",JSON.stringify({solver,seconds,...result}));
 fs.renameSync(file+".tmp",file+".json");
 fs.unlinkSync(file+".progress");
 return {name,seconds,peak:r.peak_mA,dc:r.dc_mA,time:r.peak_ps};
}
function batch(args){
 fs.mkdirSync(dir,{recursive:true});
 const names=[...new Set((args.length?args:["release"]).flatMap(k=>Object.hasOwn(sets,k)?sets[k]:[k]))];
 const jobs=Number(process.env.MOS_JOBS||Math.min(os.availableParallelism(),4));
 if(!Number.isInteger(jobs)||jobs<1||jobs>8||names.some(k=>!Object.hasOwn(cases,k)))
   throw Error("Invalid EMC experiment or worker count");
 const pending=names.filter(name=>!load(name));
 console.log("requested",names.length,"pending",pending.length,"workers",jobs);
 let cursor=0;
 function worker(){
   const w=new Worker(__filename);
   function submit(){
     if(cursor>=pending.length){w.postMessage(null);return}
     const name=pending[cursor++];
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
 for(let i=0;i<Math.min(pending.length,jobs);i++)worker();
}
if(!isMainThread)parentPort.on("message",name=>{
 if(name===null){parentPort.close();return}
 try{parentPort.postMessage(execute(name))}
 catch(error){parentPort.postMessage({name,error:error.stack})}
});
else if(require.main===module)batch(process.argv.slice(2));
module.exports={dir,load,batch,execute,solver,cuts};
