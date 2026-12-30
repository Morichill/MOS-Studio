#!/usr/bin/env node
"use strict";
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {Worker,isMainThread,workerData}=require("node:worker_threads");
const {solve,options}=require("../src/march.js");
const audit=require("./wang-analysis.cjs");
const dir=path.join(__dirname,"../.build/march");
const basic={end:360,dr:.18,dz:.8,nt:24};
const feedback={...basic,bidirectional:true};
const survey={...feedback,dr:.22,dz:1.2,nt:16};
const closed={...feedback,selfConsistent:true};
const intermediate={...closed,dz:.5,dr:.135,nt:36};
const series={
 base:basic,short:{...basic,end:310.4},middle:{...basic,end:320},long:{...basic,end:400},
 impact:{...basic,impact:1},matched:{...basic,mode:"matched"},
 z:{...basic,dz:.4},r:{...basic,dr:.12},t:{...basic,nt:48},
 joint:{...basic,dr:.12,dz:.4,nt:48},
 figure4:{...basic,ps:10},noSeed:{...basic,A:0,ps:10},seed:{...basic,B:0,ps:10},
 impactFine:{...basic,impact:1,dr:.12,dz:.4,nt:48},
 wider:{...basic,outer:120},
 echo:feedback,echoZ:{...feedback,dz:.4},echoR:{...feedback,dr:.12},echoT:{...feedback,nt:48},
 echoJoint:{...feedback,dz:.4,dr:.12,nt:48},echoFlight:{...feedback,returnFs:8},
 echoLong:{...feedback,end:400},
 echoPilot:survey,echoFig4:{...survey,ps:10},
 closed,closedJoint:{...closed,dz:.4,dr:.12,nt:48},closedFig4:{...closed,ps:10},
 closedZ:{...closed,dz:.4},closedR:{...closed,dr:.12},closedT:{...closed,nt:48},
 closedLong:{...closed,end:400},
 closedMid:intermediate,closedFig4Mid:{...intermediate,ps:10}
};
for(const delay of [-10,-4,-2,0,2,4,10]){
 series["dt"+delay]={...basic,B:700,delay};
 series["back"+delay]={...survey,B:700,delay};
}
for(let delay=-10;delay<=10;delay+=2){
 series["site"+delay]={...survey,selfConsistent:true,ps:10,B:700,delay};
}
function calculate(name,settings){
 const start=Date.now();
 const file=path.join(dir,name);
 const result=solve(settings,(s,total)=>fs.writeFileSync(file+".log",[s,total,Date.now()-start].join(" ")));
 fs.writeFileSync(file+".json.tmp",JSON.stringify({name,...result}));
 fs.renameSync(file+".json.tmp",file+".json");
 const v=result.summary;
 console.log(name,v.Tmax_K,v.zT_um,v.Hratio,v.balance,(Date.now()-start)/1000+" s");
}
function validate(row,name){
 const expected=options(series[name]);
 const {summary:v,profile}=row;
 if(row.name!==name||!v||!Array.isArray(profile)||profile.length!==v.nz||
   Object.keys(expected).some(k=>v[k]!==expected[k])||!Number.isFinite(v.balance)||
   !(v.balance>=0&&v.balance<audit.limits.balance)||!(v.Hratio>0&&v.Tmax_K>300)||
   !(v.zT_um>0&&v.zT_um<v.end)||
   profile.some((u,i)=>!(u.dz_um>0&&u.z_um>0&&u.z_um<v.end&&
       (!i||u.z_um>profile[i-1].z_um)&&u.T_K>=300&&u.onAxis_K>=300&&
       u.H_J_cm3>=0&&u.dose_J_cm3>=0&&u.axisDose_J_cm3>=0))||
   Math.abs(profile.at(-1).z_um+.5*profile.at(-1).dz_um-v.end)>1e-7||
   (v.bidirectional&&!(v.iterations>0&&v.defect>=0&&v.defect<1e-6&&v.reflected_pJ>=0&&v.stored_pJ>=0)))
   throw Error("Inconsistent march result: "+name);
 const peak=profile.reduce((a,b)=>a.T_K>b.T_K?a:b);
 if(Math.abs(peak.T_K-v.Tmax_K)>1e-7||Math.abs(peak.z_um-v.zT_um)>1e-7)
   throw Error("Inconsistent profile: "+name);
 return {name,...v,wide:+v.wide,vector:+v.vector,bidirectional:+v.bidirectional,selfConsistent:+v.selfConsistent};
}
function collect(){
 const {csv}=require("../src/experiment.js");
 const profiles=[],axes=new Map(),data=Object.keys(series).map(name=>{
   const row=JSON.parse(fs.readFileSync(path.join(dir,name+".json"),"utf8"));
   const summary=validate(row,name);
   axes.set(name,row.profile);
   for(const v of row.profile)profiles.push({name,...v});
   return summary;
 });
 const by=Object.fromEntries(data.map(v=>[v.name,v]));
 const errors=audit.pairs.map(([a,b])=>audit.compare(by[a],by[b]));
 const norms=audit.pairs.flatMap(([a,b])=>audit.norms(a,b,axes.get(a),axes.get(b)));
 const tables={"march33":data,"march33-axis":profiles,"march33-errors":errors,"march33-norms":norms,"record33":audit.records()};
 for(const [name,rows] of Object.entries(tables)){
   const file=path.join(__dirname,"../data",name+".csv");
   fs.writeFileSync(file+".tmp",csv(rows)+"\r\n");
   fs.renameSync(file+".tmp",file);
 }
 console.table(errors);
}
async function batch(names){
 if(new Set(names).size!==names.length||names.some(n=>!Object.hasOwn(series,n)))throw Error("Unknown or duplicate case");
 const jobs=Number(process.env.MOS_JOBS||Math.min(3,os.availableParallelism()));
 if(!(Number.isInteger(jobs)&&jobs>=1&&jobs<=8))throw Error("MOS_JOBS 1..8");
 let next=0;
 async function worker(){
   while(next<names.length){
     const name=names[next++];
     await new Promise((resolve,reject)=>{
       const w=new Worker(__filename,{workerData:{name,settings:series[name]}});
       w.once("error",reject).once("exit",code=>code?reject(Error(name+" failed")):resolve());
     });
   }
 }
 await Promise.all(Array.from({length:Math.min(names.length,jobs)},worker));
}
async function main(args){
 fs.mkdirSync(dir,{recursive:true});
 if(args[0]==="--input"){
   if(args.length!==2)throw Error("--input <JSON file>");
   return calculate("custom",options(JSON.parse(fs.readFileSync(args[1],"utf8"))));
 }
 if(args[0]==="--list")return console.log(Object.keys(series).join(" "));
 if(args[0]==="--collect")return collect();
 return batch(args.length?args:Object.keys(series));
}
if(!isMainThread&&require.main===module)calculate(workerData.name,workerData.settings);
else if(require.main===module)main(process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1});
module.exports={series,batch,validate,collect};
