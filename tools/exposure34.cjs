"use strict";
// Non-invasive instrumentation of the same two-way solver. Includes
// cylindrical volume elements, not just the hottest voxel in each plane.
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {Worker,isMainThread,workerData}=require("node:worker_threads");
const {series}=require("./march.cjs");
const {solve}=require("../src/march.js");
const dir=path.join(__dirname,"../.build/exposure34");
const survey={...series.site0,delay:20,B:400};
const runs={positive:survey,reference:series.closedFig4,
 ...Object.fromEntries(Array.from({length:11},(_,i)=>["site"+(2*i-10),series["site"+(2*i-10)]])),
 Aonly:{...survey,B:0},Bonly:{...survey,A:0},B700:{...survey,A:0,B:700},
 Aweak:{...survey,B:0,gammaPair:1.7e-10},pairWeak:{...survey,gammaPair:1.7e-10},
 Azero:{...survey,B:0,gammaPair:0},pairZero:{...survey,gammaPair:0}};
function exposure(settings,progress){
 let cells,trace=[],sampled=false,axis=[],prior;
 function observe({g,s,time,dt,light,n,H,hot,dN,absorbed,Eg,heat,powerA,powerB}){
   if(s===1){
     cells=Array.from({length:g.k},(_,a)=>({a,V_um3:g.volume[a]*1e18,z_um:g.z[(a/g.nr)|0]*1e6,
       r_um:g.radius[a%g.nr]*1e6,nPeak_cm3:0,tN_ps:0,H_J_cm3:0,tH_ps:0,
       hotPeak_J_cm3:0,elecPeak_J_cm3:0,totalPeak_J_cm3:0,dose_J_cm3:0,pairs_cm3:0,
       Tfinal_K:300,nFinal_cm3:0}));
   }
   const sample=settings.B===0&&!sampled&&time>=20-1e-10;
   if(sample)sampled=true;
   if(light&&probe.integrated){
     const row={time_ps:time,dt_ps:dt*1e12,values:[]};
     for(let i=0;i<g.nz;i++){
       const a=i*g.nr;
       row.values.push(settings.A===0?probe.integrated[a]*1e-4:n[a]*1e-6);
     }
     axis.push(row);
   }
   let carriers=0,mobile=0,lattice=0,deposit=0,core=0,focal=0,at=0,peakN=0,peakH=0;
   for(let a=0;a<g.k;a++){
     const v=cells[a],dn=n[a]*1e-6,h=H[a]*1e-6,e=hot[a]*1e-6,u=absorbed[a]*1e-6;
     if(sample){
       const fraction=Math.min(1,Math.max(0,(time-20)/(dt*1e12)));
       v.nAt20_cm3=dn+(prior[a]-dn)*fraction;
     }
     if(dn>v.nPeak_cm3){v.nPeak_cm3=dn;v.tN_ps=time}
     if(h>v.H_J_cm3){v.H_J_cm3=h;v.tH_ps=time}
     v.hotPeak_J_cm3=Math.max(v.hotPeak_J_cm3,e);
     v.elecPeak_J_cm3=Math.max(v.elecPeak_J_cm3,e+dn*Eg);
     v.totalPeak_J_cm3=Math.max(v.totalPeak_J_cm3,h+e+dn*Eg);
     v.pairs_cm3+=dN[a]*1e-6;
     v.dose_J_cm3=u;v.Tfinal_K=heat[a]+300;v.nFinal_cm3=dn;
     const scale=v.V_um3*.001;
     carriers+=dn*Eg*scale;mobile+=e*scale;lattice+=h*scale;deposit+=u*scale;
     if(v.r_um<1)core+=u*scale;
     if(v.r_um<1&&Math.abs(v.z_um-300)<5)focal+=u*scale;
     if(h>peakH){peakH=h;at=a}
     peakN=Math.max(peakN,dn);
   }
   if(settings.B===0&&!sampled&&light&&time>17)prior=Float64Array.from(n,x=>x*1e-6);
   trace.push({time_ps:time,dt_ps:dt*1e12,light:+light,powerA_W:powerA,powerB_W:powerB,
     carriers_nJ:carriers,hot_nJ:mobile,lattice_nJ:lattice,absorbed_nJ:deposit,
     core_nJ:core,focal_nJ:focal,nPeak_cm3:peakN,Hmax_J_cm3:peakH,zH_um:cells[at].z_um});
 }
 const probe={observe,trackFluence:settings.A===0||settings.B===0};
 const {summary}=solve(settings,progress,probe);
 if(probe.integrated)for(const v of cells)v.F_J_cm2=probe.integrated[v.a]*1e-4;
 return {summary,trace,cells,axis};
}
function execute(name){
 const start=Date.now(),file=path.join(dir,name);
 const {summary,trace,cells,axis}=exposure(runs[name],(s,t)=>fs.writeFileSync(file+".log",[s,t,Date.now()-start].join(" ")));
 const data=Buffer.from(JSON.stringify({summary,trace,cells,axis}));
 fs.writeFileSync(file+".tmp",require("node:zlib").gzipSync(data,{level:1}));
 fs.renameSync(file+".tmp",file+".json.gz");
 console.log(name,summary.Tmax_K,summary.nMax_cm3,(Date.now()-start)/1000);
}
function read(name){
 if(!Object.hasOwn(runs,name))throw Error("Unknown run");
 return JSON.parse(require("node:zlib").gunzipSync(fs.readFileSync(path.join(dir,name+".json.gz"))));
}
async function batch(args){
 fs.mkdirSync(dir,{recursive:true});
 const names=args.length?args:Object.keys(runs);
 const jobs=Number(process.env.MOS_JOBS||Math.min(os.availableParallelism(),2));
 if(!Number.isInteger(jobs)||jobs<1||jobs>6||names.some(k=>!Object.hasOwn(runs,k))||new Set(names).size!==names.length)
   throw Error("Invalid case or number of workers");
 let next=0;
 async function worker(){
   while(next<names.length){
     const name=names[next++];
     await new Promise((ok,fail)=>{
       new Worker(__filename,{workerData:name}).once("error",fail).once("exit",v=>v?fail(Error(name)):ok());
     });
   }
 }
 await Promise.all(Array.from({length:Math.min(names.length,jobs)},worker));
}
module.exports={exposure,read,runs,dir};
if(!isMainThread&&require.main===module)execute(workerData);
else if(require.main===module)batch(process.argv.slice(2)).catch(e=>{console.error(e);process.exitCode=1});
