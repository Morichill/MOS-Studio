"use strict";
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {Worker,workerData,isMainThread}=require("node:worker_threads");
const {solve,options}=require("../src/march.js");
const {runs:base}=require("./exposure34.cjs");
const I=require("../src/incubation.js");
const S=require("../src/screening.js");
const dir=path.resolve(__dirname,"../.build/dense35");
const dynamic={mode:"dynamic"};
const runs={seed:{...base.Aonly,plasma:dynamic},positive:{...base.positive,plasma:dynamic},
  single:{...base.Bonly,plasma:dynamic},reference:{...base.reference,plasma:dynamic},
  referenceStatic:{...base.reference,plasma:{mode:"static"}},
  mass:{...base.positive,plasma:{mode:"mass"}},drag:{...base.positive,plasma:{mode:"drag"}},
  static:{...base.positive,plasma:{mode:"static"}},
  control:base.Aonly,cold:{...base.positive,plasma:{...dynamic,theta_eV:.026}},
  fast:{...base.positive,plasma:{...dynamic,background_fs:.5}},
  slow:{...base.pairWeak,plasma:dynamic},
  ...Object.fromEntries(Array.from({length:11},(_,i)=>{
    const name="site"+(2*i-10);
    return [name,{...base[name],plasma:dynamic}];
  }))};
function probe(g,n,time,material){
 const rows=[];
 for(let i=0;i<g.nz;i++){
   let depth=0,phase=0,count=0,peak=0;
   for(let j=0;j<g.nr;j++){
     const v=n[i*g.nr+j],a=material.lookup(v);
     const re=3.4757**2-a[0],im=a[1],nr=Math.sqrt(.5*(Math.hypot(re,im)+re)),ni=im/(2*nr);
     const d=2*(g.R[j+1]-g.R[j]);
     depth+=4*Math.PI*ni*d/1550e-9;phase+=2*Math.PI*(nr-3.4757)*d/1550e-9;
     count+=v*d;peak=Math.max(peak,v);
   }
   rows.push({time_ps:time,z_um:g.z[i]*1e6,nPeak_cm3:peak*1e-6,column_cm2:count*1e-4,
       depth,phase_rad:phase,transmission:Math.exp(-depth)});
 }
 return rows;
}
function calculate(input,progress){
 const o=options(input),track=I.tracker(),trace=[],snapshots=[],sample=o.B===0,planes=[];
 const laws=sample?[S.make({mode:"wang"}),S.make(dynamic)]:[];
 let prior,peak=0,where=0,timeN=0,atH=0,hPeak=0,energy=0,core=0,focal=0,stored=0;
 function observe(step){
   const {n,dt,g,s,H,hot,absorbed,Eg,time}=step;
   track.observe(step);
   let N=0,h=0,zN=0,zH=0;
   for(let a=0;a<g.k;a++){
     if(n[a]>N){N=n[a];zN=a}
     if(H[a]>h){h=H[a];zH=a}
   }
   if(N>peak){peak=N;where=zN;timeN=time}
   if(h>hPeak){hPeak=h;atH=zH}
   if(sample){
     for(const target of [10,20]){
       const t0=time-dt*1e12;
       if(t0<target-1e-9&&time>=target-1e-9){
         const fraction=(target-t0)/(dt*1e12);
         const at=Float64Array.from(n,(v,a)=>prior[a]+fraction*(v-prior[a]));
         if(o.bands)planes.push({time:target,z:Array.from(g.z,x=>x*1e6),
            R:Array.from(g.R,x=>x*1e6),n:Array.from(at,x=>x*1e-6)});
         for(const [j,law] of laws.entries())for(const row of probe(g,at,target,law))
           snapshots.push({probe:j?"dynamic":"wang",...row});
       }
     }
     if(time<20)prior=n.slice();
   }
   trace.push({time_ps:time,dt_ps:dt*1e12,nPeak_cm3:N*1e-6,zN_um:g.z[(zN/g.nr)|0]*1e6,
     Hmax_J_cm3:h*1e-6,zH_um:g.z[(zH/g.nr)|0]*1e6});
   if(time>=Math.max(o.delay+2*o.ps,2*o.fs*.001)+o.tail-1e-9){
     energy=core=focal=stored=0;
     for(let a=0;a<g.k;a++){
       const du=absorbed[a]*g.volume[a]*1e9;
       energy+=du;stored+=(hot[a]+(step.pairEnergy?.[a]??n[a]*Eg)+H[a])*g.volume[a]*1e9;
       if(g.radius[a%g.nr]<1e-6){core+=du;if(Math.abs(g.z[(a/g.nr)|0]-300e-6)<5e-6)focal+=du}
     }
   }
 }
 const {summary:v,profile}=solve(input,progress,{observe});
 const maxDose=Math.max(...profile.map(r=>r.dose_J_cm3));
 if(Math.abs(energy/v.absorbed_nJ-1)>1e-6||Math.abs(stored/energy-1)>1e-6||
    !(v.defect<1e-6&&v.balance<1e-6&&v.residual<1e-6)||trace.length!==v.steps||
    (sample&&snapshots.length!==4*v.nz))throw Error("Invalid dense plasma run");
 return {summary:v,profile,trace,snapshots,nonthermal:track.result(),...(planes.length?{planes}:{}),
   detail:{dose_J_cm3:maxDose,H_J_cm3:hPeak*1e-6,energy_nJ:energy,stored_nJ:stored,core_nJ:core,
   focal_nJ:focal,zN_um:profile[(where/v.nr)|0].z_um,timeN_ps:timeN,hotCell:atH,peakCell:where}};
}
function execute(name,{runs,dir}){
 const start=Date.now(),file=path.join(dir,name);
 const data=calculate(runs[name],(s,t)=>fs.writeFileSync(file+".log",[s,t,Date.now()-start].join(" ")));
 fs.writeFileSync(file+".tmp",JSON.stringify(data));
 fs.renameSync(file+".tmp",file+".json");
 console.log(name,data.summary.Tmax_K,data.summary.nMax_cm3,data.detail.focal_nJ,(Date.now()-start)/1000);
}
async function batch(args,{runs,dir},filename){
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
       new Worker(filename,{workerData:name}).once("error",fail).once("exit",v=>v?fail(Error(name)):ok());
     });
   }
 }
 await Promise.all(Array.from({length:Math.min(names.length,jobs)},worker));
}
function run(study,filename){
 if(!isMainThread)execute(workerData,study);
 else batch(process.argv.slice(2),study,filename).catch(e=>{console.error(e);process.exitCode=1});
}
module.exports={runs,dir,probe,calculate,run};
if(require.main===module)run(module.exports,__filename);
