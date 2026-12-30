"use strict";
// First-order probe calculation. Both single-pulse fields use the same
// annuli and axial faces. Save the overlap-weighted carrier distribution.
const fs=require("node:fs"),path=require("node:path");
const {solve}=require("../src/march.js");
const {series}=require("./march.cjs");
const {csv}=require("../src/experiment.js");
function distribution(a,b,nb=512){
 const {g,density}=a;
 if(!density||!b.fluence||g.k!==b.g.k||!g.R.every((v,i)=>v===b.g.R[i])||
    !g.Z.every((v,i)=>v===b.g.Z[i]))throw Error("Incompatible reference fields");
 const e=Array.from({length:nb},()=>({sum:0,n:0,z:0}));
 let total=0,moment=0,peak=0;
 for(const n of density)peak=Math.max(n*1e-6,peak);
 for(let i=0;i<g.k;i++){
   const n=density[i]*1e-6,w=n*b.fluence[i]*g.volume[i];
   if(w===0)continue;
   const cell=e[Math.min(nb-1,Math.floor(nb*n/peak))];
   cell.sum+=w;cell.n+=w*n;cell.z+=w*g.z[Math.floor(i/g.nr)]*1e6;
   total+=w;moment+=w*n;
 }
 if(!(total>0&&Number.isFinite(moment)))throw Error("Empty overlap");
 const histogram=e.filter(v=>v.sum>0).map(v=>({density_cm3:v.n/v.sum,weight:v.sum/total,z_um:v.z/v.sum}));
 return {peak,mean:moment/total,histogram,total};
}
function run(name){
 const ensemble={...series[name],ps:10},a={},b={},high={};
 const s=solve({...ensemble,B:0},undefined,a).summary;
 const t=solve({...ensemble,A:0},undefined,b).summary;
 const o=distribution(a,b);
 const file=path.join(__dirname,"../data/overlap33-"+name+".csv");
 fs.writeFileSync(file, csv(o.histogram.map(r=>({...r,peak_cm3:o.peak,mean_cm3:o.mean,
   seedT_K:s.Tmax_K,bareT_K:t.Tmax_K,seed_balance:s.balance,bare_balance:t.balance})))+"\r\n");
 console.log(name,o.peak,o.mean,s.Tmax_K,t.Tmax_K);
 const highRun=solve({...ensemble,A:0,B:700},undefined,high).summary;
 const u=distribution(a,high),ratio=(u.total/700)/(o.total/400);
 const highFile=path.join(__dirname,"../data/overlap33-"+name+"-700.csv");
 fs.writeFileSync(highFile,csv(u.histogram.map(r=>({...r,mean_cm3:u.mean,relative:ratio,
   bareT_K:highRun.Tmax_K,bare_balance:highRun.balance})))+"\r\n");
 console.log(name,"700 nJ",u.mean,ratio,highRun.Tmax_K);
}
if(require.main===module)for(const name of ["base","joint"])run(name);
module.exports={distribution};
