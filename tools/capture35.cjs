"use strict";
// Save two transverse object states from the same A-only calculation. The
// solver continues through the tail so the final energy check also runs.
const fs=require("node:fs"),path=require("node:path");
const X=require("./dense35.cjs"),{solve}=require("../src/march.js");
const file=path.join(X.dir,"object.json");
function capture(){
 fs.mkdirSync(X.dir,{recursive:true});
 let previous,planes=[];
 const observe=({n,g,dt,time})=>{
    if(time-dt*1e12>20)return;
    const left=time-dt*1e12;
    for(const t of [10,20]){
      if(left<t-1e-9&&time>=t-1e-9){
        const u=(t-left)/(dt*1e12);
        planes.push({time:t,z:Array.from(g.z,x=>x*1e6),R:Array.from(g.R,x=>x*1e6),
           n:Array.from(n,(x,k)=>(previous[k]+u*(x-previous[k]))*1e-6)});
      }
    }
    previous=n.slice();
 };
 const start=Date.now();
 const {summary}=solve(X.runs.seed,(i,j)=>fs.writeFileSync(path.join(X.dir,"object.log"),[i,j,Date.now()-start].join(" ")),{observe});
 if(planes.length!==2||summary.balance>1e-6)throw Error("Invalid probe capture");
 fs.writeFileSync(file+".tmp",JSON.stringify({summary,planes}));fs.renameSync(file+".tmp",file);
 console.log(summary.nMax_cm3,summary.balance,planes.length);
}
if(require.main===module)capture();
module.exports={file};
