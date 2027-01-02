"use strict";
// Operational tolerances for the cooled column. Never promote a zero
// crossing into a robust processing window based on mesh error alone.
const read=require("./study-table.cjs"),{write}=require("./study41.cjs");
const tolerances=Object.freeze({
 peak_K:3,peak_um:.03,removed_pct:.5,share_pct:.5,atomPpmN:.25,atomPpmP:.25,delta_mV:.01
});
function compare(first,last,experiment){
 const r={experiment,first:first.refinement,last:last.refinement};
 let enough=true;
 for(const [key,t] of Object.entries(tolerances)){
   const d=Math.abs(last[key]-first[key]);
   if(!Number.isFinite(d))throw Error("Missing observable "+key);
   r[key]=d;
   if(d>t)enough=false;
 }
 const stable=[first,last].every(x=>x.selective&&x.atomPpmN>0&&x.atomPpmP>0&&x.delta_mV<0);
 return {...r,within:+enough,bothSelective:+stable};
}
function summary(){
 const data=read("meshDetails44",11),hot=read("hot44",5).slice(1);
 const results=[];
 for(const [label,rows] of [["base",data],["hot",hot]]){
   for(const [a,b] of [[0,1],[1,2],[2,3],[1,3]])results.push(compare(rows[a],rows[b],label));
 }
 for(const r of data.slice(4))results.push(compare(r.name==="time8"?data.find(x=>x.name==="time"):data[1],r,r.name));
 write("changes44",results);
 for(const r of results)console.log(r.experiment,r.first,r.last,r.within,r.removed_pct,r.atomPpmN,r.delta_mV);
}
if(require.main===module)summary();
module.exports={compare,tolerances,summary};
