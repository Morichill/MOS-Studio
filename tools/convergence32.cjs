"use strict";
// Compare like for like. An equal time step on the field queue does not
// guarantee equal spatial operators or simultaneous material updates.
const limits=Object.freeze({energy:.02,peak:.05,location:1,balance:1e-6});
function compare(a,b){
 if(a.delay_ps!==b.delay_ps||a.A_nJ!==b.A_nJ||a.B_nJ!==b.B_nJ)
   throw Error("Incompatible pulses");
 const absorption=Math.abs(a.absorbed_nJ/b.absorbed_nJ-1);
 const temperature=Math.abs((a.Tmax_K-300)/(b.Tmax_K-300)-1);
 const peak=Math.abs(a.zT_um-b.zT_um);
 const center=Math.abs(a.heatCenter_um-b.heatCenter_um);
 const median=Math.abs(a.heatQ50_um-b.heatQ50_um);
 const location=Math.max(peak,center,median);
 const balanced=Math.max(a.balance,b.balance)<limits.balance;
 const metricsPass=balanced&&absorption<=limits.energy&&temperature<=limits.peak&&location<=limits.location;
 const admissible=metricsPass&&a.status<3&&b.status<3;
 return {coarse:a.name,fine:b.name,absorption,temperature,peak,center,median,balanced,metricsPass,admissible};
}
function differences(rows){
 const byName=new Map(rows.map(v=>[v.name,v]));
 return [["reference","material2"],["material2","material4"],["reference","optical2"],
   ["optical2","axial"],["reference","radial"],["radial","pade"],["reference","joint"],
   ["axial","joint"],["material2","window"]].filter(pair=>pair.every(v=>byName.has(v)))
     .map(([a,b])=>compare(byName.get(a),byName.get(b)));
}
function writing(row){
 if(row.status>=3||!(row.balance<limits.balance)||row.Vvalid_um3==null)return null;
 return row.Vvalid_um3>0;
}
function suppression(rows,centers=[-4,-2]){
 const positive=rows.find(v=>v.name==="reference");
 if(!positive||writing(positive)!==true)return null;
 const at=delay=>rows.find(v=>v.delay_ps===delay&&v.B_nJ===700);
 const pair=[-10,10,...centers].map(at);
 if(pair.some(v=>!v||writing(v)===null))return null;
 const [left,right,...core]=pair.map(writing);
 if(!(left&&right))return null;
 return core.every(v=>!v);
}
module.exports={limits,compare,differences,writing,suppression};
if(require.main===module){
 const status=require("../data/strong32-status.json");
 const rows=require("./study-table.cjs")("strong32",status.completed.length);
 console.log("Not yet computed:",status.pending);
 console.table(differences(rows));
 console.log("Write at +20 ps",writing(rows[0]),"marks",suppression(rows),"text",suppression(rows,[0,2,4]));
}
