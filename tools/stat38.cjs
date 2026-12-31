"use strict";
const A=require("node:assert/strict");
const read=require("./study-table.cjs");
const {load}=require("./study38.cjs"),{sample,observation}=require("../src/scope.js");
const {csv}=require("../src/experiment.js"),path=require("node:path"),fs=require("node:fs");
function save(name,rows,revision=38){
 if(!rows.length)throw Error("Empty "+name);
 const head=Object.keys(rows[0]);
 for(const r of rows){
   A.deepEqual(Object.keys(r),head);
   for(const v of Object.values(r)){
     if(v===undefined||typeof v==="number"&&!Number.isFinite(v)||
       typeof v==="string"&&/[\n,]/.test(v))throw Error("Invalid cell in "+name+": "+v);
   }
 }
 fs.writeFileSync(path.resolve(__dirname,"../data/"+name+revision+".csv"),csv(rows)+"\n");
}
function get(key){
 const item=load(key);
 if(!item)throw Error("Recompute missing EMC case "+key);
 return item;
}
const mean=v=>v.reduce((a,b)=>a+b,0)/v.length;
const sd=v=>{
 const m=mean(v);
 return Math.sqrt(v.reduce((s,z)=>s+(z-m)**2,0)/(v.length-1));
};
function stats(v){
 const n=v.length;
 const {critical}=require("../src/replicas.js");
 if(!critical[n])throw Error("Unexpected sample count "+n);
 const avg=mean(v),err=sd(v),half=err*critical[n]/Math.sqrt(n);
 return {n,avg,sd:err,half,min:Math.min(...v),max:Math.max(...v)};
}
function combined(items){
 const keys=Object.keys(items[0].trace[0]);
 for(const r of items)A.equal(r.trace.length,items[0].trace.length);
 return items[0].trace.map((r,j)=>{
   const records=items.map(d=>d.trace[j]);
   for(const u of records)A.equal(u.time_ps,r.time_ps);
   const fields=Object.fromEntries(keys.map(k=>[k,mean(records.map(v=>v[k]))]));
   fields.std_mA=sd(records.map(v=>v.read_mA));
   return fields;
 });
}
function score(rows,key,target="observed_mA"){
 const dif=rows.map(r=>r[key]-r[target]),absolute=dif.map(Math.abs);
 const signed=dif.map((d,i)=>100*d/rows[i][target]);
 const relative=signed.map(Math.abs);
 return {count:rows.length,mape:mean(relative),mae:mean(absolute),
   rmse:Math.sqrt(mean(absolute.map(a=>a*a))),bias:mean(dif),maxPercent:Math.max(...relative),
   meanPercent:mean(signed),wape:100*mean(absolute)/mean(rows.map(r=>Math.abs(r[target])))};
}
const prefix=(kind,o)=>Object.fromEntries(Object.entries(o).map(([k,v])=>[kind+k,v]));
function value(trace,time,key){
 return sample(trace.map(r=>({time_ps:r.end_ps,read_mA:r[key]})),time);
}
function early(d,stop=20){
 const rows=d.trace.filter(r=>r.time_ps<=stop);
 const peak=rows.reduce((a,b)=>a.read_mA>b.read_mA?a:b);
 const first=d.trace[0].end_ps-d.trace[0].step_ps;
 const dark=d.trace.reduce((s,v)=>s+Math.max(0,Math.min(v.step_ps,stop-v.end_ps+v.step_ps))*v.darkD_mA,0)/(stop-first);
 return {peak:peak.read_mA,when:peak.time_ps,charge:value(d.trace,stop,"read_fC"),
    device:value(d.trace,stop,"source_fC"),holes:value(d.trace,stop,"deltaH"),
    dark,steps:d.summary.steps};
}
function reference(vg,vd){
 const lookup=r=>r.gate_V===vg&&r.drain_V===vd;
 const metal=read("metal37").find(lookup),measured=read("teng-bias37").find(lookup);
 const network=read("bus37").find(v=>v.name.startsWith("busrf")&&lookup(v));
 A.equal(measured.peak_mA,metal.peak_mA);A.equal(measured.peak_mA,network.measured_mA);
 return {gate_V:vg,drain_V:vd,selected:metal.selected,observed_mA:measured.peak_mA,
   observed_ps:measured.fast_ps,slow_ns:measured.slow_ns,dd_mA:metal.model_mA,dd_rc_mA:network.model_mA};
}
function outcome(items){
 const trace=combined(items);
 const obs=observation(trace);
 const individual=stats(items.map(r=>r.summary.peak_mA));
 const dc=stats(items.map(r=>r.summary.dc_mA));
 const sample=stats(items.map(r=>r.summary.read_fC));
 const n=items[0].summary;
 return {trace,metrics:{...obs,peakMean_mA:individual.avg,peakSD_mA:individual.sd,peakHalf_mA:individual.half,
   n:individual.n,dc_mA:dc.avg,dcHalf_mA:dc.half,pairs:n.pairs,read_fC:sample.avg,readHalf_fC:sample.half,
   last_mA:trace.at(-1).read_mA,meanH:mean(items.map(r=>r.summary.deltaH)),
   maxKcl_mA:Math.max(...items.map(r=>r.summary.kcl_mA))}};
}
module.exports={save,get,mean,sd,stats,combined,score,prefix,value,early,reference,outcome};
