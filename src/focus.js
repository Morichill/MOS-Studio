"use strict";
// Optical depth targeting. The objective uses generated pairs in Si, never
// an assumed write/no-write label. Rectangular FV intersections are weighted.
const J=require("./junction.js"),I=require("./illumination.js"),M=require("./mos2d.js");
function profile(g,p,opt,target){
 let total=0,sum=0,inside=0,peak=0,peak_nm=null;
 const rows=[];
 for(let j=0;j<g.nz;j++){
   let number=0,energy=0,maximum=0,two=0;
   for(let i=0;i<g.nx;i++){
     const a=i*g.nz+j,v=p.width_um*g.area[a];
     number+=opt.pairs[a]*v;energy+=opt.dose[a]*v*.001;
     for(let k=2;k<5;k++)two+=opt.density[k][a]*v;
     maximum=Math.max(maximum,opt.pairs[a]);
   }
   const lo=g.Z[j],hi=g.Z[j+1];
   const cut=Math.max(0,Math.min(hi,target.bottom_nm)-Math.max(lo,target.top_nm))/g.dz[j];
   const amount=number/g.dz[j];
   if(amount>peak){peak=amount;peak_nm=g.z[j]}
   inside+=cut*number;sum+=g.z[j]*number;total+=number;
   rows.push({z_nm:g.z[j],dz_nm:g.dz[j],pairs:number,pairs_nm:amount,tpa:two,targetPairs:cut*number,
     cumulative:total,peak_cm3:maximum*1e18,energy_fJ:energy});
 }
 function depth(f){
   let count=0;
   for(let i=0;i<rows.length;i++){
     const n=rows[i].pairs;
     if(n&&count+n>=f*total)return g.Z[i]+g.dz[i]*(f*total-count)/n;
     count+=n;
   }
   return null;
 }
 return {rows,stats:{total,inside,share:total?inside/total:null,center_nm:total?sum/total:null,peak_nm,
   z10_nm:depth(.1),z50_nm:depth(.5),z90_nm:depth(.9)}};
}
function scan(raw){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid focus study");
 const {target,...rest}=raw;
 if(Object.hasOwn(rest,"mode"))throw Error("Mode is implicit for focus");
 const config=M.settings({...rest,mode:"optics"});
 const {device:p,light:l}=config;
 if(l.shape==="gate")throw Error("Uniform illumination of a gate has no adjustable focus");
 const g=J.makeGrid(p),t=J.checked(target,{top_nm:0,bottom_nm:10,from_um:-2,to_um:2,samples:17,
   jitter_um:0,metric:"share",which:"first"},{top_nm:[0,1e4],bottom_nm:[.1,1e4],from_um:[-1500,1500],
   to_um:[-1500,1500],samples:[2,501],jitter_um:[0,500]},
   {metric:["share","inside"],which:["first","second","both"]},"target");
 if(t.top_nm>=t.bottom_nm||t.bottom_nm>g.thickness||t.from_um>=t.to_um||!Number.isInteger(t.samples)||
    (t.which!=="first"&&!l.second))throw Error("Invalid target depth, pulse or grid");
 const points=[],memo=new Map();
 function at(z){
   const key=z.toPrecision(14);
   if(memo.has(key))return memo.get(key);
   const v={...l};
   if(t.which!=="second")v.focus_um=z;
   if(t.which!=="first")v.second={...l.second,focus_um:t.which==="second"?z:l.second.focus_um+(z-l.focus_um)};
   const light=I.settings(v);
   const opt=I.illuminate(p,g,light);
   const {stats,rows}=profile(g,p,opt,t);
   const flags=M.diagnose({...config,light},opt.report);
   const valid=stats.total>1e-8&&!flags.some(k=>k==="CHECK_STRONG_FIELD"||k==="FOCUS_OUTSIDE_PROPAGATING_CONE");
   const result={stats,rows,valid,flags,light};
   memo.set(key,result);return result;
 }
 let best=null,depth=[],chosen=null;
 for(let j=0;j<t.samples;j++){
   const focus_um=t.from_um+(t.to_um-t.from_um)*j/(t.samples-1),value=at(focus_um);
   const sides=t.jitter_um?[value,at(focus_um-t.jitter_um),at(focus_um+t.jitter_um)]:[value];
   const valid=sides.every(v=>v.valid);
   const worst=valid?Math.min(...sides.map(v=>v.stats[t.metric])):null;
   const entry={focus_um,...value.stats,valid:+valid,worst,flags:[...new Set(sides.flatMap(v=>v.flags))].join("|")};
   points.push(entry);
   if(valid&&(!best||worst>best.worst)){
     best=entry;depth=value.rows;chosen=value.light;
   }
 }
 return {summary:{device:p,light:l,target:t,best,chosen,valid:points.filter(v=>v.valid).length},points,depth};
}
module.exports={profile,scan};
