"use strict";
const path=require("node:path"),fs=require("node:fs"),assert=require("node:assert/strict");
const X=require("./dense35.cjs"),{save}=require("./coefficients35.cjs");
const I=require("../src/incubation.js"),S=require("../src/screening.js"),M=require("../src/march.js");
const table=require("./study-table.cjs");
const minimum=(rows,k)=>rows.reduce((a,b)=>a[k]<b[k]?a:b);
const maximum=(rows,k)=>rows.reduce((a,b)=>a[k]>b[k]?a:b);
function load(name){
 if(!Object.hasOwn(X.runs,name))throw Error("Unknown run");
 return JSON.parse(fs.readFileSync(path.join(X.dir,name+".json"),"utf8"));
}
function lowerBound(v){
 if(!v.nPeak_cm3)return 1;
 // alpha(N)/N at optimal collision frequency is increasing on this branch.
 const chi=S.dielectric(v.nPeak_cm3*1e6,.18,0).shift;
 if(chi>=4*3.4757**2/3)throw Error("Plasma outside chord bound");
 return Math.exp(-v.column_cm2*S.upperAlpha(v.nPeak_cm3*1e6)/v.nPeak_cm3);
}
function reduce(name,{summary:s,trace,profile,snapshots,nonthermal:t,detail:u},input=X.runs[name]){
 const options=M.options(input);
 for(const [k,v] of Object.entries(options))assert.deepEqual(s[k],v);
 const seed=s.B===0;
 if(profile.length!==s.nz||trace.length!==s.steps||snapshots.length!==(seed?4*s.nz:0)||
    !(s.balance<1e-6&&s.residual<1e-6&&s.defect<1e-6&&s.edgeRatio<.2)||
    Math.abs(u.energy_nJ/s.absorbed_nJ-1)>1e-6||Math.abs(u.stored_nJ/s.absorbed_nJ-1)>1e-6||
    Math.abs(u.H_J_cm3/(s.Hratio*I.hM)-1)>1e-6||
    Math.abs(maximum(profile,"T_K").T_K-s.Tmax_K)>1e-6||
    Math.abs(maximum(trace,"nPeak_cm3").nPeak_cm3/s.nMax_cm3-1)>1e-8)
   throw Error("Inconsistent dense run "+name);
 const model=S.calculator(s.plasma??{mode:"wang"}),a=S.state(model,s.nMax_cm3);
 const h=I.assess({...u,nPeak_cm3:s.nMax_cm3,absorbed_nJ:s.absorbed_nJ},trace);
 const row={name,mode:model.p.mode,background_fs:model.p.background_fs,theta_eV:model.p.theta_eV,
   gammaPair:s.gammaPair??1.7e-9,A_nJ:s.A,B_nJ:s.B,delay_ps:s.delay,nz:s.nz,nr:s.nr,steps:s.steps,
   absorbed_nJ:s.absorbed_nJ,TPA_nJ:s.TPA_nJ,reflected_pJ:s.reflected_pJ,stored_pJ:s.stored_pJ,
   transmitted_nJ:s.transmitted_nJ,radial_nJ:s.radial_nJ,entered_nJ:s.entered_nJ,
   core_nJ:u.core_nJ,focal_nJ:u.focal_nJ,nPeak_cm3:s.nMax_cm3,zN_um:u.zN_um,tN_ps:u.timeN_ps,
   mass:a.mass,nu_fs:a.nu_fs,epsRe:a.epsRe,epsIm:a.epsIm,alpha_cm:a.alpha_cm,
   dose_J_cm3:u.dose_J_cm3,H_J_cm3:u.H_J_cm3,hRatio:s.Hratio,Tmax_K:s.Tmax_K,zH_um:s.zT_um,
   tH_ps:s.tPeak_ps,ratioLow:s.nMax_cm3/I.nLow,growth:t.growth,volume_um3:t.volume_um3,
   melt_um3:s.Vmax_um3,point_cm3:h.point_cm3,warm_cm3:h.warm_cm3,phase:s.phase,
   defect:s.defect,balance:s.balance,residual:s.residual,edge:s.edgeRatio};
 const chords=snapshots.map(v=>({name,...v,bound:lowerBound(v)}));
 const probe=[];
 if(seed)for(const probeLaw of ["wang","dynamic"])for(const time of [10,20]){
   const select=chords.filter(v=>v.probe===probeLaw&&v.time_ps===time);
   if(select.length!==s.nz||select.some(v=>v.transmission<v.bound-1e-8))throw Error("Invalid chord");
   const line=minimum(select,"transmission");
   probe.push({name,probe:probeLaw,time_ps:time,transmission:line.transmission,depth:line.depth,
     z_um:line.z_um,phase_rad:line.phase_rad,nPeak_cm3:maximum(select,"nPeak_cm3").nPeak_cm3,
     bound:minimum(select,"bound").bound});
 }
 return {row,chords,probe,history:trace.map(v=>({name,...v})),layers:profile.map(v=>({name,...v}))};
}
function classify(rows){
 const sites=rows.filter(v=>v.name.startsWith("site"));
 if(sites.length!==11)throw Error("Incomplete delay series");
 const result=[];
 const ref=k=>rows.find(v=>v.name===k);
 for(const [sign,missing] of [["marks",[-4,-2]],["text",[0,2,4]]]){
   for(const stage of ["delay","positive","singles"]){
     const yes=sites.filter(r=>!missing.includes(r.delay_ps)),no=sites.filter(r=>missing.includes(r.delay_ps));
     if(stage!=="delay")yes.push(ref("positive"));
     if(stage==="singles")no.push(ref("seed"),ref("single"));
     for(const metric of ["H_J_cm3","dose_J_cm3","nPeak_cm3","point_cm3","warm_cm3","focal_nJ","absorbed_nJ"]){
       const lo=maximum(no,metric),hi=minimum(yes,metric);
       result.push({sign,stage,metric,absent:lo.name,seen:hi.name,absentMax:lo[metric],seenMin:hi[metric],
         margin:1-lo[metric]/hi[metric],interval:+(lo[metric]<hi[metric])});
     }
   }
 }
 return result;
}
function main(){
 const results=Object.keys(X.runs).map(k=>reduce(k,load(k)));
 const rows=results.map(v=>v.row),probe=results.flatMap(v=>v.probe);
 const old=table("exposure34").find(r=>r.name==="Aonly");
 const now=rows.find(v=>v.name==="control");
 const q=probe.find(r=>r.name==="control"&&r.probe==="wang"&&r.time_ps===20);
 if(Math.abs(old.Tmax_K-now.Tmax_K)>1e-6||Math.abs(q.nPeak_cm3/old.seed20_cm3-1)>1e-6||
   Math.abs(q.transmission-minimum(table("probe34"),"transmission").transmission)>1e-7)
   throw Error("Regression in the reference sample");
 const data={dense35:rows,chords35:results.flatMap(v=>v.chords),probe35:probe,
    history35:results.flatMap(v=>v.history),layers35:results.flatMap(v=>v.layers),criteria35:classify(rows)};
 for(const [name,r] of Object.entries(data)){save(name,r);console.log(name,r.length)}
}
if(require.main===module)main();
module.exports={load,lowerBound,reduce,classify};
