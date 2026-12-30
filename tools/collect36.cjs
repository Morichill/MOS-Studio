"use strict";
const path=require("node:path"),fs=require("node:fs"),assert=require("node:assert/strict");
const X=require("./bands36.cjs"),{reduce,classify}=require("./collect35.cjs");
const {save}=require("./coefficients35.cjs"),B=require("../src/bands.js");
const {object,camera}=require("../src/microscope.js");
const {pupil}=require("../src/pupil-loss.js");
const L=require("../src/physics.js");
const M=require("../src/march.js");
function meshMetrics(results){
 const sample=key=>results.find(v=>v.row.name===key).layers;
 const ref=sample("reference");
 return ["positive","time","axial","radial","spatial","reference"].map(name=>{
   const z=sample(name),g=M.geometry(M.options(X.runs[name]),L.preset("wangPupil"));
   const r=g.R[Array.from(g.radius).filter(r=>r<1e-6).length]*1e6;
   const length=Array.from(g.z,(v,i)=>Math.abs(v-300e-6)<5e-6?g.dz[i]*1e6:0).reduce((a,b)=>a+b);
   let norm=0,diff=0,peak=0,err=0,where=0,i=0;
   for(const v of ref){
     const x=v.z_um;
     if(x<260||x>340)continue;
     while(z[i+1].z_um<x)i++;
     const t=(x-z[i].z_um)/(z[i+1].z_um-z[i].z_um);
     const f=z[i].H_J_cm3*(1-t)+z[i+1].H_J_cm3*t;
     const d=Math.abs(f-v.H_J_cm3);
     norm+=v.H_J_cm3*v.dz_um;diff+=d*v.dz_um;
     peak=Math.max(peak,v.H_J_cm3);
     if(d>err){where=x;err=d}
   }
   return {name,radius_um:r,length_um:length,volume_um3:Math.PI*r*r*length,
     relativeL1:diff/norm,relativeMax:err/peak,zError_um:where};
 });
}
function load(name){
 if(!Object.hasOwn(X.runs,name))throw Error("Unknown run");
 return JSON.parse(fs.readFileSync(path.join(X.dir,name+".json"),"utf8"));
}
function processRun(name,raw){
 const {summary:s,planes}=raw;
 const result=reduce(name,raw,X.runs[name]),r=result.row;
 const law=B.make(s.bands,s.gammaPair),at=law.point(s.nMax_cm3*1e6);
 const {narrow,pauli,ionize,recombination,crossover_cm3,auger_cm6,width_eV,epsilon}=s.bands;
 Object.assign(r,{narrow:+narrow,blocking:+pauli,ionize:+ionize,recombination,crossover_cm3,
   auger_cm6,width_eV,epsilon,dr_um:s.dr,dz_um:s.dz,nt:s.nt,gap_eV:at.gap_eV,
   pauli:at.pauli,betaRatio:at.betaRatio,tau_ps:at.tau_ps});
 for(const key of ["impactShare","impactPairs","impact_nJ","auger_nJ","mixing_nJ",
     "lostPairs","augerPairs","bornPairs","remainingPairs"])r[key]=s[key];
 const tpaPairs=r.TPA_nJ*1e-9/(2*L.h*L.c/1550e-9);
 assert.ok(Math.abs((r.impactPairs+tpaPairs)/r.bornPairs-1)<1e-7);
 assert.ok(Math.abs((r.lostPairs+r.remainingPairs)/r.bornPairs-1)<1e-7);
 assert.ok(r.augerPairs<=r.lostPairs&&r.mixing_nJ<1e-8);
 result.images=[];result.pupil=[];result.rays=[];
 if(!s.B){
   assert.deepEqual(planes.map(v=>v.time),[10,20]);
   const law=require("../src/screening.js").make(s.plasma);
   for(const plane of planes)for(const count of [64,256,1024]){
     const {summary,lines}=pupil(plane,law,count);
     result.pupil.push({name,time_ps:plane.time,...summary});
     if(count===256)for(const line of lines)result.rays.push({name,time_ps:plane.time,...line});
   }
   for(const raw of planes)for(const [size,pitch] of [[256,.5],[512,.25]]){
     const {summary}=camera(object(raw,size,pitch),.4,0);
     result.images.push({name,time_ps:raw.time,...summary});
   }
 }
 return result;
}
function coefficients(){
 const law=B.make(),w=B.make({recombination:"wang"}),a=B.make({recombination:"auger"});
 const bands=B.curve(law).map(v=>{
    const n=v.density_cm3*1e6;
    return {...v,wang_ps:1e12/(w.coefficient(n)*n),auger_ps:1e12/(a.coefficient(n)*n),
      unblocked:(1+v.shift_eV/(B.defaults.width_eV*3))**2};
 });
 const audit=[];
 for(const model of [w,law,a])for(const density of [1e18,1e19,1e20,2.85e20]){
   for(const steps of [1,4,16,64,256,1024]){
     const n0=density*1e6;
     let n=n0;
     for(let i=0;i<steps;i++)n=model.decay(n,0,20e-12/steps);
     audit.push({mode:model.p.recombination,density_cm3:density,steps,final_cm3:n*1e-6,
       ratio:n/n0});
   }
 }
 const widths=[];
 for(const width_eV of [.026,.08,B.defaults.width_eV,.32,.64]){
   const hot=B.make({width_eV});
   for(const density of [1e18,1e19,1e20,2.85e20,1e21]){
     const v=hot.point(density*1e6);
     widths.push({width_eV,density_cm3:density,pauli:v.pauli,betaRatio:v.betaRatio});
   }
 }
 return {bands36:bands,decay36:audit,width36:widths};
}
function main(){
 const results=Object.keys(X.runs).map(k=>processRun(k,load(k)));
 const rows=results.map(v=>v.row);
 const data={...coefficients(),...require("./decay36.cjs").compare(),mesh36:meshMetrics(results),
   runs36:rows,history36:results.flatMap(v=>v.history),
   layers36:results.flatMap(v=>v.layers),criteria36:classify(rows),probe36:results.flatMap(v=>v.probe),
   chords36:results.flatMap(v=>v.chords),image36:results.flatMap(v=>v.images),
   pupil36:results.flatMap(v=>v.pupil),rays36:results.flatMap(v=>v.rays)};
 for(const [name,r] of Object.entries(data)){save(name,r);console.log(name,r.length)}
}
if(require.main===module)main();
module.exports={load,processRun,coefficients,meshMetrics};
