"use strict";
// Reuse identical optical histories. Compare all meshes at the same n,p
// (the reference on grid 1), isolating annealing from device interpolation.
const X=require("../src/compare.js"),A=require("../src/hydrogen42.js");
const {write}=require("./study41.cjs"),read=require("./study-table.cjs");
const ref=read("compare42-metrics",7)[0];
function series(variants){
 let last,hot;
 const rows=[];
 for(const [name,overrides={},optics={},kinetics={},state="laser"] of variants){
   const {c,g,initial,e,p}=X.setup(overrides);
   const laser=state.toLowerCase().includes("laser"),beam=state.startsWith("p")?p:state.startsWith("e")?e:null;
   const key=JSON.stringify([c.energy_nJ,c.focus_um,c.waist_um,c.bath_K,c.fca_cm2,c.quality,c.propagation,optics]);
   const id={name,state,energy_nJ:c.energy_nJ,focus_um:c.focus_um,waist_um:c.waist_um,radius_um:c.radius_um,
     fca_cm2:c.fca_cm2,pulses:c.pulses,quality:c.quality,hMode:c.hMode,hydrogen_cm3:c.hydrogen_cm3,
     seconds:c.seconds,bath_K:c.bath_K,survival:c.survival,mobile:c.mobile,fluence_cm2:beam===p?c.proton_cm2:beam?c.electron_cm2:0,
     yieldPair:c.yieldPair,vohN_cm2:c.vohN_cm2,vohP_cm2:c.vohP_cm2};
   try{
     if(laser&&key!==last){hot=A.heat(c,optics);last=key}
     const h=laser?hot:null,u=A.prepare(c,g,h),{s,check}=A.integrate(c,g,u,beam,kinetics);
     const calc=X.microscopic(c,ref),r=calc(X.population(s,g.index)),b=calc(X.population(initial,g.index));
     const ppm=(a,b)=>1e6*(a-b)/b,local=X.locality(c,g,s);
     rows.push({...id,status:"ok",nz:h?.check.nz??0,nr:h?.check.nr??0,steps:h?.check.steps??0,
       chemSteps:check.steps,heatPeak_um:h?h.g.x[h.peakZ??0]*1e6:-1,
       surface_K:h?Math.max(...h.thermal.map(x=>x.surface_K)):c.bath_K,peak_K:h?.peak??c.bath_K,
       target_K:h?.axisPeak??c.bath_K,extraRms_um:u.rmsH_um,...local,...X.population(s,g.index),
       implanted:beam?beam.implanted[g.index]*c.mobile:0,added:s.created[g.index],H:s.hydrogen[g.index],
       ppmN:ppm(r.muN,b.muN),ppmP:ppm(r.muP,b.muP),waveN:ppm(r.waveN,b.waveN),waveP:ppm(r.waveP,b.waveP),
       closure:Math.max(check.VO,check.H,check.O)});
   }catch(error){
     if(error.code!=="MELT_LIMIT")throw error;
     rows.push({...id,status:error.code});
   }
   const v=rows.at(-1);
   console.log(name,v.status,v.peak_K?.toFixed(2),v.removed_pct?.toFixed(3),v.share_pct?.toFixed(2),v.ppmN?.toFixed(3));
 }
 return rows;
}
const grid=[["ref"],["chem40",{},{},{count:40}],["chem80",{},{},{count:80}],["chem160",{},{},{count:160}],
 ["time",{},{temporal:2}],["r",{},{radial:2}],["z",{},{axial:2}],["q2",{quality:2}],["q3",{quality:3}]];
const variants=[["ref"],["noH",{hMode:"none"}],["surface",{hMode:"surface"}],["layer",{hMode:"layer"}],
 ...[1e14,1e16,1e17,2e17,3e17,4e17,6e17,1e18].map(hydrogen_cm3=>["H"+hydrogen_cm3,{hydrogen_cm3}]),
 ...[1000,10000,50000,150000,300000].map(pulses=>["N"+pulses,{pulses}]),
 ...[.35,.5,1,2].map(radius_um=>["R"+radius_um,{radius_um}]),
 ...[1e-14,1e-12,1e-11,1e-10].map(yieldPair=>["Y"+yieldPair,{yieldPair}]),
 ...[.01,.1,10,100].map(f=>["Sn"+f,{vohN_cm2:f*1e-15}]),
 ...[.01,.1,10,100].map(f=>["Sp"+f,{vohP_cm2:f*1e-15}]),
 ...[40,44,46,47,48,49,51,52,53,54,55,56,58,60,64].map(energy_nJ=>["E"+energy_nJ,{energy_nJ}]),
 ...[7.7,7.95,8.45,8.7].map(focus_um=>["F"+focus_um,{focus_um}]),
 ...[0,7.25e-18,1.3e-17,1.6e-17,2.175e-17].map(fca_cm2=>["FCA"+fca_cm2,{fca_cm2}]),
 ["geometric",{propagation:"rays"}],["wide",{waist_um:.55}],["wide55",{energy_nJ:55,waist_um:.55}]];
const beams=[];
for(const hMode of ["none","bulk"]){
 for(const state of ["dark","proton","electron","laser","pLaser","eLaser"]){
   const charged=["electron","proton","pLaser","eLaser"].includes(state);
   for(const survival of charged?[0,.001,.01,.1]:[.001]){
     for(const mobile of state.startsWith("p")?[0,.1,1]:[.1]){
       beams.push([[hMode,state,survival,mobile].join("-"),{hMode,survival,mobile},{},{},state]);
     }
   }
 }
}
const dry=[];
for(const quality of [1,2,3]){
 for(const pulses of [100000,200000,300000,500000,800000,1000000]){
   dry.push(["dry-"+quality+"-"+pulses,{quality,hMode:"none",pulses,seconds:100}]);
 }
}
const oxygen=[];
for(const quality of [1,2,3]){
 const base={quality,energy_nJ:54,hMode:"none",pulses:200000,seconds:20};
 for(const pulses of [100000,200000,300000,500000]){
   oxygen.push(["dry54-"+quality+"-"+pulses,{...base,pulses}]);
 }
 for(const yieldPair of [1e-14,1e-12,1e-11]){
   oxygen.push(["yield54-"+quality+"-"+yieldPair,{...base,yieldPair}]);
 }
}
const jobs={selection42:variants,convergence42:grid,beamPairs42:beams,dry42:dry,oxygen42:oxygen};
if(require.main===module)for(const job of process.argv.length>2?process.argv.slice(2):Object.keys(jobs))write(job,series(jobs[job]));
module.exports={series};
