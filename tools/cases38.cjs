"use strict";
// Geometry and optical assumptions frozen before comparing the EMC
// predictions to the remaining 22 experimental bias settings.
const {rf,spot,biases}=require("./cases37.cjs");
const {seeds}=require("../src/replicas.js");
const cases={},sets={};
function define(set,key,value){
 if(Object.hasOwn(cases,key))throw Error("Duplicate EMC study name "+key);
 cases[key]=value;(sets[set]??=[]).push(key);
}
function teng(vg,vd,s,over={}){
 const {device,light,emc,groups=3}=over;
 return {device:{...rf,film_nm:60,gate_V:vg,drain_V:vd,...device},
   light:{...spot,offset_um:0,cap_n:2,cap_k:4,...light},
   fingers:20,pitch_um:.175,groups,
   emc:{seed:seeds[s],dt_fs:2,weight:6,relax_ps:4,end_ps:45,bin_fs:250,...emc}};
}
function borzdov(lambda,vd,s,over={}){
 const {device,light}=require("../examples/rays37.json");
 return {device:{...device,work_V:-1.47,oxide_nm:10,donors_cm3:3e18,drain_V:vd,...over.device},
         light:{...light,lambda_nm:lambda,...over.light},
         emc:{seed:seeds[s],minPhoto:256,relax_ps:4,dt_fs:2,weight:3,bin_fs:50,end_ps:10,
              bandwidth_GHz:0,...over.emc}};
}
const select=(vg,vd)=>(vg===0||vg===1)&&vd===.6;
const screen=(vg,vd)=>select(vg,vd)||(vg===1&&vd===.1)||(vg===0&&vd===1);
for(let s=0;s<4;s++)for(const {id,vg,vd} of biases){
 const key="t_"+id+"_s"+s;
 define("teng",key,teng(vg,vd,s));
 if(s<2&&screen(vg,vd))(sets.pilot??=[]).push(key);
}
for(let s=0;s<4;s++)for(const lambda of [532,650])for(const vd of [.5,.75,1]){
 const key="b_"+lambda+"v"+100*vd+"_s"+s;
 define("borzdov",key,borzdov(lambda,vd,s));
 if(s<2&&vd===.5)(sets.pilot??=[]).push(key);
}
// Fixed 20-ps comparison window. Same seeds for each difference.
// Check each discretisation separately before simultaneous refinement.
const mesh1={nx:15,access:10,nz:20},mesh2={nx:20,access:12,nz:28};
const checks={
 coarse:{device:{nx:6,access:4,nz:9}},
 x:{device:{nx:20,access:12}},z:{device:{nz:28}},
 space:{device:mesh1},fine:{device:mesh2},
 step4:{emc:{dt_fs:4}},step1:{emc:{dt_fs:1}},
 w12:{emc:{weight:12}},w3:{emc:{weight:3}},
 group1:{groups:1},group5:{groups:5},group10:{groups:10},
 relax:{emc:{relax_ps:10}},
 joint:{device:mesh1,emc:{dt_fs:1,weight:3}}
};
for(let s=0;s<4;s++)for(const [kind,v] of Object.entries(checks))for(const vg of [0,1]){
 const key="c_"+kind+"_v"+vg+"_s"+s;
 define("convergence",key,teng(vg,.6,s,{...v,emc:{end_ps:20,...v.emc}}));
}
// A geometric counterfactual, chosen from the depletion inventory,
// without using any of the fast peak amplitudes to select doping.
const partial={acceptors_cm3:1e18};
for(let s=0;s<4;s++)for(const {id,vg,vd} of biases){
 if(s>=2&&!screen(vg,vd))continue;
 const key="p_"+id+"_s"+s;
 define("partial",key,teng(vg,vd,s,{device:partial}));
 if(screen(vg,vd)&&s<2)(sets.geometry??=[]).push(key);
}
for(let s=0;s<2;s++)for(const geom of ["base","pd"])for(const vg of [0,1]){
 define("tail","h_"+geom+"_v"+vg+"_s"+s,teng(vg,.6,s,{device:geom==="pd"?partial:{},
    emc:{end_ps:90}}));
}
const cut_ps=[12,25,45,90];
const mechanisms={
   direct:{},nplus:{device:{donors_cm3:9e18}},hole4:{emc:{holeRate:4}},
   frozen:{emc:{fieldMode:"dark"}},loadR:{emc:{resistance_ohm:50}},
   loadRC:{emc:{resistance_ohm:50,capacitance_fF:300}},
   weak:{light:{energy_pJ:121/Math.sqrt(2)}},strong:{light:{energy_pJ:121*Math.sqrt(2)}}
};
for(let s=0;s<2;s++)for(const [kind,v] of Object.entries(mechanisms))for(const vg of [0,1])for(const vd of [.1,.6,1]){
 const key="m_"+kind+"_v"+vg+"d"+vd*10+"_s"+s;
 define("mechanisms",key,teng(vg,vd,s,{...v,emc:{end_ps:25,detail:"mechanisms",...v.emc}}));
}
// Follow-up after a visible time-step dependence at high gate voltage.
// The first two cases leave geometry and statistical weight unchanged.
const stricter={
 half:{emc:{dt_fs:.5}},quarter:{emc:{dt_fs:.25}},
 together:{device:mesh1,emc:{dt_fs:.5,weight:3}}
};
for(let s=0;s<4;s++)for(const [kind,v] of Object.entries(stricter))for(const vg of [0,1]){
 const key="r_"+kind+"_v"+vg+"_s"+s;
 define("refine",key,teng(vg,.6,s,{...v,emc:{end_ps:20,...v.emc}}));
}
// Smaller hole and electron packet weights for the weak ICMNE signal.
// Only the kinetic peak window is repeated. No new optical calibration.
for(let s=0;s<8;s++)for(const lambda of [532,650])for(const vd of [.5,.75,1]){
 const key="u_"+lambda+"v"+100*vd+"_s"+s;
 define(s<6?"weakSignal":"weakExtra",key,borzdov(lambda,vd,s,{emc:{weight:1,end_ps:3}}));
}
const splitChecks={
 s4:{dt_fs:4},s2:{dt_fs:2},s1:{dt_fs:1},s05:{dt_fs:.5}
};
for(let s=0;s<4;s++)for(const [kind,v] of Object.entries(splitChecks))for(const vg of [0,1]){
 const key="k_"+kind+"_v"+vg+"_s"+s;
 define("split",key,teng(vg,.6,s,{emc:{integrator:"split",end_ps:20,...v}}));
}
// A two-dimensional sensitivity study at VDS=0.6 V. The four targets
// (two peaks, two charges) all count as fitting data in this study.
const dopants=[2,3,4,5,6,8,10],works=[68,83,98];
for(let s=0;s<2;s++)for(const density of dopants)for(const work of works)for(const vg of [0,1]){
 const device={acceptors_cm3:density*1e17,work_V:-work/100};
 const key="d_"+density+"w"+work+"_v"+vg+"_s"+s;
 define("density",key,teng(vg,.6,s,{device,emc:{integrator:"split",end_ps:20}}));
}
// Equal-weight packets control the effect of replacing stratified
// fractional weights. A cellular collision is applied after transport.
for(let s=0;s<2;s++)for(const {id,vg,vd} of biases){
 const sample=(vg===0||vg===1)&&[.1,.6,1].includes(vd);
 for(const pairs of sample?["packets","electrons","mobile"]:["mobile"]){
   const key="a_"+pairs+"_"+id+"_s"+s;
   define("binary",key,teng(vg,vd,s,{emc:{integrator:"split",pairs,minPhoto:1,end_ps:20}}));
 }
}
// Extra seeds only for the open channel, where the original four paired
// differences were too noisy. Never enlarge just one side of a pair.
const precision={reference:{},fine:checks.fine,step1:checks.step1,joint:checks.joint,
  s2:{emc:{integrator:"split",dt_fs:2}},s1:{emc:{integrator:"split",dt_fs:1}}};
for(let s=4;s<12;s++)for(const [kind,v] of Object.entries(precision)){
 define("precision","j_"+kind+"_s"+s,teng(1,.6,s,{...v,emc:{...v.emc,end_ps:20}}));
}
// Joint control of the split integrator on a finer spatial mesh.
// Compare against the same seed at 1 fs both with and without mesh
// refinement, and against 2 fs on the original mesh.
for(let s=0;s<4;s++){
 define("splitMesh","x_mesh_v1_s"+s,teng(1,.6,s,{device:mesh1,
   emc:{integrator:"split",end_ps:20,weight:3,dt_fs:1}}));
 define("splitAxes","x_spatial_v1_s"+s,teng(1,.6,s,{device:mesh1,
   emc:{integrator:"split",end_ps:20,weight:6,dt_fs:1}}));
 define("splitAxes","x_weight_v1_s"+s,teng(1,.6,s,{
   emc:{integrator:"split",end_ps:20,weight:3,dt_fs:1}}));
}
// Directional audit of the spatial effect at fixed field step and weight.
// The endpoints k_s1 and x_spatial already exist in the 2.19 archive.
for(let s=0;s<4;s++)for(const axis of ["length","depth"]){
 const device=axis==="length"?{nx:mesh1.nx,access:mesh1.access}:{nz:mesh1.nz};
 define("directional","u_"+axis+"_v1_s"+s,teng(1,.6,s,{device,
   emc:{integrator:"split",end_ps:20,weight:6,dt_fs:1}}));
}
// Frozen matrix for 2.18. Keep the extra sensitivity and precision
// campaigns available by name without mixing unfinished jobs into it.
sets.release=["teng","borzdov","convergence","partial","tail","mechanisms","weakSignal","split","binary"].flatMap(k=>sets[k]);
sets.extended=["refine","density","precision"].flatMap(k=>sets[k]);
// Matched to m_direct and m_nplus. Change only the last 25 nm of
// each extension or the law of incidence at its outer surface.
for(let s=0;s<2;s++)for(const vg of [0,1])for(const vd of [.6,1,.1]){
 const key="_v"+vg+"d"+vd*10+"_s"+s;
 const emc={end_ps:25,detail:"mechanisms",contactDonors_cm3:9e18,contact_nm:25};
 define("contacts","z_tip"+key,teng(vg,vd,s,{emc}));
 if(vd!==.1){
   define("degenerate","z_fd"+key,teng(vg,vd,s,{emc:{...emc,reservoir:"fd"}}));
   define("bath","z_bath"+key,teng(vg,vd,s,{emc:{...emc,contactDonors_cm3:0,reservoir:"fd"}}));
 }
}
sets.terminals=[...sets.contacts,...sets.degenerate,...sets.bath];
module.exports={cases,sets,seeds,define,select,screen,teng,borzdov,checks,mesh1,mesh2,partial,cut_ps,precision,
               mechanisms,stricter,splitChecks,dopants,works};
