"use strict";
// Reproducible, ordered case catalogue. Energies refer to the outside of
// the structure. X and Z refinements are independent of time resolution.
const devices={bulk:{stack:"bulk"},soi:{stack:"soi"},tie:{stack:"soi",body:"tied"}};
const aging={pulses:1e6,volumeFraction:.0001,interfaceFraction:.001};
const mesh=(x,z=x)=>({nx:10*x,access:3*x,nz:8*z});
const dt=i=>({samples:4*i,growth:1+.32/i});
const cases={},groups={};
for(const [id,p] of Object.entries(devices)){
 for(const energy_pJ of [35,250]){
   for(const axis of ["z","x"]){
     run("layers",id+"_"+axis+energy_pJ,{axis,bins:16,device:p,light:{energy_pJ}});
   }
 }
}
for(const tail_ps of [10000,1000000]){
 run("layers","deep_"+tail_ps,{axis:"z",device:{stack:"bulk",bulk_nm:10000,nz:24},
   light:{handle_um:30.8},time:{tail_ps}});
}
function run(group,name,config){
 if(Object.hasOwn(cases,name))throw Error("Duplicate case "+name);
 cases[name]=config;(groups[group]??=[]).push(name);
}
for(const [id,p] of Object.entries(devices)){
 run("reference",id,{device:p,aging});
 for(const [name,x,z,t] of [
   ["coarse",1,1,1],["x1",1,2,2],["z1",2,1,2],["t1",2,2,1],
   ["t4",2,2,4],["t8",2,2,8],["x4",4,2,2],["z3",2,3,2],["z4",2,4,2],
   ["mid",3,3,3],["fine",4,4,4]
 ])run("grid",id+"_"+name,{device:{...p,...mesh(x,z)},time:{...dt(t),detail:"trace"}});
 for(const tail_ps of [10,100,1000,1e5,1e6,1e7])
   run("window",id+"_w"+tail_ps,{device:p,time:{tail_ps,detail:"trace"}});
}
// Teng et al., OSTI 2002140. Missing process dimensions are explicit
// assumptions. Neighbouring symmetric fingers have reversed S/D axes.
const rf={"stack":"soi","gate_nm":45,"width_um":1,"extension_nm":65,"junction_nm":24,"film_nm":80,"box_nm":145,"oxide_nm":2,"gradient_nm":4,"acceptors_cm3":300000000000000000,"donors_cm3":3000000000000000000,"work_V":-0.83,"nx":10,"access":6,"nz":14,"mobility_n":270,"mobility_p":100};
const spot={"energy_pJ":121,"fwhm_ps":0.15,"waist_um":1.1041183403744248,"focus_um":0.04,"lambda_nm":1260,"offset_um":0.0875};
const biases=[];
for(const vg of [0,1,.4,.6])for(const vd of [.6,.1,.2,.4,.8,1]){
 const id="rf"+Math.round(vg*10)+"d"+Math.round(vd*10);
 biases.push({id,vg,vd});
 for(let j=0;j<10;j++){
   const shift=(j%2?-1:1)*(j+.5)*.175;
   const name=id+"_"+j;
   run(vd===.6?"teng":"bias",name,{device:{...rf,gate_V:vg,drain_V:vd},
     light:{...spot,offset_um:shift},time:{detail:vd===.6?"trace":"summary",tail_ps:10000-.45}});
 }
}
for(const vg of [0,1]){
 for(const [id,p,l] of [
   ["alt",{}, {offset_um:-spot.offset_um}],["cap",{},{cap_n:2,cap_k:4}],
   ["box",{box_nm:320},{}],["ideal",{body:"tied"},{}],["deep",{junction_nm:40},{}],
   ["recomb",{srh_ns:.1},{}],["back",{backInterface_cm2:1e12},{}],
   ["refine",{nx:20,access:12,nz:28},{}],["film",{film_nm:60},{}],
   ["tail",{},{}]
 ]){
   run("technology","tech"+vg+id,{device:{...rf,gate_V:vg,drain_V:.6,...p},
     light:{...spot,...l},time:{detail:"trace",tail_ps:id==="tail"?1e7:10000-.45}});
 }
}
// Mesh convergence at fixed physical thickness and a separate substrate
// thickness study. Keep the sum of handle and active thickness fixed.
for(const [id,p] of Object.entries(devices)){
 run("ultra",id+"_ultra",{device:{...p,...mesh(6)},time:{...dt(6),detail:"trace"}});
 for(const [name,x,z,t] of [["x6",6,2,2],["z6",2,6,2],["t16",2,2,16]])
   run("refine",id+"_"+name,{device:{...p,...mesh(x,z)},time:{...dt(t),detail:"trace"}});
}
for(const nm of [200,400,800,1600,3200,6400,10000]){
  for(const [nz,tail_ps] of [[24,1e6],[40,1e6],[24,1e5],[24,1e3]]){
    run("depthTail","b"+nm+"z"+nz+"w"+tail_ps,{device:{stack:"bulk",bulk_nm:nm,nz},
      light:{handle_um:40.8-nm*.001},time:{detail:"trace",tail_ps}});
  }
 for(const nz of [24,40]){
   run("substrate","depth"+nm+"z"+nz,{device:{stack:"bulk",bulk_nm:nm,nz},
     light:{handle_um:40.8-nm*.001},time:{detail:"trace"}});
 }
}
for(const [id,p] of Object.entries(devices)){
 const add=(group,key,device={},light={},time={})=>run(group,id+"_"+key,
   {device:{...p,...device},light,time:{detail:"trace",...time}});
 for(const energy_pJ of [0,1,3,10,20,50,70,100,150,250,500])
   add("energy","e"+energy_pJ,{},{energy_pJ});
 for(const gate_V of [0,.2,.3,.4,.5,.6,.7,.8,1,1.2])
   add("gate","g"+Math.round(100*gate_V),{gate_V});
 for(const offset_um of [-2,-1,-.6,-.3,-.15,.15,.3,.6,1,2])
   add("position","x"+Math.round(offset_um*1000),{},{offset_um,waist_um:.85});
 add("position","x0",{},{waist_um:.85});
 for(const fwhm_ps of [.2,1,10,100,1000,10000])
   add("duration","tps"+fwhm_ps,{},{fwhm_ps});
 for(const [lambda_nm,energy_pJ] of [[532,.01],[850,.3],[980,1],[1064,5],[1260,35],[1550,35],[1900,35]])
   for(const side of ["front","back"])add("spectrum",side+lambda_nm,{},{lambda_nm,energy_pJ,side});
 for(const shape of ["ring","super","flat","inverse"])
   add("shape",shape,{},{shape});
 for(const terminal of ["S","D"])for(const [r,c] of [[50,0],[50,300],[1000,40],[10000,40],[100000,40]])
   add("load",terminal+r+"c"+c,{},{},{terminal,resistance_ohm:r,capacitance_fF:c});
 for(const delay_ps of [-100,-20,-2,-.4,0,.4,2,20,100])
   add("pair","d"+delay_ps,{},{energy_pJ:20,fwhm_ps:.2,offset_um:-.2,focus_um:.1,
     delay_ps,second:{energy_pJ:35,fwhm_ps:1,offset_um:.2,waist_um:1.2,focus_um:.35}});
 for(const [label,light] of [["pA",{energy_pJ:20,fwhm_ps:.2,offset_um:-.2,focus_um:.1}],
   ["pB",{energy_pJ:35,fwhm_ps:1,offset_um:.2,waist_um:1.2,focus_um:.35}]])
   add("single",label,{},light);
 for(const [name,params] of Object.entries({
   bodyLow:{body_V:-.5},bodyHigh:{body_V:.1},noSites:{interface_cm2:0},
   manySites:{interface_cm2:1e11,volume_cm3:1e16},moreSites:{interface_cm2:5e11,volume_cm3:1e17},
   lowerT:{temperature_K:275},higherT:{temperature_K:350},short:{srh_ns:.2},long:{srh_ns:200},
   lowV:{drain_V:.05},highV:{drain_V:1},zeroV:{drain_V:0},thin:{oxide_nm:3},thick:{oxide_nm:12}
 })){
   if(id==="soi"&&name.startsWith("body"))continue;
   add("device",name,params);
 }
 if(id==="soi"){
   for(const back_V of [-2,-1,1,2])add("body","backV"+back_V,{back_V});
   for(const film_nm of [60,80,100,150,200,300])add("body","film"+film_nm,{film_nm});
   for(const box_nm of [25,75,250,350,500])add("body","box"+box_nm,{box_nm});
 }
 if(id==="tie"){
   for(const tie_ps of [1,5,50,100,500,1000,5000,10000,100000,1000000])
     add("body","tau"+tie_ps,{tie_ps});
 }
}
// Same incident energy, no readout gain. Held-out VGS=1 V.
const variants={
 mirror:[{},{cap_n:2,cap_k:4}],matched:[{},{cap_n:3.5}],loss:[{},{transmission:.65}],
 highBox:[{box_nm:320},{}],bodyTie:[{body:"tied"},{}],longTie:[{body:"tied",tie_ps:5000},{}],
 shallow:[{junction_nm:15},{}],deep:[{junction_nm:40},{}],
 thin:[{film_nm:60},{}],thick:[{film_nm:105},{}],
 doping:[{acceptors_cm3:6e17},{}],lowDoping:[{acceptors_cm3:1.5e17},{}],
 reflection:[{box_nm:320},{cap_n:2,cap_k:4}],metalFilm:[{film_nm:60},{cap_n:2,cap_k:4}],
 metalDeep:[{junction_nm:40},{cap_n:2,cap_k:4}],metalShallow:[{junction_nm:15},{cap_n:2,cap_k:4}],
 opposite:[{},{}]
};
for(const [id,[device,light]] of Object.entries(variants))for(const vg of [0,1]){
 for(let j=0;j<10;j++){
   const ref=cases["rf"+(vg*10)+"d6_"+j];
   run("uncertainty",id+"V"+vg+"_"+j,{device:{...ref.device,...device},light:{...ref.light,...light,
     offset_um:ref.light.offset_um*(id==="opposite"?-1:1)},time:ref.time});
 }
}
for(const [id,p] of Object.entries(devices)){
 cases[id].heat={source:"excess"};
 for(const [name,heat,light] of [
   ["total",{source:"total"}],["closed",{gate:"adiabatic",contacts:"adiabatic",back:"adiabatic"}],
   ["immobile",{diffusion_cm2_s:0}],["quick",{relax_ps:.1}],["slow",{relax_ps:2}],
   ["insulated",{interface_m2K_GW:50}],["feedback",{mobilityExponent:2.2}],
   ["visible",{},{lambda_nm:532,energy_pJ:.1,side:"front"}],
   ["visibleMu",{mobilityExponent:2.2},{lambda_nm:532,energy_pJ:.1,side:"front"}],
   ["infrared",{},{lambda_nm:1064,energy_pJ:35,side:"front"}]
 ])run("thermal",id+"_"+name,{device:p,light:light??{},heat,time:{detail:"trace"}});
 for(const [name,cfg] of Object.entries({
   none:{volumeFraction:0,interfaceFraction:0},onlyVol:{interfaceFraction:0},
   onlyIt:{volumeFraction:0},charge:{volumeFraction:0,interfaceFraction:0,oxideSheet_cm2:1e11},
   opposite:{volumeFraction:0,interfaceFraction:0,oxideSheet_cm2:-1e11},
   both:{oxideSheet_cm2:1e11},anneal:{anneal_s:100,read_s:50},
   speed:{rate_Hz:1e5,anneal_s:100,read_s:50},dense:{points:49,outputPoints:21},
   higher:{points:97,outputPoints:41},depth:{depth_nm:1},wide:{depth_nm:15},
   p1:{pulses:1},p100:{pulses:100},p10k:{pulses:1e4},p100k:{pulses:1e5},
   p10M:{pulses:1e7},p100M:{pulses:1e8}
 }))run("age",id+"_"+name,{mode:"sweep",device:p,aging:{...aging,...cfg},time:{detail:"trace"}});
}
// Random source realizations. Coarse and default grids listed separately.
for(const [id,p] of Object.entries(devices)){
 for(const energy of (id==="soi"?[3,10,35]:[10,35])){
   run("shots","shot_"+id+energy,{device:{...p,...mesh(1)},light:{energy_pJ:energy},shots:512,first:1});
 }
}
run("shots","shot_fine",{device:devices.soi,light:{energy_pJ:10},shots:160,first:4097});
for(const [id,p] of Object.entries(devices)){
 run("limit",id+"_limit",{device:{...p,...mesh(8,7)},time:{...dt(8),detail:"trace"}});
}
for(const [id,p] of Object.entries(devices)){
 cases[id].aging={...aging,testPulse:true};
 for(const [name,period_ps,cycles,energy_pJ] of [
   ["fast",100,8,35],["standard",10000,8,35],["slow",1e6,8,35],
   ["light",10000,16,10],["strong",10000,8,100]
 ]){
   run("burst",id+"_train"+name,{device:{...p,nx:14,nz:12,access:4},light:{energy_pJ},
     time:{cycles,period_ps,tail_ps:period_ps-2.58,samples:6,growth:1.24,detail:"trace"}});
 }
 for(const [name,params] of Object.entries({vol:{interfaceFraction:0},it:{volumeFraction:0},
   charge:{oxideSheet_cm2:1e11,volumeFraction:0,interfaceFraction:0},low:{pulses:1e5}})){
   run("post",id+"_after"+name,{device:p,aging:{...aging,...params,testPulse:true,points:13,outputPoints:6},time:{detail:"trace"}});
 }
}
for(const [id,p] of Object.entries(devices)){
 run("complementary","p"+id,{device:{...p,channel:"p"},heat:{source:"excess"},aging:{...aging,testPulse:true}});
 for(const gate of [0,.25,.5,.75,1,1.2])
   run("pgate","p"+id+"g"+gate*100,{device:{...p,channel:"p",gate_V:-gate},time:{detail:"trace"}});
}
// Exploratory stress test. Selected after viewing Fig. 1 peaks. All other
// biases are predictions at unchanged optical and geometry parameters.
for(const {id,vd} of biases){
 if(vd===.6&&(id==="rf0d6"||id==="rf10d6"))continue;
 for(let j=0;j<10;j++){
   const ref=cases[id+"_"+j];
   run("metal","metal"+id+"_"+j,{device:{...ref.device,film_nm:60},
     light:{...ref.light,cap_n:2,cap_k:4},time:{...ref.time,detail:"trace"}});
 }
}
for(const [id,p] of Object.entries(devices)){
 for(const [mode,light] of Object.entries({
   vector:{},spectral:{spectralNodes:15},circular:{waist_um:.65},flatPhase:{waist_um:.65,sphericalWaves:.5},
   polarized:{waist_um:.65,polarization:"x"},rotated:{waist_um:.65,polarization:"y"},
   pulsePair:{energy_pJ:20,fwhm_ps:.2,offset_um:-.2,focus_um:.1,
     delay_ps:0,second:{energy_pJ:35,fwhm_ps:1,offset_um:.2,waist_um:1.2,focus_um:.35}}
 })){
   run("vector",id+"_pupil"+mode,{device:p,light:{objective:"vector",...light},time:{detail:"trace"}});
 }
}
for(const {id,vg,vd} of biases){
 const common={fingers:20,pitch_um:.175,device:{...rf,film_nm:60,gate_V:vg,drain_V:vd},
   light:{...spot,offset_um:0,cap_n:2,cap_k:4},time:{terminal:"S",resistance_ohm:50,capacitance_fF:300,
     tail_ps:10000-.45,detail:"trace"}};
 run("network","bus"+id,common);
 if(vd!==.6||![0,1].includes(vg))continue;
 for(const [key,override] of Object.entries({
   short:{resistance_ohm:0,capacitance_fF:0},onlyR:{capacitance_fF:0},lowR:{resistance_ohm:5},
   highR:{resistance_ohm:100},fine:{samples:16,growth:1.08},wideband:{bandwidth_GHz:0}
 }))run("probeBus",key+id,{...common,time:{...common.time,...override}});
 run("probeBus","clear"+id,{...common,device:{...common.device,film_nm:80},light:{...spot,offset_um:0}});
}
for(const [id,p] of Object.entries(devices)){
 for(const [name,fca,light,heat,time] of [
   ["drude",{}],["dark",{mode:"dark"}],["feedback",{},{},{mobilityExponent:2.2}],
   ["nopairs",{},{beta_cm_GW:0},{mobilityExponent:2.2}],
   ["short",{tau_n_fs:10,tau_p_fs:5}],["long",{tau_n_fs:100,tau_p_fs:50}],
   ["high",{},{energy_pJ:250}],["highDark",{mode:"dark"},{energy_pJ:250}],
   ["fine",{},{energy_pJ:250},{},{samples:24,growth:1.05}],
   ["pulse10ns",{},{fwhm_ps:10000},{mobilityExponent:2.2}],
   ["pair",{},cases[id+"_d20"].light],["overlap",{},cases[id+"_d0"].light]
 ]){
   run("intraband",id+"_fca_"+name,{device:p,light:light??{},time:{detail:"trace",...time},heat:{fca,...heat}});
 }
}
// At low fluence and long duration, changes in mobility can have the
// opposite sign to the mean pair signal. Preserve the same optical energy.
for(const [id,p] of Object.entries(devices)){
 for(const w of [.2,10,100,200,400,500,700,1000,2500,3500,4000,5000,7500,10000]){
   for(const kind of ["pairs","heat","both"]){
     const extra=kind==="heat"?{beta_cm_GW:0}:{};
     const temp=kind==="pairs"?{}:{heat:{fca:{},mobilityExponent:2.2}};
     run("bolometer",id+"_"+kind+"_w"+w,{device:p,light:{fwhm_ps:w,...extra},
       ...temp,time:{detail:"trace"}});
   }
 }
 for(const [name,time,device] of [["steps",dt(8),p],["grid",dt(3),{...p,...mesh(3)}]]){
   for(const w of [id==="bulk"?3500:400,10000]){
     run("bolometer",id+"_"+name+"_w"+w,{device,light:{fwhm_ps:w},
       heat:{fca:{},mobilityExponent:2.2},time:{...time,detail:"trace"}});
   }
 }
}
// ICMNE 2021 P1-30. The sharp-sided rectangular illumination and through-
// film source and drain differ from the Gaussian RF measurement.
for(const lambda_nm of [532,650])for(const drain_V of [.5,.75,1]){
 const device={stack:"soi",gate_nm:50,extension_nm:50,width_um:1,film_nm:50,junction_nm:50,box_nm:145,
   gate_V:0,back_V:0,drain_V,gradient_nm:2,oxide_nm:5,work_V:-.83,nx:12,access:8,nz:12};
 for(const [key,dev,w=1,samples=12] of [
   ["base",{}],["half",{},.5],["long",{},2],["gate2",{oxide_nm:2}],["gate10",{oxide_nm:10}],
   ["high",{work_V:-1.15}],["low",{work_V:-.55}],["lightBody",{acceptors_cm3:1e16}],
   ["heavyBody",{acceptors_cm3:3e17}],["finer",{nx:18,access:12,nz:18},1,24],
   ["rays",{}],["raysFine",{nx:18,access:12,nz:18},1,24],
   ["bodyTie",{body:"tied",tie_ps:5}],["interface",{interface_cm2:5e11}]
 ]){
   const name="bz"+lambda_nm+"v"+drain_V*100+"_"+key;
   const maps=["base","rays","bodyTie","finer","raysFine"].includes(key);
   const input={device:{...device,...dev},
     light:{side:"front",shape:"gate",transmission:1,lambda_nm,fwhm_ps:w,beta_cm_GW:0,
       interference:key.startsWith("rays")?"rays":"wave",
       energy_pJ:5e10*device.gate_nm*device.width_um*1e-15*w},
     time:{detail:maps?"full":"trace",bandwidth_GHz:0,samples,growth:1+1.2/samples,tail_ps:39-3.5*w}};
   run("borzdov",name,input);
   if(maps)for(const t of [10,25])
     run("channel",name+"_"+t,{...input,time:{...input.time,tail_ps:t-1-3.5*w}});
 }
}
// Select transport parameters on just the 532 nm, 0.5 V curve.
// Keep thicknesses specified in the abstract unchanged.
for(const lambda of [532,650])for(const vd of [50,75,100]){
 for(const kind of ["base","rays"]){
   const base=cases["bz"+lambda+"v"+vd+"_"+kind];
   for(const work of [83,99,115,131,147])for(const ND of [8,16,30])for(const oxide of [2,5,10]){
     const name="match"+lambda+"v"+vd+"_"+kind+work+"d"+ND+"x"+oxide;
     run("match",name,{...base,device:{...base.device,work_V:-work/100,donors_cm3:ND*1e17,oxide_nm:oxide},
       time:{...base.time,detail:"trace"}});
   }
 }
}
// Locked after ranking the 532 nm, 0.5 V cases. The collector verifies
// this choice before comparing the refined calculations.
for(const name of groups.match){
 if(!/_(base131d30x5|rays147d30x10)$/.test(name))continue;
 const a=cases[name];
 run("fineMatch","fine_"+name,{...a,device:{...a.device,nx:18,access:12,nz:18},
   time:{...a.time,samples:24,growth:1.05}});
}
// Isolate the artificial absorbing bottom contact. Fix the outside path
// at 120 um and the position of the focus relative to the gate.
for(const depth of [10,15,20,30,40,60,80,100,120]){
 const light={handle_um:120-depth};
 const device={stack:"bulk",bulk_nm:depth*1000};
 const time={tail_ps:1e6,detail:"trace"};
 for(const nz of [32,48,60]){
   run("wafer","wafer"+depth+"z"+nz,{device:{...device,nz,nx:14,access:4},light,time});
 }
 if([10,40,80,120].includes(depth)){
   for(const [name,nx,access,extra] of [
     ["full",20,6,{}],["time",14,4,dt(4)],["joint",20,6,dt(4)]]){
     run("wafer","wafer"+depth+name,{device:{...device,nx,access,nz:60},light,time:{...time,...extra}});
   }
 }
 if([10,20,40,80,120].includes(depth)){
   for(const srh_ns of [2,200]){
     run("wafer","wafer"+depth+"t"+srh_ns,{device:{...device,nz:48,nx:14,access:4,srh_ns},light,time});
   }
 }
 if([10,20,40,60,80,100,120].includes(depth)){
   for(const tie_ps of [25,1000,10000]){
     run("well","well"+depth+"t"+tie_ps,{device:{...device,nz:48,nx:14,access:4,
       wellDepth_nm:800,tie_ps},light,time});
   }
   if([10,40,80,120].includes(depth)){
     run("well","well"+depth+"fine",{device:{...device,nz:60,nx:20,access:6,wellDepth_nm:800},
       light,time:{...time,...dt(4)}});
   }
 }
}
module.exports={variants,rf,spot,biases,cases,groups,devices,aging,mesh,dt};
