"use strict";
// Uniform-medium drift benchmark, independent of the contact geometry.
// Launch electrons or holes in the middle of a much larger test domain
// so that no wall hit or injection can influence the estimated velocity.
const {controls}=require("../src/emc.js"),V=require("../src/valleys.js");
const F=require("../src/flight.js"),G=require("../src/inject.js"),P=require("../src/pic.js");
const {csv}=require("../src/experiment.js"),path=require("node:path"),fs=require("node:fs");
function uniform({hole=false,field_kV_cm=0,ion_cm3=3e17,temperature=300,
 particles=800,dt_fs=2,seed=2027,pre_ps=2,window_ps=4,override={}}={}){
 const p={access:2,nx:4,nz:6,film_nm:100000,extension_nm:25000,junction_nm:100000,
    gate_nm:50000,gradient_nm:1,acceptors_cm3:ion_cm3,donors_cm3:0};
 const g=P.grid(p),field={ex:new Float64Array(g.k).fill(field_kV_cm*1e-4),ez:new Float64Array(g.k)};
 const cfg={...controls,capacity:particles,...override};
 const tables=V.makeTables(temperature,cfg),bath=V.reservoir(temperature,hole),rand=G.stream(seed);
 const bank=F.particles({g,p,field},cfg,tables),ports=new Float64Array(4);
 for(let i=0;i<particles;i++)bank.add(0,50000,V.thermal(bath,rand),1,G.hash(seed+i),0);
 const dt=dt_fs/1000,nstep=Math.round(window_ps/dt);
 let x=0,z=0,e=0,samples=0;
 for(let j=-Math.round(pre_ps/dt);j<nstep;j++){
   bank.advance(dt,ports);bank.finishStep(dt);
   if(j>=0&&j%10===0){
     const m=bank.moments();
     x+=m.vx;z+=m.vz;e+=m.energy;samples++;
   }
 }
 const s=bank.summary();
 if(s.outN||s.outH||s.diffuse||s.specular||!samples)
   throw Error("Boundary reached in homogeneous flight");
 const vx=x/samples,velocity=(hole?1:-1)*vx;
 return {hole:+hole,field_kV_cm,ion_cm3,temperature,particles,dt_fs,seed,pre_ps,window_ps,
   holeRate:cfg.holeRate,max_eV:s.max_eV,upper:s.upperTable,valid:+!s.upperTable,
   vx_nm_ps:vx,vz_nm_ps:z/samples,velocity_1e7:velocity/100,
   mobility:field_kV_cm?100*velocity/field_kV_cm:null,energy_meV:1e3*e/samples,
   acoustic:s.acoustic,intervalley:s.f+s.g,optical:s.optical,impurity:s.impurity,
   heat_eV:s.phonon_eV,imbalance_eV:s.residual_eV};
}
if(require.main===module){
 const rows=[];
 for(const seed of [2027,33811,87383])for(const hole of [false,true]){
   for(const field_kV_cm of [0,5,20,50,100]){
     for(const dt_fs of [2,1])for(const holeRate of hole?[1,4]:[1]){
       const row=uniform({hole,field_kV_cm,seed,dt_fs,override:{holeRate}});
       console.log(seed,+hole,field_kV_cm,dt_fs,holeRate,row.vx_nm_ps,row.energy_meV,row.upper);
       rows.push(row);
     }
   }
 }
 fs.writeFileSync(path.resolve(__dirname,"../data/free38.csv"),csv(rows)+"\n");
}
module.exports={uniform};
