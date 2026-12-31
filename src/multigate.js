"use strict";
// A multi-finger transistor with one simultaneous AC load. Each finger
// resolves its own field. Identical mirrored optical sources share a block.
const M=require("./mos2d.js"),J=require("./junction.js"),D=require("./drift.js");
const P=require("./complementary.js"),I=require("./illumination.js"),T=require("./transient.js");
function layout(l,fingers,pitch,reverse){
 const map=new Map(),sym=reverse?-1:1;
 for(let j=0;j<fingers;j++){
   const center=(j-(fingers-1)/2)*pitch;
   const axis=sym*((j-Math.floor((fingers-1)/2))%2?-1:1);
   const shift=b=>({...b,offset_um:axis*(b.offset_um-center)});
   const beam=shift(l);
   if(l.second)beam.second=shift(l.second);
   const key=JSON.stringify([beam.offset_um,beam.second?.offset_um]);
   if(!map.has(key))map.set(key,{beam,count:0,indices:[]});
   const group=map.get(key);
   group.count++;group.indices.push(j);
 }
 return [...map.values()];
}
// Assemble the Schur complement of the entire network. Unknown potentials
// are scaled by VT inside each block. The external voltage uses volts.
function coupled(branches,circuit,dt){
 const {key,reference,conductance,capacitance,V}=circuit,inv=1/dt;
 const bias={...branches[0].state.bias};
 const old=bias[key]??0;
 bias[key]=old;
 let last=Infinity;
 for(const f of branches)f.block.begin(f.state);
 for(let it=0;it<40;it++){
   let rhs=(bias[key]-reference)*conductance+(bias[key]-old)*capacitance*inv;
   let schur=V*(conductance+capacitance*inv);
   for(const f of branches){
     f.block.assemble(bias,f.state,inv,f.add);
     if(last<1e-8)continue;
     const b=f.block.border();
     rhs+=f.count*b.rhs;schur+=f.count*b.schur;
   }
   if(last<1e-8){
     for(const f of branches)f.state=f.block.read(bias,f.state,inv,it);
     return it;
   }
   const delta=rhs/schur;
   let phi=Math.abs(delta);
   last=0;
   for(const f of branches){
     const u=f.block.correct(delta);
     phi=Math.max(phi,u.phi);last=Math.max(last,u.err);
   }
   if(!Number.isFinite(last))break;
   const alpha=Math.min(1,1.8/phi);
   bias[key]-=V*alpha*delta;
   for(const f of branches)f.block.move(alpha);
 }
 throw Error("Shared terminal Newton failed. Reduce time.growth or increase time.samples.");
}
function simulate(raw,progress=()=>{}){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid array settings");
 const {fingers=1,pitch_um,reverse=false,...input}=raw;
 const sign=input.device?.channel==="p"?-1:1;
 const cfg=M.settings(sign<0?P.dual(input):input);
 const {device:p,light:l,time:t}=cfg,idx=D.terms.indexOf(t.terminal);
 if(l.shape==="gate")throw Error("Specify a spatial beam for multiple fingers");
 const key=idx?"drain":"source",pitch=pitch_um??(p.gate_nm+2*p.extension_nm)/1000;
 if(!Number.isInteger(fingers)||fingers<1||fingers>128||!Number.isFinite(pitch)||pitch<=0||
   pitch*1e3+.000001<p.gate_nm+2*p.extension_nm||typeof reverse!=="boolean")
   throw Error("Invalid finger count, orientation or pitch");
 if(cfg.mode!=="pulse"||cfg.heat||t.shotSeed)throw Error("Array requires deterministic isothermal pulse mode");
 const g=J.makeGrid(p),V=J.material(p).V,branches=layout(l,fingers,pitch,reverse);
 if(24*g.k*(6*g.nz+5)*branches.length>536870912)throw Error("Large array, reduce mesh or finger count");
 const dc=D.make(p,g).dc(),reference=dc.bias[key]??0,capacitance=t.capacitance_fF;
 const conductance=t.resistance_ohm?1000/t.resistance_ohm:0;
 const circuit={V,reference,key,conductance,capacitance};
 const flags=new Set(),details=[];
 let expected=0,local=0;
 for(const f of branches){
   const b=I.settings(f.beam),o=I.illuminate(p,g,b),solver=D.make(p,g);
   const d=o.report;
   expected+=f.count*d.born*t.cycles;local=Math.max(local,d.local_cm3);
   for(const flag of M.diagnose({...cfg,light:b},d))if(flag!=="SMALL_PAIR_COUNT")flags.add(flag);
   f.opt=o;f.state=dc;f.add=new Float64Array(g.k);f.solver=solver;
   if(conductance)f.block=solver.network(dc,t.terminal);
   f.charge=0;
 }
 if(expected&&expected<100)flags.add("SMALL_PAIR_COUNT");
 const {edges,fractions}=T.timeline(l,branches[0].opt,t);
 const tau=t.bandwidth_GHz?1e3/(2*Math.PI*t.bandwidth_GHz):0;
 let Q=0,read=0,screen=0,peak=0,peak_ps=null,peakRaw=0,peakNode=0;
 let lastV=0,kcl=0,nodeError=0,generated=0,chargeError=0,iterations=0,loadQ=0;
 const rows=[{t_ps:edges[0],node_mV:0,device_mA:0,supply_mA:0,read_mA:0,device_fC:0,supply_fC:0,read_fC:0}];
 for(let j=1;j<edges.length;j++){
   const dt=edges[j]-edges[j-1],weights=fractions[j-1];
   for(const f of branches){
     f.add.fill(0);
     for(let w=0;w<5;w++)if(weights[w]){
       const source=f.opt.density[w];
       for(let k=0;k<g.k;k++)f.add[k]+=source[k]*weights[w];
     }
     if(!conductance)f.state=f.solver.evolve(f.state,dt,f.add);
   }
   if(conductance)iterations=Math.max(iterations,coupled(branches,circuit,dt));
   let current=0;
   for(const f of branches){
     const b=f.state;
     const excess=sign*(b.current[idx]-dc.current[idx]);
     current+=f.count*excess;f.charge+=excess*dt;
     kcl=Math.max(kcl,Math.abs(b.kcl_mA));
     generated+=f.count*b.born;
     chargeError=Math.max(chargeError,Math.abs(b.errN),Math.abs(b.errP),Math.abs(b.errTrap));
   }
   const delta=sign*((branches[0].state.bias[key]??0)-reference);
   const supply=current+capacitance*(delta-lastV)/dt;
   if(conductance)nodeError=Math.max(nodeError,Math.abs(supply+conductance*delta));
   const filtered=T.filter(read,supply,dt,tau);
   Q+=dt*current;read=filtered.end;screen+=filtered.area;loadQ+=supply*dt;
   if(Math.abs(read)>Math.abs(peak)){peak=read;peak_ps=edges[j]}
   if(Math.abs(current)>Math.abs(peakRaw))peakRaw=current;
   if(Math.abs(delta)>Math.abs(peakNode))peakNode=delta;
   rows.push({t_ps:edges[j],node_mV:1e3*delta,device_mA:current,supply_mA:supply,
     read_mA:read,device_fC:Q,supply_fC:loadQ,read_fC:screen});
   lastV=delta;
   progress(j,edges.length-1);
 }
 for(const f of branches)for(const j of f.indices)details.push({finger:j,offset_um:f.beam.offset_um,
   secondOffset_um:f.beam.second?.offset_um??null,pairs:f.opt.report.born*t.cycles,
   local_cm3:f.opt.report.local_cm3,Q_fC:f.charge});
 if(Math.abs(read)>Math.max(1e-10,.01*Math.abs(peak)))flags.add("MONITOR_OPEN");
 if(Math.abs(rows.at(-1).device_mA)>Math.max(1e-10,.01*Math.abs(peakRaw)))flags.add("TAIL_OPEN");
 if(kcl>1e-8||nodeError>1e-8||chargeError>1e-4||Math.abs(expected-generated)>1e-7*Math.max(expected,1))
   flags.add("CHECK_BALANCE");
 const summary={parameters:{...M.settings(input),fingers,pitch_um:pitch,reverse},
   blocks:branches.length,terminal:t.terminal,dc_mA:sign*fingers*dc.current[idx],pairs:expected,generated,
   local_cm3:local,peak_mA:peakRaw,readPeak_mA:peak,readPeak_ps:peak_ps,peakNode_mV:peakNode*1000,
   device_fC:Q,supply_fC:loadQ,read_fC:screen,last_mA:read,iterations,kcl_mA:kcl,
   nodeError_mA:nodeError,particleError:chargeError,flags:[...flags]};
 return {summary,rows,details:details.sort((a,b)=>a.finger-b.finger)};
}
module.exports={simulate,layout};
