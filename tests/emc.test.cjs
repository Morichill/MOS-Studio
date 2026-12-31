"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const E=require("../src/emc.js"),P=require("../src/pic.js"),G=require("../src/inject.js");
const V=require("../src/valleys.js"),F=require("../src/flight.js"),J=require("../src/junction.js");
const {q,kB}=require("../src/physics.js"),{uniform}=require("../tools/free38.cjs");
const ref=require("../examples/smoke38.json");
const near=(x,y,tol=1e-10)=>A.ok(Number.isFinite(x)&&Math.abs(x-y)<=tol,x+" vs "+y);
function klein(energy=1){
 return {device:{...ref.device,nx:6,nz:6,access:3},light:{...ref.light,energy_pJ:energy,quadrature:4},
  emc:{seed:81431,dt_fs:3,weight:19,end_ps:.7,relax_ps:.1,bin_fs:30,detail:"full"}};
}
test("EMC validates physical scope, weights, memory, windows and aperture",()=>{
 for(const t of [{weight:0},{seed:0},{capacity:1},{minPhoto:.25},{screen_cm3:0},{bin_meV:0},
   {end_ps:.1},{dt_fs:0},{dt_fs:8},{capacitance_fF:300},{bin_fs:.5},{diffuse:2},{details:"full"}])
    A.throws(()=>E.settings({...ref,emc:t}));
 for(const d of [{channel:"p"},{body:"tied"},{stack:"bulk"},{body:"unknown"}])
    A.throws(()=>E.settings({...ref,device:d}));
 for(const d of [{extra:1},{groups:11},{fingers:0},{pitch_um:.001},{groups:1.5}])
    A.throws(()=>E.settings({...ref,...d}));
 const example=E.settings(ref);
 A.deepEqual(E.settings(example),example);
 A.throws(()=>E.simulate({...ref,emc:{capacity:128,weight:1}}),/capacity/);
});
test("Poisson LDL solve, discrete reciprocity and static field match FV Newton",()=>{
 const solve=P.factor(Float64Array.from([2,0,2,-1,2,-1]),3,1);
 solve([1,0,1]).forEach(v=>near(v,1));
 A.throws(()=>P.factor(new Float64Array(4),2,1));
 for(const inp of [ref,require("../examples/borzdov38.json")]){
   const p=E.settings(inp).device,{n,h,dc,g,field:f}=P.prepare(p);
   const v=J.material(p).V,d=h.map((z,i)=>z-n[i]);
   const original=f.update(d).slice();
   for(let a=0;a<g.k;a++){
     near(f.potential[a],v*dc.y[3*a],1e-11);
     near(f.weights.reduce((s,w)=>s+w[a],0),1);
   }
   for(let t=0;t<4;t++){
     near(P.Q*original[t],dc.charge_fC[t]);
     near(f.capacitance[t].reduce((s,w)=>s+w,0),0);
     for(let u=0;u<4;u++)near(f.capacitance[t][u],f.capacitance[u][t]);
   }
   const index=Math.floor(.61*g.k);
   d[index]+=1;
   const perturbed=f.update(d).slice();
   for(let t=0;t<4;t++)near(perturbed[t]-original[t],-f.weights[t][index],1e-8);
   f.shiftSource(.01,.01);
   const voltage=f.potential.slice(),charge=f.terminalQ.slice();
   f.update(d,.01);
   f.potential.forEach((v,a)=>near(v,voltage[a]));
   f.terminalQ.forEach((v,t)=>near(v,charge[t],1e-8));
 }
});
test("Kane ellipsoids conserve the optical excess energy and valley degeneracy",()=>{
 const rand=G.stream(103);
 for(const id of [0,1,2,3,4,5]){
   const targets=new Set(Array.from({length:4},(_,j)=>V.otherValley(id,(j+.5)/4)));
   A.equal(targets.size,4);A.ok(!targets.has(id)&&!targets.has(id^1));
 }
 for(let i=0;i<1000;i++){
   const e=rand()*2.2;
   const total=G.pair(e,rand).reduce((s,v)=>s+V.energy(v.px**2+v.py**2+v.pz**2,V.bands[v.band].alpha),0);
   near(total,e);
 }
});
test("Phonon factors satisfy detailed balance and emission thresholds",()=>{
 for(const T of [250,300,450])for(const id of [0,6,7]){
   const c=V.mechanisms(id,T,E.controls);
   for(let j=1;j<c.length;j+=2){
     const down=c[j],up=c[j+1];
     near(up.perDOS/down.perDOS,Math.exp(-q*up.delta/(kB*T)));
     near(V.dos(V.bands[down.target],down.delta*.5),0);
   }
 }
 const tables=V.makeTables(300,E.controls);
 for(const row of tables){
   for(let i=0;i<=row.last;i+=71){
     let prev=0;
     for(let j=0;j<row.stride;j++){
       const v=row.cumulative[i*row.stride+j];
       A.ok(v>=prev);prev=v;
     }
     near(prev,row.rates[i]);A.ok(row.imp[i]>=0);
   }
 }
});
test("Flux sampling at an ohmic contact is half-space, cosine weighted and hotter than bulk",()=>{
 const T=300,theta=kB*T/q,r=V.reservoir(T,true),rand=G.stream(237);
 let e=0,cos=0,vx=0;
 const count=24000;
 for(let j=0;j<count;j++){
   const p=V.thermal(r,rand,-1),b=V.thermal(r,rand);
   const w=p.px*p.px+p.py*p.py+p.pz*p.pz;
   A.ok(p.px<0);
   e+=w;cos-=p.px/Math.sqrt(w);vx+=Math.max(0,b.px*V.bands[b.band].vx);
 }
 near(e/count,2*theta,.001);
 near(cos/count,2/3,.008);
 near(vx/count,r.speed,1.1);
});
test("A single accelerating carrier obeys the free-flight law before its first collision",()=>{
 const p=E.settings(ref).device,dev=P.prepare(p),cfg={...E.controls,capacity:128,impurities:0,acoustic:0,phonons:0};
 dev.field.ex.fill(.005);dev.field.ez.fill(0);
 const b=F.particles(dev,cfg,V.makeTables(300,cfg)),into=new Float64Array(4);
 b.add(0,20,{band:0,px:0,py:0,pz:0},1,127,0);
 for(let i=0;i<20;i++)b.advance(.001,into);
 const v=V.bands[0].vx,px=-v*.5*.005*.020;
 near(b.moments().vx,v*px/Math.sqrt(1+2*px*px),1e-9);
 near(b.summary().kinetic_eV,V.energy(px*px,.5));
 near(b.summary().residual_eV,0);
 near(b.n.reduce((a,b)=>a+b),1);
});
test("Screened scattering thermal bath at zero field has small transverse drift",()=>{
 const result=uniform({particles:512,pre_ps:.2,window_ps:.7});
 A.ok(Math.abs(result.vx_nm_ps)<14&&Math.abs(result.vz_nm_ps)<14);
 A.ok(result.energy_meV>32&&result.energy_meV<52);
 near(result.imbalance_eV,0,1e-8);
 A.ok(result.intervalley&&result.acoustic&&result.impurity);
});
test("Common-random dark run has identically zero light response",()=>{
 const r=E.simulate(klein(0));
 A.equal(r.summary.pairs,0);
 for(const row of r.trace)for(const key of ["deltaD_mA","deltaS_mA","deltaN","deltaH","read_mA"])
   near(row[key],0,1e-13);
});
test("A snapshot deposits the same particle numbers and kinetic energies without perturbing currents",()=>{
 const chosen=klein(6);
 const a=E.simulate(chosen),b=E.simulate({...chosen,emc:{...chosen.emc,snapshot_ps:.12}});
 A.deepEqual(a.trace,b.trace);A.deepEqual(a.summary,b.summary);A.deepEqual(a.blocks,b.blocks);
 near(b.fields[0].time_ps,.12);
 A.throws(()=>E.settings({...chosen,emc:{...chosen.emc,snapshot_ps:1}}));
 for(const run of [a,b]){
   for(const group of run.blocks){
     const map=run.fields.filter(r=>r.group===group.group),bins=run.spectrum.filter(r=>r.group===group.group);
     const sum=(rows,k)=>rows.reduce((s,v)=>s+v[k],0);
     A.equal(bins.length,81);
     near(sum(map,"electrons"),sum(bins,"N"),1e-8);
     near(sum(map,"holes"),sum(bins,"H"),1e-8);
     near(sum(map,"energyN_eV"),sum(bins,"energyN_eV"),1e-8);
     near(sum(map,"energyH_eV"),sum(bins,"energyH_eV"),1e-8);
     if(run===a)near(sum(bins,"energyN_eV")+sum(bins,"energyH_eV"),group.kinetic_eV,1e-8);
   }
 }
});
test("A paired EMC run is repeatable and conserves species, electrode current and kinetic energy",()=>{
 const input=klein(6);
 const a=E.simulate(input),b=E.simulate(input);
 A.deepEqual(a,b);
 A.ok(a.summary.pairs>10&&a.fields.length===72&&a.trace.length>8);
 A.ok(a.summary.errorParticles<1e-6&&a.summary.errorKinetic_eV<1e-5&&a.summary.kcl_mA<1e-7);
 A.ok(a.blocks[0].absorbed&&a.blocks[0].emitted&&a.blocks[0].impurity);
 const altered=E.simulate({...input,emc:{...input.emc,seed:123}});
 A.notEqual(a.summary.peak_mA,altered.summary.peak_mA);
 near(a.summary.pairs,altered.summary.pairs,1e-8);
});
test("Grouping changes the optical distribution but preserves integrated dose",()=>{
 const counts=[];
 for(const groups of [1,3,5,10]){
   const cfg=E.settings({...ref,groups}),g=P.grid(cfg.device);
   const b=E.groupSources(cfg,g);
   A.equal(b.length,groups);
   A.equal(new Set(b.flatMap(r=>r.fingers)).size,20);
   counts.push(b.reduce((s,v)=>s+v.count*v.optical.report.born,0));
 }
 counts.forEach(v=>near(v,counts[0],1e-7));
});
test("Source node balances all electrodes with a finite external RC",()=>{
 const input=klein(10);
 const r=E.simulate({...input,emc:{...input.emc,resistance_ohm:50,capacitance_fF:100}});
 A.ok(r.summary.node_mV>0&&r.summary.kcl_mA<1e-7&&r.summary.load_mA<1e-9);
 const single=E.loadStep(-1,0,1,20,10,20);
 near(single.voltage,1/50);near(single.read,.4);near(single.residual,0);
 for(const row of r.trace)near(row.deltaS_mA+row.deltaD_mA+row.deltaG_mA+row.deltaB_mA,0,1e-8);
});
test("Separate source fluxes account for the signal including electrode and external charge",()=>{
 const src=klein(6);
 for(const [fieldMode,resistance_ohm] of [["dark",0],["coupled",0],["coupled",50]]){
   const r=E.simulate({...src,emc:{...src.emc,fieldMode,detail:"mechanisms",resistance_ohm}});
   A.equal(r.summary.flags.includes("PRESCRIBED_DARK_FIELD"),fieldMode==="dark");
   for(const v of r.trace){
     near(v.electron_mA+v.hole_mA+v.displacement_mA+v.external_mA,v.endRead_mA);
     if(!resistance_ohm)near(v.external_mA,0,1e-10);
   }
 }
 A.throws(()=>E.settings({...src,emc:{fieldMode:"dark",resistance_ohm:50}}));
});
test("Contact-free valence-band scaling leaves the electron clock and detailed balance unchanged",()=>{
 const base=V.makeTables(300,E.controls),alt=V.makeTables(300,{...E.controls,holeRate:4});
 for(const i of [25,100,500,2000]){
   for(const b of [0,6,7]){
     near(alt[b].rates[i],base[b].rates[i]*(b<6?1:4));
     near(alt[b].imp[i],base[b].imp[i]);
   }
 }
});
