"use strict";
const {test}=require("node:test");
const A=require("node:assert/strict");
const V=require("../src/valleys.js"),P=require("../src/pic.js"),G=require("../src/inject.js");
const E=require("../src/emc.js"),{h,q,kB}=require("../src/physics.js");
const {teng}=require("../tools/cases38.cjs");
const ref=teng(1,.6,0),cap={contactDonors_cm3:9e18,contact_nm:25};
function near(a,b,tol=1e-10){
 A.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(Math.abs(b),1e-15),a+" vs "+b);
}
test("Fermi density and the half-space velocity reproduce the parabolic eta=0 integrals",()=>{
 // F_{1/2}(0)=(1-1/sqrt(2))*zeta(3/2); integral x/(exp(x)+1) dx = pi^2/12.
 const F=(1-1/Math.sqrt(2))*2.6123753486854883;
 for(const t of [250,300,450]){
   const Nv=V.bands.slice(6).reduce((s,b)=>s+2*(2*Math.PI*b.md*9.1093837015e-31*kB*t/(h*h))**1.5,0)*1e-24;
   const fd=V.fermiReservoir(t,true,Nv*F);
   near(fd.resolved,Nv*F,2e-12);
   A.ok(Math.abs(fd.eta)<1e-10);
   near(fd.speed,V.reservoir(t,true).speed*(Math.PI**2/12)/F,1e-8);
 }
});
test("The incident FD law reaches the classical limit and its flux increases with density",()=>{
 for(const t of [250,300,450])for(const hole of [false,true]){
   const classical=V.reservoir(t,hole);
   let prior;
   for(const density of [1e-14,.01,2.7,8.7,20]){
     const r=V.fermiReservoir(t,hole,density);
     if(!prior)near(r.speed,classical.speed,3e-4);
     else A.ok(r.eta>prior.eta&&r.speed>prior.speed);
     near(r.resolved,density,2e-12);
     prior=r;
   }
 }
 for(const v of [0,NaN,-1,Infinity,1e6])A.throws(()=>V.fermiReservoir(300,false,v));
});
test("Fermi incidence conserves direction, valley weights and the energy-weighted flux moment",()=>{
 for(const hole of [false,true]){
   const rand=G.stream(4472),r=V.fermiReservoir(300,hole,15),n=40000;
   let energy=0,cos=0,firstBand=0;
   for(let i=0;i<n;i++){
     const side=i%2?1:-1;
     const m=V.thermal(r,rand,side),s=m.px**2+m.py**2+m.pz**2;
     A.ok(side*m.px>0&&V.bands[m.band].hole===hole);
     energy+=V.energy(s,r.alpha);
     cos+=Math.abs(m.px)/Math.sqrt(s);
     firstBand+=+(m.band===r.start);
   }
   // Independent direct quadrature on a uniform E grid in eV.
   let expected=0,total=0;
   for(let i=0;i<20000;i++){
     const e=(i+.5)*.0001,w=e*(1+r.alpha*e)/(Math.exp(e/r.theta-r.eta)+1);
     expected+=w*e;total+=w;
   }
   near(energy/n,expected/total,.013);
   near(cos/n,2/3,.013);
   near(firstBand/n,r.flux[0]/r.flux.at(-1),.05);
 }
});
test("A finite contact changes the access reservoirs without changing the implant at the gate",()=>{
 const c=E.settings({...ref,emc:{...ref.emc,...cap}});
 const {device:p,emc}=c;
 const base=P.grid(p),g=P.grid(p,emc);
 A.deepEqual(base.dop,P.grid(p,{...cap,contactDonors_cm3:p.donors_cm3}).dop);
 for(const d of [0,5,12.5])A.equal(P.donorAt(p,cap,d),9e18);
 near(P.donorAt(p,cap,18.75),6e18);
 for(const d of [25,40,65])A.equal(P.donorAt(p,cap,d),p.donors_cm3);
 for(let a=0;a<g.k;a++){
   const i=Math.floor(a/g.nz),b=(g.nx-i-1)*g.nz+a%g.nz;
   if(g.r-Math.abs(g.x[i])>=cap.contact_nm)A.equal(g.dop[a],base.dop[a]);
   A.ok(Math.abs(g.dop[a]-g.dop[b])<1e-12);
   A.ok(Math.abs(g.ions[a]-g.dop[a]-2*p.acceptors_cm3*1e-18)<1e-12);
 }
 const prepared=P.prepare(p,emc),v=kB*p.temperature_K/q;
 prepared.field.update(prepared.h.map((x,i)=>x-prepared.n[i]));
 for(let i=0;i<g.k;i++)A.ok(Math.abs(prepared.field.potential[i]-v*prepared.dc.y[3*i])<1e-9);
 const supply=G.baths(prepared,emc).fluxes;
 near(supply[0],supply[2]);
 near(supply[1],supply[3]);
 A.ok(supply[0]>2.5*G.baths(P.prepare(p),emc).fluxes[0]);
});
test("Contact parameters are either resolved by two access cells or rejected",()=>{
 for(const value of [{contactDonors_cm3:1e17},{contactDonors_cm3:2.1e19},{...cap,contact_nm:2},
  {...cap,contact_nm:67},{contact_nm:0},{reservoir:"unknown"}]){
   A.throws(()=>E.settings({...ref,emc:{...ref.emc,...value}}));
 }
 A.equal(E.settings(ref).emc.reservoir,"mb");
 A.equal(E.settings(ref).emc.contactDonors_cm3,0);
});
test("A paired Fermi-injection control is exactly dark and retains charge and energy balances",()=>{
 const cfg={...ref,groups:1,light:{...ref.light,energy_pJ:0},
   emc:{...ref.emc,...cap,reservoir:"fd",dt_fs:3,weight:18,relax_ps:0,end_ps:.48,detail:"mechanisms"}};
 const res=E.simulate(cfg);
 A.equal(res.summary.peak_mA,0);
 A.ok(res.summary.incomingElectron_mA>31&&res.summary.incomingElectron_mA<34);
 A.ok(res.summary.flags.includes("FD_INJECTION_ONLY"));
 A.ok(res.summary.flags.includes("CONTACT_PROFILE"));
 A.ok(res.summary.errorParticles<1e-5&&res.summary.errorKinetic_eV<1e-4);
 for(const row of res.trace){
   A.equal(row.read_fC,0);A.equal(row.deltaH,0);A.equal(row.deltaN,0);
   near(row.limit_mA,res.summary.incomingElectron_mA);
 }
});
