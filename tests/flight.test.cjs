"use strict";
const A=require("node:assert/strict"),{test}=require("node:test");
const E=require("../src/emc.js"),P=require("../src/pic.js"),V=require("../src/valleys.js"),F=require("../src/flight.js");
const ref=require("../examples/smoke38.json");
function near(x,y,tol=1e-10){
 A.ok(Number.isFinite(x)&&Math.abs(x-y)<=tol,x+" != "+y);
}
function vacuum(){
 const cfg={...E.controls,integrator:"split",capacity:128,impurities:0,acoustic:0,phonons:0,diffuse:0};
 const {device:p}=E.settings(ref);
 const d=P.prepare(p),b=F.particles(d,cfg,V.makeTables(300,cfg));
 d.field.ex.fill(0);d.field.ez.fill(0);
 const flux=new Float64Array(4);
 function step(dt){
   b.advance(dt,flux);b.finishStep(dt);
 }
 return {d,b,step,flux};
}
test("Split drift follows a specular ray through repeated wall events in one step",()=>{
 const {b,d,step}=vacuum();
 const v=V.bands[6].vz*.12;
 b.add(0,5,{band:6,px:0,py:0,pz:.12},1,2,0);
 step((d.g.thickness*3+12)/v);
 near(b.moments().vz,-v);
 near(b.summary().kinetic_eV,.12**2);
 near(b.summary().specular,3);
 near(b.h.reduce((s,q)=>s+q,0),1);
 let z=0;
 for(let a=0;a<d.g.k;a++)z+=b.h[a]*d.g.z[a%d.g.nz];
 near(z,d.g.thickness-17,1e-9);
});
test("A ray crossing several voxels exits the correct electrode after a BOX reflection",()=>{
 const {b,d,step,flux}=vacuum();
 const {r,thickness}=d.g;
 const a=.1,bz=a*(thickness-5)/r;
 b.add(0,thickness-5,{band:6,px:a,py:0,pz:bz},2,196,0);
 step(1.1*r/(V.bands[6].vx*a));
 A.equal(b.size(),0);
 near(flux[0],0);near(flux[1],-2);
 near(b.summary().specular,1);near(b.summary().outH,2);
 near(b.summary().residual_eV,0);
});
test("Split field kicks use both times and the actual creation time",()=>{
 const {d,b,flux}=vacuum();
 const p0=.025,dt=.002,span=.00075,v=V.bands[7].vx;
 b.add(0,20,{band:7,px:p0,py:0,pz:0},.2,50,span);
 d.field.ex.fill(.005);
 b.advance(dt,flux);
 const half=p0+.25*v*.005*span;
 near(b.moments().vx,v*half,1e-8);
 d.field.ex.fill(.011);b.finishStep(dt);
 const end=half+.25*v*.011*span;
 near(b.moments().vx,v*end,1e-8);
 near(b.summary().work_eV,.2*(end*end-p0*p0));
 near(b.summary().residual_eV,0);
});
test("Split particle transport is paired for a prescribed field and self-consistent with a load",()=>{
 const d={...ref.device,nx:6,nz:6,access:3};
 for(const options of [{fieldMode:"dark"},{resistance_ohm:50,capacitance_fF:300}]){
   const cfg={...ref,device:d,light:{...ref.light,energy_pJ:0},
     emc:{...ref.emc,integrator:"split",detail:"mechanisms",...options}};
   const dark=E.simulate(cfg);
   near(dark.summary.peak_mA,0);
   cfg.light.energy_pJ=50;
   const r=E.simulate(cfg);
   A.ok(r.summary.peak_mA>0);
   A.ok(r.summary.kcl_mA<1e-7&&r.summary.load_mA<1e-8&&r.summary.errorKinetic_eV<1e-5);
   for(const v of r.trace)near(v.electron_mA+v.hole_mA+v.displacement_mA+v.external_mA,v.endRead_mA);
 }
 A.throws(()=>E.settings({...ref,emc:{integrator:"accidental"}}));
});
