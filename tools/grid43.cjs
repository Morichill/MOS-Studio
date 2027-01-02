"use strict";
// Repeat the transport solution at fixed bias on each mesh.
// Reuse the initial state for all doses, never the injection after treatment.
const X=require("../src/oxygen.js"),C=require("../src/compare.js");
const A=require("../src/oxide43.js"),P=require("../src/passivate.js");
const {write}=require("./study41.cjs");
function setup(raw={},opt={}){
 const {c,g,ctx,initial}=X.setup(raw),h=A.heat(c,opt);
 const b=P.solve(ctx,initial,"before");
 const calc=X.microscopic(c,b.m),temperature=Math.max(...h.thermal.map(x=>x.surface_K));
 const u=A.prepare(c,g,h),data={q:c.quality,energy_nJ:c.energy_nJ,pulses:c.pulses,oxygen_cm3:c.oxygen_cm3,
   nz:h.check.nz,nr:h.check.nr,nt:h.check.steps,chemZ:g.x.length,chemR:u.rings,
   peak_K:h.peak,surface_K:temperature,target_K:h.axisPeak,peakZ_um:h.g.x[h.peakZ]*1e6,
   pulseHazard:u.pulseHazard,edge:h.check.edgeFraction,energyResidual:h.check.thermal};
 function run(survival=c.survival,steps,device=false,method="both"){
   const params={...c,survival};
   const {s,check}=A.integrate(params,g,u,method,{steps});
   const r={...data,method,survival,effectiveYield:survival*c.yieldPair,steps:check.steps,
      ...C.locality(c,g,s),...X.population(s,g.index),...X.micro(calc,g,s),Verror:check.V,Oerror:check.O};
   if(device){
     const y=P.solve(ctx,s,method,b);
     Object.assign(r,C.layer(c,g,y,b),{before_V:b.m.Vce_V,Vce_V:y.m.Vce_V,delta_mV:1000*(y.m.Vce_V-b.m.Vce_V),
       ppmN:1e6*(y.m.muFixedN-b.m.muFixedN)/b.m.muFixedN,
       ppmP:1e6*(y.m.muFixedP-b.m.muFixedP)/b.m.muFixedP,
       tau_ns:y.m.tauLocal_ns,nu:y.m.neutrality,lookupError:y.m.lookupError});
   }
   return r;
 }
 return {c,u,h,g,run};
}
function grid(){
 const out=[];
 for(const raw of [{},{quality:2},{quality:3}]){
   const {run}=setup(raw);
   for(const [survival,name] of [[0,"ideal"],[.001,"both"],[.01,"both"],[.1,"both"]]){
     const r=run(survival,undefined,true,name);out.push(r);
     console.log(r.q,r.effectiveYield,r.removed_pct,r.corePpmN,r.corePpmP,r.layerNppm,r.delta_mV);
   }
 }
 write("grid43",out);
}
function convergence(){
 const out=[];
 for(const [variant,opt] of [["base",{}],["z",{axial:2}],["r",{radial:2}],["time",{temporal:2}],
    ["joint",{axial:2,radial:2,temporal:2}]]){
   const {run}=setup({},opt);
   for(const n of variant==="base"?[10,20,40,80,160,320]:[40]){
     const r=run(.001,n);out.push({variant,...r});
     console.log(variant,n,r.peak_K,r.removed_pct,r.corePpmN);
   }
 }
 write("convergence43",out);
}
if(require.main===module){
 if(!process.argv[2]||process.argv[2]==="grid")grid();
 if(!process.argv[2]||process.argv[2]==="convergence")convergence();
}
module.exports={setup,grid,convergence};
