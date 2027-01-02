"use strict";
// Independent optical histories for changes to material or laser. No fitted
// temperature, field or damage multiplier is used across the energies.
const A=require("../src/oxide43.js"),X=require("../src/oxygen.js"),C=require("../src/compare.js");
const {write}=require("./study41.cjs"),read=require("./study-table.cjs");
const ref=read("oxygen43-metrics",6)[0];
const grid=(key,values)=>values.map(t=>[key+"-"+t,{[key]:t}]);
const vary=[
 ["reference",{}],["irreversible",{reverseScale:0}],
 ...grid("iReturn",[.25,.5,1]),...grid("vo2StarFraction",[.001,.1167,1]),
 ...grid("vo2Scale",[0,.5,1.5,2,2.5,3,4]),...grid("radius_um",[.25,.35,.5,1]),
 ...grid("survival",[0,1e-5,1e-4,.002,.003,.01,.03,.1]),
 ...grid("pulses",[1,100,10000,50000,100000,300000,500000,1000000]),
 ...grid("fpBarrier_eV",[4,4.2,4.5,5,5.5,6]),...grid("fpOrder",[2,3]),
 ...grid("reverseScale",[.01,.1,10,100]),...grid("barrierVO_eV",[1.46,1.6,1.7,1.79,1.9,1.95,2,2.1]),
 ...grid("focus_um",[7.7,7.95,8.45,8.7]),...grid("fca_cm2",[0,1.3e-17,1.6e-17]),
 ...grid("waist_um",[.55,.6]),["rays",{propagation:"rays"}]
];
function family(){
 const a=[];
 for(const bind_eV of [1.1,1.35,1.6,1.85,2.1]){
   for(const energy_nJ of [48,50,52,54,56]){
     for(const oxygen_cm3 of [5e16,1e17,2e17,4e17,7e17,1e18]){
       a.push([[bind_eV,energy_nJ,oxygen_cm3].join("-"),{bind_eV,energy_nJ,oxygen_cm3}]);
     }
   }
 }
 return a;
}
function sweep(items){
 const rows=[];
 let last,h;
 for(const [name,settings] of items){
   const {c,g,parameters:p}=X.setup(settings);
   const id={name,...p};
   // Radius changes only the observation aperture and disk averaging.
   const key=JSON.stringify({...p,radius_um:0,oxygen_cm3:0,survival:0,pulses:0,vo2Scale:0,vo2StarFraction:0,iReturn:0});
   try{
     if(key!==last){h=A.heat(c);last=key}
     const u=A.prepare(c,g,h),{s,check}=A.integrate(c,g,u);
     const r={...id,status:"ok",...C.locality(c,g,s),...X.population(s,g.index),...X.micro(X.microscopic(c,ref),g,s),
       peak_K:h.peak,surface_K:Math.max(...h.thermal.map(x=>x.surface_K)),target_K:h.axisPeak,pulseHazard:u.pulseHazard,
       closure:Math.max(check.V,check.O)};
     rows.push(r);
     console.log(name,r.removed_pct.toFixed(2),r.share_pct.toFixed(1),r.corePpmN.toFixed(2));
   }catch(error){
     if(error.code!=="MELT_LIMIT")throw error;
     rows.push({...id,status:error.code});
   }
 }
 return rows;
}
if(require.main===module){
 write("oxygenMap43",sweep(family()));
 write("sensitivity43",sweep(vary));
}
module.exports={sweep,family,vary};
