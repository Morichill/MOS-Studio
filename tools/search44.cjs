"use strict";
// Search on the original 2.23 meshes, independent of any extra refinement.
// Hold VO density, survival, O inventory, energy of VO+Oi and all
// microscopic parameters fixed. Only physical controls are varied.
const X=require("../src/oxygen.js"),A=require("../src/oxide43.js"),C=require("../src/compare.js");
const P=require("../src/passivate.js"),read=require("./study-table.cjs");
const {write}=require("./study41.cjs");
const base=Object.freeze({...require("../examples/oxygen43-rich.json"),
  bath_K:500,width_ps:10000,energy_nJ:420,pulses:750000,seconds:75});
function grid(){
 const out=[];
 for(const quality of [1,2,3]){
   const parameters={...base,quality};
   const {summary:v}=X.simulate(parameters);
   for(const row of v.metrics){
     const b=v.checks[row.state];
     const r={...parameters,...row,nz:v.laser.nz,nr:v.laser.nr,nt:v.laser.steps,thermal:v.laser.thermal,
       singleHazard:v.maxSinglePulseHazard,peakZ_um:v.laserPeak_um,photoFP:v.photoFP,thermalFP:v.thermalFP,
       Verror:b.V??0,Oerror:b.O??0};
     out.push(r);console.log("grid",r.quality,r.state,r.removed_pct,r.share_pct,r.peak_um,r.corePpmN,r.corePpmP,r.delta_mV);
   }
 }
 write("searchGrid44",out);
}
const counts=[100000,200000,300000,400000,500000,600000,700000,750000,800000,900000,1000000];
// Keep the thermal history for a given pulse. Only the pulse count and
// duration at constant frequency change between chemical solves.
function train(raw,pulses=counts){
 const {c,g,ctx,initial}=X.setup({...base,...raw});
 const h=A.heat(c),calc=X.microscopic(c,P.solve(ctx,initial,"before").m);
 return pulses.map(count=>{
   const params={...c,pulses:count,seconds:count/1e4};
   const u=A.prepare(params,g,h),{s,check}=A.integrate(params,g,u);
   const v=X.micro(calc,g,s);
   return {...base,...raw,pulses:count,seconds:params.seconds,peak_K:h.peak,surface_K:Math.max(...h.thermal.map(r=>r.surface_K)),
     residual_K:h.check.residualTemperature_K,peakZ_um:h.g.x[h.peakZ]*1e6,singleHazard:u.pulseHazard,
     generated_cm3:h.check.maxGenerated_cm3,peakPairs_cm3:h.check.peakPairs_cm3,
     ...C.locality(params,g,s),...X.population(s,g.index),corePpmN:v.corePpmN,corePpmP:v.corePpmP,Verror:check.V,Oerror:check.O};
 });
}
function sweep(){
 const out=[];
 // At 300 K include both the equal-energy and the nearly equal-peak
 // comparison. The lower-energy 500 K series brackets the selected point.
 for(const [bath_K,width_ps,energies] of [
   [300,10000,[420,478,482,486,488,490,494,498,502,504,506,508,510]],
   [500,10000,[400,405,410,415,418,420,422,425,430,435,440,445]],
   [500,300,[40,41,42,43,44,45]], [500,1000,[77,79,81,83,85,87]],
   [500,3000,[165,167,169,171,173,175,177,179]]
 ]){
   for(const energy_nJ of energies){
     const a=train({bath_K,width_ps,energy_nJ});
     const b=a.reduce((r,t)=>r.removed_pct>t.removed_pct?r:t);
     console.log("dose",bath_K,width_ps,energy_nJ,b.peak_K,b.pulses,b.removed_pct,b.share_pct,b.peak_um);
     out.push(...a);
   }
 }
 write("searchDose44",out);
}
// Min et al. JAP 106, 013102 (2009), fit to normalized zero-delay TPA
// signal, Eq. 5. This approximation is only used for the initial bath.
function beta(T){
 if(!Number.isFinite(T)||T<300||T>500)throw RangeError("TPA fit requires 300 to 500 K");
 return .8*Math.exp((T-300)/328);
}
function controls(){
 const out=[];
 for(const [name,bath_K,energy_nJ,beta_cmGW,count] of [
   ["warmTPA",500,345,beta(500),600000],
   ["warmTPA",500,420,beta(500),750000],
   ["coldMatched",300,488,beta(300),750000],
   ["coldBest",300,504,beta(300),400000],
   ["warmFixed",500,420,.8,750000],
   ["coldFixed",300,420,.8,750000],
   ["warmTPA",500,340,beta(500),600000],
   ["warmTPA",500,350,beta(500),600000]
 ]){
   const {c,g,ctx,initial}=X.setup({...base,bath_K,energy_nJ,beta_cmGW});
   let h;
   try{h=A.heat(c)}
   catch(error){
     if(error.code!=="MELT_LIMIT")throw error;
     console.log("melt",name,energy_nJ);
     out.push({choice:"melt",name,...base,bath_K,energy_nJ,beta_cmGW,pulses:count,seconds:count/10000});
     continue;
   }
   const b=P.solve(ctx,initial,"before");
   const calc=X.microscopic(c,b.m),thermal=h.thermal;
   const merge=[...counts,1250000,1500000,1750000,2000000,2500000,3000000,4000000];
   let best;
   function evaluate(pulses){
     const params={...c,pulses,seconds:pulses/10000},u=A.prepare(params,g,h);
     const {s,check}=A.integrate(params,g,u),r=C.locality(params,g,s),v=X.micro(calc,g,s);
     return {s,r:{name,...base,bath_K,energy_nJ,beta_cmGW,pulses,seconds:params.seconds,
       peak_K:h.peak,surface_K:Math.max(...thermal.map(t=>t.surface_K)),target_K:h.axisPeak,
       residual_K:h.check.residualTemperature_K,peakZ_um:h.g.x[h.peakZ]*1e6,
       one_nJ:h.check.one_nJ,two_nJ:h.check.two_nJ,fca_nJ:h.check.fca_nJ,absorbed_nJ:h.check.absorbed_nJ,
       pulseHazard:u.pulseHazard,energyResidual:h.check.thermal,Verror:check.V,Oerror:check.O,
       ...r,...X.population(s,g.index),corePpmN:v.corePpmN,corePpmP:v.corePpmP}};
   }
   const fixed=evaluate(count);
   for(const n of merge){
     const d=n===count?fixed:evaluate(n);
     if(!best||d.r.removed_pct>best.r.removed_pct)best=d;
   }
   for(const [choice,{r,s}] of [["fixed",fixed],["best",best]]){
     const v=P.solve(ctx,s,"after",b);
     const row={choice,...r,...C.layer(c,g,v,b),before_V:b.m.Vce_V,Vce_V:v.m.Vce_V,
       delta_mV:1e3*(v.m.Vce_V-b.m.Vce_V),tau_ns:v.m.tauLocal_ns,
       residual:v.m.residual,nu:v.m.neutrality,lookupError:v.m.lookupError};
     out.push(row);
     console.log("control",name,energy_nJ,choice,row.pulses,row.peak_K,row.removed_pct,row.share_pct,
       row.peak_um,row.corePpmN,row.corePpmP,row.delta_mV);
   }
 }
 write("searchCold44",out);
}
// Sturm & Reaves, TED 39, 81 (1992), eq. 11. Use their summed cross
// section only as a static sensitivity check at the bath temperature.
function carrier(){
 const out=[],beta_cmGW=beta(base.bath_K);
 const fca_cm2=(1.01+.51)*1e-12*base.bath_K*(base.wavelength_nm*1e-7)**2;
 for(const energy_nJ of [320,345,300,305,310,315,325]){
   const parameters={...base,beta_cmGW,fca_cm2,energy_nJ,pulses:600000,seconds:60};
   const {c,g,ctx,initial}=X.setup(parameters);
   const h=A.heat(c),b=P.solve(ctx,initial,"before");
   const u=A.prepare(c,g,h),{s,check}=A.integrate(c,g,u),r=C.locality(c,g,s);
   const v=X.micro(X.microscopic(c,b.m),g,s),a=P.solve(ctx,s,"after",b);
   const w={...parameters,peak_K:h.peak,surface_K:Math.max(...h.thermal.map(t=>t.surface_K)),
     one_nJ:h.check.one_nJ,two_nJ:h.check.two_nJ,fca_nJ:h.check.fca_nJ,absorbed_nJ:h.check.absorbed_nJ,
     Verror:check.V,Oerror:check.O,...r,...X.population(s,g.index),corePpmN:v.corePpmN,corePpmP:v.corePpmP,
     delta_mV:1e3*(a.m.Vce_V-b.m.Vce_V)};
   out.push(w);
   console.log("carrier",energy_nJ,w.peak_K,w.removed_pct,w.share_pct,w.peak_um,w.corePpmN,w.corePpmP,w.delta_mV);
 }
 write("searchFCA44",out);
}
// Quantify the thermal footprint. At each cell freeze Oi, suppress sources
// and transport and solve both directions exactly. This independent limit
// exercises exposure history, not an anneal at the maximum temperature.
function history(){
 const K=require("../src/anneal41.js"),out=[];
 for(const [name,bath_K,energy_nJ,beta_cmGW,pulses] of [
   ["coldMatched",300,488,.8,750000],["warmFixed",500,420,.8,750000],
   ["warmTPA",500,345,beta(500),600000],["warmTPA",500,420,beta(500),750000]
 ]){
   const parameters={...base,bath_K,energy_nJ,beta_cmGW,pulses,seconds:pulses/10000};
   const {c,g}=X.setup(parameters),h=A.heat(c),u=A.prepare(c,g,h),{s}=A.integrate(c,g,u);
   const r=C.locality(c,g,s);
   let hot_ns=0;
   for(let j=1;j<h.thermal.length;j++){
     const a=h.thermal[j-1],b=h.thermal[j];
     const low=Math.min(a.axis_K,b.axis_K),high=Math.max(a.axis_K,b.axis_K);
     if(high>1000)hot_ns+=(b.time_ns-a.time_ns)*(low>=1000?1:(high-1000)/(high-low));
   }
   let wsum=0,converted=0,formed=0,capture=0,release=0;
   for(let i=0;i<g.x.length;i++){
     const dz=Math.max(0,Math.min(g.faces[i+1],8.5)-Math.max(g.faces[i],7.5));
     if(!dz)continue;
     for(let j=0;j<u.rings;j++){
       const k=j*u.n+i,w=dz*u.weight[j],initial=w*g.initial[i];
       const a=K.cap*(u.D[k]+u.O[k])*c.oxygen_cm3*c.seconds,b=u.reverse[k]*c.seconds;
       wsum+=initial;capture+=initial*a;release+=initial*b;
       converted+=initial*(-Math.expm1(-a-b))*a/(a+b);
       formed+=w*c.survival*(u.photo[k]+u.thermal[k]);
     }
   }
   const row={name,...parameters,peak_K:h.peak,hot_ns,meanCapture:capture/wsum,meanRelease:release/wsum,
     chemistry_pct:100*converted/wsum,formed_pct:100*formed/wsum,removed_pct:r.removed_pct};
   console.log("history",name,energy_nJ,row.hot_ns,row.meanCapture,row.meanRelease,row.chemistry_pct,row.formed_pct,row.removed_pct);
   out.push(row);
 }
 write("searchHistory44",out);
}
function warm(){
 const {setup}=require("./grid43.cjs"),out=[];
 for(const refinement of [1,2,3]){
   const parameters={...base,energy_nJ:320,quality:2,refinement,pulses:600000,seconds:60,
     beta_cmGW:1.472,fca_cm2:1.8259e-17};
   const {run}=setup(parameters),r=run(.001,undefined,true);
   out.push({...parameters,...r});
   console.log("warm",refinement,r.nz,r.nr,r.nt,r.peak_K,r.surface_K,r.removed_pct,r.share_pct,r.peak_um,
     r.corePpmN,r.corePpmP,r.delta_mV);
 }
 write("searchWarm44",out);
}
function audit(){
 const assert=require("node:assert/strict");
 const g=read("searchGrid44",18),d=read("searchDose44",495),c=read("searchCold44",16);
 const f=read("searchFCA44",7),h=read("searchHistory44",4);
 const w=read("searchWarm44",3);
 const all=[...g,...d,...c,...f,...h,...w];
 for(const r of all){
   assert.ok(!Object.values(r).includes(null));
   for(const k of ["bind_eV","reverseScale","oxygen_cm3","density_cm3","survival","yieldPair","barrierVO_eV",
     "radius_um","center_um","iReturn","vo2StarFraction","waist_um","focus_um","wavelength_nm"])
     assert.equal(r[k],base[k]);
   assert.equal(r.seconds*10000,r.pulses);
   if(r.Verror!==undefined)assert.ok(r.Verror<1e-8&&r.Oerror<1e-8);
   if(r.absorbed_nJ!==undefined){
     assert.ok(Math.abs(r.one_nJ+r.two_nJ+r.fca_nJ-r.absorbed_nJ)<1e-9);
     assert.ok(r.one_nJ<1e-8&&r.two_nJ>0&&r.fca_nJ>r.two_nJ);
   }
 }
 for(const quality of [1,2,3]){
   const m=g.filter(t=>t.quality===quality);
   assert.deepEqual(m.map(t=>t.state),X.branches);
   const [,dark,ideal,,,both]=m;
   assert.ok(dark.removed_pct<.03&&ideal.removed_pct>both.removed_pct);
   assert.ok(both.removed_pct>59&&both.share_pct>62&&both.selective===1);
   assert.ok(both.delta_mV<0&&both.corePpmP>0&&both.corePpmN>0);
 }
 const select=(name,energy)=>c.find(t=>t.name===name&&t.energy_nJ===energy&&t.choice==="fixed");
 assert.equal(select("warmTPA",345).selective,1);
 assert.equal(select("warmTPA",420).selective,0);
 assert.ok(d.filter(t=>t.bath_K===300).every(t=>!t.selective));
 for(const r of h){
   assert.ok(r.meanRelease>0&&r.meanCapture>0&&r.hot_ns>0);
   assert.ok(Math.abs(r.removed_pct-select(r.name,r.energy_nJ).removed_pct)<1e-7);
 }
 for(const [i,t] of w.entries()){
   assert.equal(t.refinement,i+1);assert.equal(t.quality,2);
   assert.equal(t.beta_cmGW,1.472);assert.equal(t.fca_cm2,1.8259e-17);
   assert.equal(t.energy_nJ,320);assert.equal(t.pulses,600000);
   assert.ok(t.selective===1&&t.corePpmN>0&&t.corePpmP>0&&t.delta_mV<0);
   assert.ok(t.energyResidual<1e-8&&t.nu<1e-7&&t.lookupError<1e-7);
   assert.equal(t.before_V,w[0].before_V);
   assert.ok(Math.abs(t.delta_mV-(t.Vce_V-t.before_V)*1e3)<1e-9);
   if(i)assert.ok(t.nz>w[i-1].nz&&t.nr>w[i-1].nr&&t.nt>w[i-1].nt);
 }
 assert.ok(Math.abs(w[2].removed_pct-w[1].removed_pct)<.01);
 assert.ok(Math.abs(w[2].share_pct-w[1].share_pct)<.30);
 console.log("search44:",all.length,"records verified");
}
if(require.main===module){
 const jobs={grid,sweep,controls,carrier,history,warm,audit},name=process.argv[2];
 if(!name)for(const job of Object.values(jobs))job();
 else if(Object.hasOwn(jobs,name))jobs[name]();
 else throw Error("Usage: node tools/search44.cjs [grid|sweep|controls|carrier|history|warm|audit]");
}
