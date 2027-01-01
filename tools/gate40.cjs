"use strict";
// Dark nMOS control. Only fixed oxide charge and the interface DOS change.
// All chemical and thermal effects of a possible treatment are external inputs.
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path");
const L=require("../src/physics.js"),D=require("../src/device.js"),M=require("../src/mos.js");
const {csv}=require("../src/experiment.js");

const changes=[
 ["reference",0,0],["oxideMinus",-1.5e11,0],["oxidePlus",1.5e11,0],
 ["passivate",0,-2.8e11],["passivateMinus",-1.5e11,-2.8e11],
 ["addTraps",0,2.8e11]
];

function settings(stack,quality){
 return L.validate({...L.preset("mosInterface"),stack,quality,damage:"off",energy:0,
   dit0:3e11,deltaDit:0,deltaOx:0,oxidePos:.15,film:80,box:145,backBias:0,
   vg:.7,vd:.05,vgMin:0,vgMax:1.3});
}

// Search independently on each mesh, at zero electron quasi-Fermi potential.
// No extrapolation or use of the analytical voltage shift in this search.
function matchSheet(model,target,lo,hi){
 assert.ok(Number.isFinite(target)&&target>0&&Number.isFinite(lo)&&Number.isFinite(hi)&&lo<hi);
 if(!(model.solve(lo,0).ns<=target&&target<=model.solve(hi,0).ns))
   throw RangeError("Sheet density outside gate bracket");
 for(let i=0;i<48;i++){
   const v=.5*(lo+hi),n=model.solve(v,0).ns;
   if(Math.abs(n-target)<=1e-11*target)return v;
   if(n<target)lo=v;else hi=v;
 }
 const v=.5*(lo+hi);
 if(!(Math.abs(model.solve(v,0).ns-target)<1e-8*target))throw Error("Sheet density did not converge");
 return v;
}

// Extract the source mobility from the incremental conductance as VDS -> 0.
// mA -> A. With ns in cm^-2, the result is in cm^2/(V s).
function conductanceMu(model,p,vg,ns){
 const R=p.contact*1e3/p.W;
 function secant(v){
   const i=model.current(vg,v)*1e-3,internal=v-R*i;
   assert.ok(i>0&&internal>0);
   return p.L*i/(p.W*L.q*ns*internal);
 }
 return 2*secant(.0005)-secant(.001);
}

function series(stack,quality){
 const p=settings(stack,quality),g=L.mesh(p,L.beam(p)),zero=L.vec(g.nz),base=D.gate(p);
 const variants=changes.map(([kind,deltaOx,deltaDit])=>{
   const input=L.validate({...p,deltaOx,deltaDit});
   const model=M.make(input,g,zero,true,base);
   return {kind,deltaOx,deltaDit,model};
 });
 const ref=variants[0].model,ns0=ref.solve(p.vg,0).ns;
 const rows=[];
 // "local" starts at the same untreated 0.7 V point as "fixed".
 // "common" holds ns fixed even when switching grids or substrate type.
 for(const [mode,target] of [["fixed",ns0],["local",ns0],...[3e11,8.25e11,1.5e12].map(n=>["common",n])]){
   const v0=mode==="common"?matchSheet(ref,target,p.vgMin,p.vgMax):p.vg;
   const source=ref.solve(v0,0),i0=ref.current(v0,p.vd);
   for(const {kind,deltaOx,deltaDit,model} of variants){
     const vg=mode==="fixed"||model===ref?v0:matchSheet(model,target,p.vgMin,p.vgMax);
     const s=model.solve(vg,0),i=model.current(vg,p.vd);
     const muConduct=conductanceMu(model,p,vg,s.ns);
     // At fixed ns the unchanged silicon profile implies ΔVG=−(ΔQox+ΔQit)/Cox.
     const dQox=L.q*1e4*deltaOx*(1-p.oxidePos),dQit=s.it_Cm2-source.it_Cm2;
     const row={stack,quality,nodes:model.n,mode,kind,deltaOx_cm2:deltaOx,
       dit_cm2_eV:model.dit,deltaDit_cm2_eV:deltaDit,vd_V:p.vd,vg0_V:v0,vg_V:vg,
       shift_mV:1e3*(vg-v0),vt_V:model.Vt,deltaVt_mV:1e3*(model.Vt-ref.Vt),
       target_cm2:target,ns_cm2:s.ns,nsPct:100*(s.ns/target-1),
       field_MVcm:s.field,psi_V:s.psi,dQox_Cm2:dQox,dQit_Cm2:dQit,
       gauss_Cm2:s.residual_Cm2,mu0:source.mu,mu:s.mu,muConduct,muPct:100*(s.mu/source.mu-1),
       i0_uA:1e3*i0,i_uA:1e3*i,iPct:100*(i/i0-1)};
     if(mode!=="fixed"){
       assert.ok(Math.abs(s.ns/target-1)<1e-8);
       assert.ok(Math.abs(vg-v0+(dQox+dQit)/base.C)<2e-8);
     }
     assert.ok(Object.values(row).every(v=>typeof v==="string"||Number.isFinite(v)));
     rows.push(row);
   }
 }
 return rows;
}

function calculate(){
 return ["bulk","soi"].flatMap(stack=>[1,2,3].flatMap(level=>series(stack,level)));
}
if(require.main===module){
 const rows=calculate();
 fs.writeFileSync(path.resolve(__dirname,"../data/gate40.csv"),csv(rows)+"\n");
 console.log("gate40",rows.length);
}
module.exports={settings,matchSheet,conductanceMu,calculate};
