"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const {settings,matchSheet,calculate}=require("../tools/gate40.cjs");
const L=require("../src/physics.js"),D=require("../src/device.js");

const rows=read("gate40",180);
const matched=rows.filter(r=>r.mode!=="fixed");
const C=3.9*8.8541878128e-12/5e-9,q=1.602176634e-19;
const Eg=1.17-4.73e-4*300**2/(300+636);
function close(a,b,tol=1e-9){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),a+" vs "+b);
}
function sibling(r,kind,quality=r.quality){
 const v=rows.find(s=>s.stack===r.stack&&s.quality===quality&&s.mode===r.mode&&
    s.target_cm2===r.target_cm2&&s.kind===kind);
 assert.ok(v);
 return v;
}

test("The dark control rebuilds every row without an optical dose or saved cache",()=>{
 const rebuilt=calculate();
 assert.equal(rebuilt.length,rows.length);
 for(const [i,row] of rebuilt.entries()){
   assert.deepEqual(Object.keys(row),Object.keys(rows[i]));
   for(const [key,value] of Object.entries(row)){
     if(typeof value==="number")close(value,rows[i][key],1e-8);
     else assert.equal(value,rows[i][key]);
   }
 }
});

test("Gate matching refuses an inaccessible sheet, a degenerate bracket and a discontinuity",()=>{
 const model={solve:v=>({ns:1e11*(1+v)})};
 close(matchSheet(model,1.37e11,0,1),.37);
 assert.throws(()=>matchSheet(model,3e11,0,1),RangeError);
 assert.throws(()=>matchSheet(model,0,0,1));
 assert.throws(()=>matchSheet(model,1e11,1,1));
 assert.throws(()=>matchSheet({solve:v=>({ns:v<.5?1:3})},2,0,1),/converge/);
});

test("Equal source density preserves the silicon profile and isolates the interface scattering term",()=>{
 assert.equal(matched.length,144);
 for(const r of matched){
   const b=sibling(r,"reference");
   close(r.ns_cm2,r.target_cm2,2e-10);
   close(r.field_MVcm,b.field_MVcm);close(r.psi_V,b.psi_V);
   close(r.dQox_Cm2,q*1e4*.85*r.deltaOx_cm2,1e-14);
   close((r.vg_V-b.vg_V)*C+r.dQox_Cm2+r.dQit_Cm2,0,2e-12);
   close(340*(1/r.mu-1/b.mu),Eg*r.deltaDit_cm2_eV/(2e12));
   if(r.kind.startsWith("oxide")){
     close(r.shift_mV,r.deltaVt_mV,1e-8);
     close(r.mu,b.mu);close(r.i_uA,b.i_uA);
   }
   if(r.kind==="passivateMinus"){
     const pass=sibling(r,"passivate");
     close(r.mu,pass.mu);close(r.i_uA,pass.i_uA);
     assert.ok(Math.abs(r.deltaVt_mV)<3&&r.muPct>13);
   }
   if(r.kind==="addTraps")assert.ok(r.muPct<0&&r.iPct<0);
 }
 // The interface scattering scale should change the gain while leaving
 // the electrostatic matching voltage and both sheet densities unchanged.
 const point=matched.find(r=>r.stack==="bulk"&&r.quality===2&&r.mode==="local"&&r.kind==="passivate");
 for(const [interfaceScale,gain] of [[5e11,26.76578],[1e12,13.51206],[2e12,6.78879]]){
   const p={...settings("bulk",2),deltaDit:point.deltaDit_cm2_eV,interfaceScale};
   const g=L.mesh(p,L.beam(p)),d=D.prepare({p,g,depth:L.vec(g.nz)});
   const after=d.final.mos.solve(point.vg_V,0);
   close(after.ns,point.target_cm2);
   close(after.field,d.initial.point.field);
   close(100*(after.mu/d.initial.mu-1),gain,1e-6);
 }
});

test("Oxide charge can change mobility and current in opposite directions at fixed gate bias",()=>{
 for(const r of rows.filter(r=>r.mode==="fixed")){
   close(r.vg_V,.7);
   if(r.kind.startsWith("oxide")){
     close(r.deltaVt_mV,-1e3*r.dQox_Cm2/C);
     assert.ok(r.muPct*r.iPct<0&&r.iPct*r.deltaOx_cm2>0);
   }
   if(r.kind==="passivate")assert.ok(r.muPct>0&&r.iPct>r.muPct);
 }
});

test("Small-drain conductance with the contact drop removed recovers the source mobility",()=>{
 for(const r of rows){
   assert.ok(r.gauss_Cm2>=0&&r.gauss_Cm2<1e-10);
   close(r.muConduct,r.mu,5e-6);
 }
 // Also check the public device path with zero volume density.
 for(const stack of ["bulk","soi"]){
   const p={...settings(stack,2),deltaDit:-2.8e11},g=L.mesh(p,L.beam(p));
   const initial=D.prepare({p,g,depth:L.vec(g.nz)});
   const r=rows.find(v=>v.stack===stack&&v.mode==="fixed"&&v.quality===2&&v.kind==="passivate");
   close(initial.initial.mu,r.mu0);close(initial.final.mu,r.mu);
   close(1e3*D.current(p,initial.final,p.vg,p.vd),r.i_uA);
 }
});

test("Two substrates and three common sheet densities converge under mesh refinement",()=>{
 for(const stack of ["bulk","soi"]){
   const states=rows.filter(r=>r.stack===stack&&r.mode==="common"&&r.quality===3);
   assert.equal(states.length,18);
   assert.deepEqual([...new Set(states.map(r=>r.target_cm2))],[3e11,8.25e11,1.5e12]);
   const coarseStep=[0,0,0],fineStep=[0,0,0];
   for(const fine of states){
     const medium=sibling(fine,fine.kind,2),coarse=sibling(fine,fine.kind,1);
     assert.deepEqual([coarse.nodes,medium.nodes,fine.nodes],[42,78,132]);
     close(medium.mu,fine.mu,4e-5);close(medium.i_uA,fine.i_uA,8e-5);
     assert.ok(Math.abs(medium.vg_V-fine.vg_V)<.00025);
     for(const [j,key] of ["vg_V","i_uA","mu"].entries()){
       coarseStep[j]=Math.max(coarseStep[j],Math.abs(coarse[key]-medium[key]));
       fineStep[j]=Math.max(fineStep[j],Math.abs(medium[key]-fine[key]));
     }
   }
   assert.ok(fineStep.every((v,j)=>v<=.5*coarseStep[j]));
 }
});
