"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const J=require("../src/junction.js"),I=require("../src/illumination.js");
const T=require("../src/transient.js"),M=require("../src/mos2d.js");
const input=require("../examples/borzdov37.json");
const near=(x,y,tol=1e-10)=>A.ok(Number.isFinite(x)&&Math.abs(x-y)<tol,x+" != "+y);
test("50 nm gate source excludes every contact cell and conserves incident energy",()=>{
 const d=J.settings(input.device),g=J.makeGrid(d),l=I.settings(input.light);
 const o=I.illuminate(d,g,l,true);
 near(o.report.gateIntensity_W_m2/5e10,1);
 near(o.report.born*l.energy_pJ**-1*o.report.photon*1e12,o.report.abs);
 near(o.report.born,293.03169493,1e-6);
 A.equal(g.j0,g.nz);A.equal(g.Z[g.nz],d.film_nm);
 for(let i=0;i<g.nx;i++)for(let j=0;j<g.nz;j++){
   const k=i*g.nz+j,open=Math.abs(g.x[i])<25;
   A.equal(o.pairs[k]>0,open);A.equal(o.fluence[0][k]>0,open);
   near(g.dop[k],g.dop[i*g.nz]);
 }
 A.throws(()=>J.settings({...d,junction_nm:51}));
 A.throws(()=>J.settings({...d,stack:"bulk",bulk_nm:90,junction_nm:90}));
});
test("rectangle is integrated over the exact illuminated part of a step",()=>{
 const l=I.settings(input.light),c=I.clocks(l)[0];
 near(T.fraction(-8,-.5,c),0);near(T.fraction(-2,-.25,c),.25);
 near(T.fraction(-.3,.3,c),.6);near(T.fraction(.25,8,c),.25);
 near(T.fraction(.5,8,c),0);
 for(const samples of [3,5,12]){
   const t=T.timeline(l,{clock:I.clocks(l)},T.settings({samples}));
   near(t.fractions.reduce((a,f)=>a+f[0],0),1);
   A.ok(t.edges.includes(-.5)&&t.edges.includes(.5));
 }
 for(const v of [{side:"back"},{offset_um:1},{second:{}},{objective:"vector"}])
   A.throws(()=>I.settings({...l,...v}));
});
test("phase-averaged power conserves energy and is independent of BOX thickness",()=>{
 for(const side of ["front","back"])for(const stack of ["bulk","soi"]){
   const l=I.settings({lambda_nm:650,beta_cm_GW:0,side,interference:"rays"});
   const p=J.settings({stack}),g=J.makeGrid(p),x=I.layer(p,g,l);
   near(x.R+x.abs+x.T,1);near(I.layer({...p,box_nm:500},g,l).abs,x.abs);
   if(stack==="bulk"&&side==="front")
     near(x.abs,(1-x.R)*(1-Math.exp(-x.alpha*g.thickness*1e-7)));
 }
 A.throws(()=>I.settings({objective:"vector",interference:"rays"}));
 A.throws(()=>M.simulate({mode:"optics",light:{interference:"rays",beta_cm_GW:1}}));
 const a=M.simulate({...require("../examples/rays37.json"),mode:"optics"});
 near(a.report.optics.born,126.52,.01);
});
test("reordered band solver with resistive terminal reproduces the unpermuted reference",()=>{
 for(const [stack,channel,load,expected] of [
   ["bulk","n",false,.1188205032033701],["soi","n",true,.007210815561944653],
   ["bulk","p",false,-.0818799699909886]]){
   const device={stack,channel,nx:8,access:2,nz:24};
   const time={tail_ps:50,growth:1.5,samples:4,...(load?{resistance_ohm:50,capacitance_fF:300}:{})};
   const r=M.simulate({device,time}),t=r.report.transient;
   near(t.ports.D.Q_fC,expected,1e-8);
   near(t.circuit.error_mA,0,1e-8);
   A.ok(!r.report.flags.includes("CHECK_BALANCE"));
   for(const [key,field] of [["excess_e","finalDn_cm3"],["excess_h","finalDp_cm3"]]){
     const count=r.fields.reduce((s,v)=>s+v[field]*v.dx_nm*v.dz_nm*3e-18,0);
     near(count,r.trace.at(-1)[key],1e-7);
   }
 }
});
test("distributed well path conserves current on a truncated contact cell",()=>{
 const device={stack:"bulk",nx:6,access:2,nz:12,bulk_nm:12000};
 const time={samples:4,growth:1.4,tail_ps:10000};
 const r=M.simulate({device:{...device,wellDepth_nm:653},time}),a=M.simulate({device,time});
 A.ok(r.report.transient.balance.kcl_mA<1e-8);
 A.ok(Math.abs(r.report.transient.ports.D.Q_fC-a.report.transient.ports.D.Q_fC)>.01);
 A.ok(!r.report.flags.includes("CHECK_BALANCE"));
 A.throws(()=>J.settings({stack:"soi",wellDepth_nm:1}));
 A.throws(()=>J.settings({...device,wellDepth_nm:12001}));
 A.throws(()=>J.settings({...device,bulk_nm:120001}));
});
