"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const X=require("../src/oxygen.js"),A=require("../src/oxide43.js"),R=require("../src/radial44.js");
const S=require("../src/scatter43.js"),M=require("../src/mobility44.js"),read=require("../tools/study-table.cjs");
const input=require("../examples/oxygen44.json");
function near(a,b,t=1e-8){
 assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),a+" vs "+b);
}
test("44: refinement switches are opt-in, bounded and do not change Compare's limits",()=>{
 for(const file of ["","-hot","-warm"]){
   const p=require("../examples/oxygen44"+file+".json");
   assert.deepEqual(X.parse(p),p);
 }
 for(const refinement of [0,1,2,3,4])assert.equal(X.parse({refinement}).refinement,refinement);
 for(const refinement of [-1,.5,5,Infinity,"2",null])assert.throws(()=>X.parse({refinement}));
 for(const beta_cmGW of [-2,-.01,Infinity,NaN,null,"2"])assert.throws(()=>X.parse({beta_cmGW}));
 for(const beta_cmGW of [-1,0,1.472])near(X.parse({beta_cmGW}).beta_cmGW,beta_cmGW);
 const p={pulses:1e7,seconds:1000};
 X.parse(p);assert.throws(()=>X.parse({...p,pulses:1e7+1}));
 assert.throws(()=>require("../src/compare.js").parse(p));
});
test("44: axial and radial hierarchies have fixed boundaries, no collapsed volumes",()=>{
 for(const focus_um of [0,2.4,8.2,50])for(const waist_um of [.5,1.7,60]){
   const c={...input,focus_um,waist_um},l=A.mesh({...c,refinement:1}),h=A.mesh({...c,refinement:4});
   assert.equal(h.z.length,4*(l.z.length-1)+1);
   l.z.forEach((v,i)=>near(v,h.z[4*i],1e-16));
   assert.ok(h.z.every((v,i)=>!i||v>h.z[i-1]));
   assert.equal(h.z[0],0);near(h.z.at(-1),351e-6,1e-16);
   assert.equal(h.nr,4*l.nr);assert.equal(h.rays,4*l.rays);
 }
});
test("44: regular and irregular Riccati-Bessel recurrence and zero field",()=>{
 for(const x of [.001,.1,1,2]){
   const [j,n]=R.basis(1,x);
   near(j,Math.sin(x)/x-Math.cos(x),1e-11);near(n,-Math.cos(x)/x-Math.sin(x),1e-11);
   const v=R.radial({value:()=>0,cut:.4},.32);
   assert.ok(v.cross(x)<1e-15);
 }
});
test("44: Numerov phase transport reproduces an analytic spherical well",()=>{
 const cut=.3,m=.32,u=.8,h=.00025;
 const vc=-R.kinetic*(u/cut)**2/m;
 const num=R.radial({value:r=>r<cut-h*.1?vc:Math.abs(r-cut)<h*.1?vc/2:0,cut},m,false,{step:h});
 for(const k of [.1,.5,1,2.5]){
   const ref=S.crossSection(k,cut*(Math.tan(u)/u-1),cut,5);
   near(num.cross(k),ref.partial_nm2,1e-6);
 }
 assert.throws(()=>num.cross(0));assert.throws(()=>num.cross(NaN));
});
test("44: electron and hole potentials have opposite signs, no arbitrary reference voltage",()=>{
 const rows=read("atomPotential44",600),orig=R.profiles(rows);
 const shifted=R.profiles(rows.map(r=>({...r,VO_eV:r.VO_eV+100})));
 for(const r of [.001,.053,.31,.375,.42]){
   near(orig.VO.value(r),shifted.VO.value(r),1e-10);
   if(r>=.38)near(orig.VO.value(r),0);
 }
 const inv={...orig.VO,value:x=>-orig.VO.value(x)};
 near(R.radial(orig.VO,.32,true).cross(.47),R.radial(inv,.32,false).cross(.47));
 assert.throws(()=>R.profiles(rows.slice(0,200)));
 assert.throws(()=>R.profiles(rows.map((r,j)=>j===5?{...r,VO_eV:Infinity}:r)));
 assert.throws(()=>R.profiles(rows,{cut:.2,taper:.3}));
});
test("44: fixed composition has zero contrast and Oi loss can be isolated",()=>{
 const model=M.create(),pop={VO:1e14,VO2:0,O:input.oxygen_cm3};
 for(const k of ["N","P"]){
   const before=model.evaluate(input,pop.VO,pop);
   near(before["atomPpm"+k],0);
   const onlyO=model.evaluate(input,pop.VO,{...pop,O:pop.O-1e14});
   assert.ok(onlyO["atomPpm"+k]>0);near(onlyO["atomFixedO"+k],0);
 }
 assert.throws(()=>model.evaluate(input,pop.VO,{...pop,VO2:-1}));
});
test("44: six staged populations reproduce the archived partial-wave mobilities",()=>{
 const a=read("oxygen44-metrics",6);
 for(const r of a){
   const m=M.evaluate(input,a[0].VO,r);
   for(const [k,v] of Object.entries(m))near(v,r[k],2e-7);
 }
 const both=a.at(-1);
 assert.equal(both.selective,1);assert.ok(both.removed_pct>55&&both.atomPpmN>0&&both.atomPpmP>0);
 near(both.VO,both.oldVO+both.newVO);
});
test("44: real field refinement is independent of the electrical quality",()=>{
 const a=X.setup({...input,quality:1,energy_nJ:.001,refinement:1,width_ps:300});
 const b=X.setup({...a.parameters,quality:2});
 const v=A.heat(a.c),w=A.heat(b.c);
 assert.equal(v.check.nz,w.check.nz);assert.equal(v.check.nr,w.check.nr);
 assert.equal(v.check.steps,w.check.steps);near(v.peak,w.peak,1e-7);
 assert.notEqual(a.g.x.length,b.g.x.length);
});
