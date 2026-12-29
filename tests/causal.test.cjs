"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,C=globalThis.CausalPump;
const close=(a,b,tol=1e-11)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<tol,`${a} vs ${b}`);

test("A matched slab is transparent and a passive slab is contractive in both parity channels",()=>{
 const n=3.48,k0=2*Math.PI/1.55e-6,d=.31e-6;
 const straight=C.slab(n,k0,d,n*n,0);
 close(straight[0],1);close(straight[1],0);close(straight[2],1);close(straight[3],0);
 for(const im of [0,.5,20,110]){
   const [pr,pi,mr,mi]=C.slab(n,k0,d,1,im);
   for(const p of [pr*pr+pi*pi,mr*mr+mi*mi]){
     assert.ok(p<=1+1e-12);
     if(!im)close(p,1);
   }
 }
});

test("The slab two-port agrees with a separate transfer calculation",()=>{
 const n0=3.48,k0=2*Math.PI/1.55e-6,d=.31e-6,n=1.42,k=.91,att=L.vec(1);
 const [pr,pi,mr,mi]=C.slab(n0,k0,d,n*n-k*k,2*n*k);
 const R=globalThis.SiFront.column(0,0,1,0,[d],n0,k0,[n],[k],att);
 close(((pr-mr)**2+(pi-mi)**2)/4,R);
 close(((pr+mr)**2+(pi+mi)**2)/4,(1-R)*Math.exp(-att[0]*d));
 for (const epsilon of [-3,0]) {
   const [er,ei,or,oi]=C.slab(n0,k0,d,epsilon,0);
   close(er*er+ei*ei,1);close(or*or+oi*oi,1);
 }
});

test("Radial diffraction preserves annular power for all three focusing harmonics",()=>{
 const p={...L.preset("wangCausal"),pumpSpan:3},b=L.beam(p),g=L.mesh(p,b);
 for(let order=0;order<3;order++){
   const re=Float64Array.from(g.radius,r=>Math.exp(-((r*1e6)**2))),im=L.vec(g.nr);
   const total=()=>re.reduce((a,v,i)=>a+v*v+im[i]*im[i],0);
   const initial=total(),prop=C.diffraction(g,order,.1e-6,2*Math.PI*b.n/(p.lambda*1e-9));
   for(let j=0;j<20;j++)prop(re,im,0);
   close(total(),initial);
 }
 const v=C.launch(p,b,g,p.focus*1e-6,b.waist,true),s=C.launch(p,b,g,p.focus*1e-6,b.waist,false);
 close(v.parts.reduce((a,x)=>a+x),1);close(s.parts[0],1);
 assert.ok(v.parts[1]>.005&&v.parts[2]>0);
});

test("A buried slab returns a pulse only after both optical flight times",()=>{
 const p={...L.preset("wangCausal"),energy:.01,energyB:0,widthB:.2,delayB:0,tail:3,
   pumpSpan:3,pumpRadius:5,alpha:0,beta:0,kerr:0,vectorPump:false};
 const b=L.beam(p),g=L.mesh(p,b),time=L.timeline(p,b),solver=C.make(p,b,g,time);
 const density=L.vec(g.k),liquid=L.vec(g.k),counts=L.vec(g.k),dose=L.vec(g.k),F=L.vec(g.k);
 const reflector=g.pump.start+5;
 for(let j=0;j<g.nr;j++)density[reflector*g.nr+j]=2e26;
 const expected=-2*p.width+2*(g.z[reflector]-g.z[g.pump.start])*b.n/L.c*1e12;
 let first=null;
 for(let s=1;s<time.ts.length;s++){
   const dt=(time.ts[s]-time.ts[s-1])*1e-12;
   solver.step(s,dt,density,counts,dose,F,liquid);
   if(first===null&&solver.returned().returnA>0)first=s;
 }
 assert.ok(first>0);
 assert.ok(time.ts[first]>=expected-2*g.pump.tick*1e12);
 assert.ok(time.ts[first-1]<=expected+2*g.pump.tick*1e12);
 const r=solver.finish();
 assert.ok(r.reflected>0&&r.A.error<1e-8);
});

test("Adaptive indicators insert smaller cells only where marked",()=>{
 const p={...L.preset("wangCausal"),pumpSpan:6},b=L.beam(p),g=L.mesh(p,b);
 const fake={b,g,field:{nMax:L.vec(g.k),melt:L.vec(g.k)}};
 assert.deepEqual(C.refine(p,fake),[]);
 const local=g.pump.start+1;
 fake.field.nMax[local*g.nr]=1e21;
 const marks=C.refine(p,fake);
 assert.equal(marks.length,1);
 const refined=L.mesh(p,b,marks);
 assert.ok(refined.pump.sizes.length>g.pump.sizes.length);
 close(refined.pump.left,g.pump.left);close(refined.pump.right,g.pump.right);
});

test("Causal pump is wired into the material solver and preserves dark energy",()=>{
 const p={...L.preset("wangCausal"),energy:0,energyB:0,widthB:.2,delayB:0,tail:2,pumpSpan:3};
 const r=X.run(p);
 assert.ok(r.pair.causal);
 assert.equal(r.absorbed,0);
 assert.equal(r.signal.at(-1).Tmax,p.T0);
 assert.ok(Math.max(...Object.values(r.check))<1e-9);
});
