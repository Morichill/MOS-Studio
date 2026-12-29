"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,C=globalThis.CausalPump;

function model(params={}){
 return {...L.preset("wangFull"),energy:.01,energyB:.02,widthB:.4,delayB:.1,tail:3,
   focus:6,focusB:6,probeZ:6,depth:13,pumpSpan:3,...params};
}

test("Surface-to-focus pump generates carriers and heat before the old handoff",()=>{
 const r=X.run(model()),{g,p,pair}=r;
 assert.equal(pair.causal.left_um,0);
 assert.equal(pair.causal.full,true);
 assert.equal(pair.upstream,undefined);
 assert.ok(Math.abs(g.readDepth-p.photoDepth*1e-6)<1e-15);
 assert.ok(pair.causal.right_um>p.focus&&pair.causal.radius_um>p.pumpRadius);
 let absorbed=0,carriers=0,temperature=0;
 for(let i=0;i<g.nz&&g.z[i]<(p.focus-p.pumpSpan)*1e-6;i++){
   for(let j=0;j<g.nr;j++){
     const a=i*g.nr+j;
     absorbed+=r.field.absorbed[a]*g.volume[a];
     carriers=Math.max(carriers,r.field.nMax[a]);
     temperature=Math.max(temperature,r.field.tMax[a]);
   }
 }
 assert.ok(absorbed>0&&carriers>0&&temperature>0);
 assert.ok(Math.max(...Object.values(r.check))<1e-8);
 assert.equal(X.summary(r).pumpFull,true);
});

test("A longer matched window preserves the weak near-focus response",()=>{
 const p=model(),a=X.summary(X.run(p)),b=X.summary(X.run({...p,pumpSpan:6}));
 assert.ok(b.pumpRight_um>a.pumpRight_um);
 assert.ok(b.absorbed_nJ>a.absorbed_nJ);
 assert.ok(Math.abs((b.Tmax_K-p.T0)/(a.Tmax_K-p.T0)-1)<.01);
 assert.ok(Math.abs(b.nMax_cm3/a.nMax_cm3-1)<.01);
});

test("A return to the surface traverses all graded links twice",()=>{
 const p=model({energyB:0,alpha:0,beta:0,kerr:0,vectorPump:false,focus:25,focusB:25,probeZ:25,depth:32});
 const b=L.beam(p),g=L.mesh(p,b),time=L.timeline(p,b),solver=C.make(p,b,g,time);
 assert.ok(new Set(g.pump.sizes).size>1);
 const density=L.vec(g.k),liquid=L.vec(g.k),counts=L.vec(g.k),dose=L.vec(g.k),F=L.vec(g.k);
 const reflector=g.pump.sizes.findIndex((_,i)=>g.z[i]>7e-6);
 for(let j=0;j<g.nr;j++)density[reflector*g.nr+j]=2e26;
 const expected=-2*p.width+2*(g.z[reflector]-g.z[0])*b.n/L.c*1e12;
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


test("The short material time step follows the pulse to a 300 µm focus",()=>{
 const p=L.preset("wangFull"),b=L.beam(p),t=L.timeline(p,b);
 const arrival=p.focus*1e-6*b.n/L.c*1e12;
 const nearby=t.ts.filter((x,i)=>i>0&&x>arrival-p.width&&t.ts[i-1]<arrival+p.width);
 assert.ok(nearby.length>12);
 for(const x of nearby){
   const i=t.ts.indexOf(x);
   assert.ok(x-t.ts[i-1]<=p.width/9+1e-12);
 }
 assert.ok(t.ts.at(-1)>b.pair.right+p.tail+arrival);
});
