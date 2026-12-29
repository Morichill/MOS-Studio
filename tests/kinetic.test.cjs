"use strict";
const {test}=require("node:test"),assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,K=globalThis.Kinetics;
const model=(overrides={})=>({...L.preset("fastFreeze"),...overrides});
const close=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),a+" != "+b);
test("Maxwell characteristics translate by a cell per time step in lossless silicon",()=>{
 const size=60,w=K.maxwell({n0:3.48,lambda:1550e-9,size,dx:1e-8,center:0,width:.08,medium:()=>{}});
 close(w.R,0);close(w.T,1);close(w.residual,0);assert.equal(w.centroid,null);
 for(let i=size-1;i<w.trace.length;i++)close(w.trace[i].transmitted,w.trace[i-size+1].incident);
});
test("A stationary Drude film tends toward the single-frequency scattering solution for a narrow probe",()=>{
 const n0=3.48,lambda=1550e-9,ne=2e26,d=800e-9,omega=2*Math.PI*L.c/lambda;
 const de=L.q**2*ne/(L.e0*.18*9.1093837e-31*(omega**2+9e28));
 const re=n0*n0-de,im=de*3e14/omega;
 const n=Math.sqrt(.5*(Math.hypot(re,im)+re)),k=im/(2*n),att=[0];
 const R=SiFront.column(0,0,1,0,[d],n0,omega/L.c,[n],[k],att),T=(1-R)*Math.exp(-att[0]*d);
 const slab=size=>Kinetics.maxwell({n0,lambda,size,dx:d/size,center:0,width:.08,medium:(t,dt,v)=>v.fill(ne)});

 const coarse=slab(40),fine=slab(160);
 close(fine.R,R,3e-5);close(fine.T,T,2e-4);
 assert.ok(Math.abs(coarse.T-T)>10*Math.abs(fine.T-T));
 assert.ok(fine.work>0);close(fine.residual,0);
});
test("A delayed return from a moving medium respects the round trip time",()=>{
 const w=K.maxwell({n0:3.48,lambda:1550e-9,size:80,dx:1e-8,center:0,width:.08,medium:(t,dt,v)=>{if(t>=0)v.fill(4e26,32)}});
 assert.ok(w.R>0);
 const start=w.trace.findIndex(v=>v.t_ps>=0);
 assert.equal(w.trace.findIndex(v=>v.reflected!==0),start+32);
 close(w.residual,0);
});
test("Local interference drives different first and second moments",()=>{
 const a=K.standing(3,3,0,0,0,0,0);
 close(a[0],1);close(a[1],1);close(a[2],0);
 const b=K.standing(3,3,0,0,0,.5,0);
 close(b[0],3);close(b[1],9);close(b[2],.25);
 const c=K.standing(3,3,0,0,3,.5,0);
 assert.ok(c[1]>c[0]**2);
});
test("Flux-limited excess energy is positive and conserved on a cylindrical nonuniform mesh",()=>{
 const p=model(),g=L.mesh(p,L.beam(p)),v=L.vec(g.k),idx=g.nr*Math.floor(g.nz/2);
 v[idx]=1e20;const total=L.sumVolume(g,v);
 K.energyFlux({...p,hotD:0},g)(v,1e-12);close(v[idx],1e20);
 K.energyFlux(p,g)(v,1e-12);close(L.sumVolume(g,v),total,1e-12);
 assert.ok(v.every(x=>x>=0)&&v[idx+1]>0&&v[idx+g.nr]>0&&v[idx]<1e20);
});
test("Half trapping at critical speed, remelting, solid phase epitaxy and unresolved front",()=>{
 const p=model(),step=(v,T=300)=>K.compete(0,0,1,0,v,T,1e-9,p);
 const half=step(p.vCrit);close(half[0],.5);
 assert.ok(step(5)[0]<half[0]&&step(50)[0]>half[0]&&step(15,1600)[0]<half[0]);
 close(step(null)[1],1);
 const r=K.compete(.4,.1,.2,.6,null,300,1e-11,p);
 close(r[0],.2);close(r[1],.05);
});
test("Delay score distinguishes missing inputs, extinction and strict ranking",()=>{
 const score=a=>K.compare(a.map((v,i)=>({delayB_ps:i,aResidual_um3:v})),[1,2]);
 assert.equal(score([1,0]),null);assert.equal(score([1,null,0]),null);
 assert.ok(score([1,0,0,1]).extinct);assert.ok(score([1,.1,.2,1]).separated);
 assert.ok(!score([1,1,1,1]).separated);assert.equal(score([0,0,0]).ratio,null);
});
test("One thermal cycle conserves all phases, accounts for regrowth and keeps MOS traps independent",()=>{
 const r=X.run(model()),s=X.summary(r),h=r.field;
 assert.ok(s.aResidual_um3>.05&&s.aResidual_um3<.07&&s.aSPE_um3>0&&s.probeR_formal>0);
 assert.equal(s.NtMax_cm3,0);assert.ok(h.backWave.some(x=>x>0));
 for(let j=0;j<r.g.k;j++)close(h.amorphous[j]+h.crystal[j]+h.undecided[j]+h.liquid[j],1);
 close(s.aMade_um3-s.aSPE_um3-s.aRemelt_um3,s.aResidual_um3);
 assert.ok(Math.max(...Object.values(r.check))<1e-8);
 const other=X.summary(X.run(model({thBare:1,thSeed:1,siteMix:.9,probeTime:20000})));
 close(other.aFormal_um3,s.aFormal_um3);assert.equal(other.probeR_formal,null);
});
test("Strong-field results cannot masquerade as validated residual volumes",()=>{
 const r=X.run(L.preset("wangMotion")),s=X.summary(r);
 assert.equal(r.status,3);assert.equal(s.aResidual_um3,null);assert.ok(s.aFormal_um3>0&&s.tLimit_ps<0);
 assert.equal(s.probeOverLimit,1);
 assert.ok(Math.max(...Object.values(r.check))<1e-8);
});
test("Kinetic series limits and mode restrictions",()=>{
 assert.equal(X.plan(model(),"hotD",0,3000,4)[1].p.hotD,1000);
 assert.throws(()=>X.plan(L.preset("wangFront"),"vCrit",1,15,2));
 for(const illegal of [{hotV:0},{hotD:-1},{phasePower:0},{speLength:0},{stack:"soi"},{emWave:"typo"}])assert.throws(()=>L.validate(model(illegal)));
});
test("Slower transfer uses bounded density interpolation and conservative face times",()=>{
 for(const [n,t] of [[0,1],[2,1],[3,2],[4,3],[10,3]])close(K.slowDown(n*1e26),t);
 const r=X.run({...L.preset("wangMotion"),epLaw:"density",ep:.4});
 assert.ok(Math.max(...Object.values(r.check))<1e-8);
 assert.ok(r.issues.some(x=>x.code==="ep-range"));
 assert.equal(X.summary(r).epLaw,"density");
});

test("Nested axial refinement preserves all original faces while refining the focus",()=>{
 const p={...model(),emWave:"iterated"};
 const basic=L.mesh(p,L.beam(p));
 const q={...p,gridZ:3,gridR:2};
 const fine=L.mesh(q,L.beam(q));
 const faces=new Set(fine.Z);
 assert.ok(basic.Z.every(x=>faces.has(x)));
 assert.ok(fine.nz>basic.nz&&fine.nr===2*basic.nr);
 close(L.sumVolume(basic,L.vec(basic.k).fill(1)),L.sumVolume(fine,L.vec(fine.k).fill(1)));
});
test("Iterated pump conserves energy and recovers transparent silicon",()=>{
 const p={...model(),emWave:"iterated",alpha:0,beta:0,kerr:0,parasitic:0};
 const r=X.run(p);
 assert.equal(r.absorbed,0);
 assert.equal(r.pair.reflected,0);
 assert.equal(r.pair.iteration.failed,0);
 close(r.transmitted,r.b.eff*r.b.energy);
});
test("Nonlinear pump tolerance has an observable residual and can be tightened",()=>{
 const p={...model(),emWave:"iterated",energyB:20};
 const coarse=X.run(p);
 const fine=X.run({...p,pumpTol:.0003});
 assert.ok(coarse.pair.iteration.residual<=p.pumpTol);
 assert.ok(fine.pair.iteration.residual<=.0003);
 assert.ok(fine.pair.iteration.maxIterations>=coarse.pair.iteration.maxIterations);
 assert.ok(Math.max(...Object.values(fine.check))<1e-8);
 assert.ok(fine.two>0);
});

test("The iterated pump recovers the small-signal two-photon limit",()=>{
 const p={...model(),energyB:.02,alpha:0};
 const b=L.beam(globalThis.PulsePair.second(p));
 const length=b.zr*(Math.atan((p.depth-p.focusB)*1e-6/b.zr)+Math.atan(p.focusB*1e-6/b.zr));
 const exact=b.beta*(b.energy*b.eff)**2*Math.sqrt(2*Math.log(2)/Math.PI)*length/(Math.PI*b.waist**2*p.widthB*1e-12);
 const small=X.run({...p,emWave:"iterated"});
 const refined=X.run({...p,emWave:"iterated",gridZ:2,gridR:2,gridT:2});
 assert.ok(Math.abs(small.two/exact-1)<.02);
 assert.ok(Math.abs(refined.two/exact-1)<.005);
 assert.ok(Math.abs(refined.two-exact)<Math.abs(small.two-exact));
});
