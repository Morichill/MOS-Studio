"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser,C=globalThis.CausalPump;

function model(params={}){
 return {...L.preset("wangFull"),energy:.01,energyB:.02,widthB:.4,delayB:.1,tail:3,
   focus:6,focusB:6,probeZ:6,depth:13,pumpSpan:3,...params};
}
test("A decimal window ends on its intended cell face without rounding down one cell",()=>{
 const p={...L.preset("wangPupil"),pumpSpan:19.2};
 for(const gridZ of [1,2,3,4]){
   const q={...p,gridZ},g=L.mesh(q,L.beam(q));
   assert.ok(Math.abs(g.pump.right*1e6-319.2)<1e-10);
 }
 const partial={...p,pumpSpan:19.19};
 assert.ok(Math.abs(L.mesh(partial,L.beam(partial)).pump.right*1e6-318.8)<1e-10);
});

test("Cached pupil quadrature is independent of launch plane, collar and aperture order",()=>{
 const p=model({pumpLaunch:"surface"}),b=L.beam(p),g=L.mesh(p,b);
 const launch=(params,z,mesh)=>C.launch(params,b,mesh,p.focus*1e-6,b.waist,true,z,true);
 const first=launch(p,0,g);
 const altered={...p,collarA:.91,sphericalA:.25};
 assert.deepEqual(launch(altered,2e-6,g),launch(altered,2e-6,{...g}));
 const other={...p,pupilNA:p.pupilNA*.95};
 assert.deepEqual(launch(other,2e-6,g),launch(other,2e-6,{...g}));
 assert.deepEqual(launch(p,0,g),first);
});

test("Surface-to-focus pump generates carriers and heat before the old handoff",()=>{
 const r=X.run(model()),{g,p,pair}=r;
 assert.equal(pair.causal.left_um,0);
 assert.equal(pair.causal.full,true);
 assert.equal(pair.upstream,undefined);
 assert.ok(Math.abs(g.readDepth-p.photoDepth*1e-6)<1e-15);
 assert.ok(pair.causal.right_um>p.focus&&pair.causal.radius_um>p.pumpRadius);
 const diagnostic=X.summary(r);
 assert.ok(Math.abs(diagnostic.drudeZero_cm3/1.07054e21-1)<1e-5);
 assert.equal(diagnostic.drudeFraction,r.peaks.nMax.peak/diagnostic.drudeZero_cm3);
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
 const row=X.summary(r);
 assert.equal(row.pumpFull,true);
 assert.ok(row.innerPitch_um<=.24&&row.outerPitch_um<=.85);
 assert.ok(row.pupilLaplacian<1&&row.pupilLaplacian>0);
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


test("Peripheral and central annular spacings can be refined independently",()=>{
 const p=model({focus:25,focusB:25,probeZ:25,depth:32});
 const meshFor=v=>L.mesh(v,L.beam(v));
 const base=meshFor(p),inner=meshFor({...p,gridR:2,outerGridR:.5}),outer=meshFor({...p,outerGridR:2});
 assert.equal(base.rmax,inner.rmax);
 assert.equal(base.rmax,outer.rmax);
 assert.equal(base.fullRadial.innerPitch_um,outer.fullRadial.innerPitch_um);
 assert.equal(base.fullRadial.outerPitch_um,inner.fullRadial.outerPitch_um);
 assert.ok(inner.fullRadial.innerPitch_um<base.fullRadial.innerPitch_um*.52);
 assert.ok(outer.fullRadial.outerPitch_um<base.fullRadial.outerPitch_um*.52);
 assert.throws(()=>L.validate({...p,outerGridR:0}),/outerGridR/);
});

test("The entrance pupil reverses to the specified focal field on the mixed grid",()=>{
 const p=model({outerGridR:2,pumpDiffraction:4}),b=L.beam(p),g=L.mesh(p,b),focus=p.focus*1e-6;
 const k=2*Math.PI*b.n/(p.lambda*1e-9),modes=3;
 const f=C.surfaceLaunch(p,b,g,focus,b.waist);
 let ref=0;
 for(let i=1;i<g.pump.sizes.length;i++)if(Math.abs(g.z[i]-focus)<Math.abs(g.z[ref]-focus))ref=i;
 const expected=C.launch(p,b,g,focus,b.waist,p.vectorPump,g.z[ref]);
 const links=g.pump.sizes.slice(1).map((size,i)=>(size+g.pump.sizes[i])*g.pump.quantum/2);
 const longest=Math.max(...links);
 for(let i=0;i<ref;i++){
   for(let m=0;m<modes;m++)C.radialLink(p,g,m,links[i],k,longest)(f.re,f.im,m*g.nr);
 }
 for(let i=0;i<f.re.length;i++){
   assert.ok(Math.abs(f.re[i]-expected.re[i])<1e-10);
   assert.ok(Math.abs(f.im[i]-expected.im[i])<1e-10);
 }
});


test("An analytical surface pupil uses the same conservative split-link transport",()=>{
 const r=X.run(model({pumpLaunch:"surface",outerGridR:2,pumpDiffraction:4}));
 assert.equal(r.pair.causal.inputModel,"surface");
 assert.equal(X.summary(r).pumpDiffraction,4);
 assert.ok(r.absorbed>0);
 assert.ok(Math.max(...Object.values(r.check))<1e-8);
});


test("Oversized combinations are rejected before material-grid allocation",()=>{
 const p={...L.preset("wangFull"),focus:500,focusB:500,gridZ:4,gridR:4,outerGridR:4};
 assert.throws(()=>L.mesh(p,L.beam(p)),/Память оптических задержек/);
});

test("Full-window adaptation resolves axial contrast gradients without refining uniform plasma",()=>{
 const p=model({focus:25,focusB:25,probeZ:25,depth:32,gridZ:2,pumpAdapt:true});
 const coarse={...p,gridZ:1},b=L.beam(coarse),g=L.mesh(coarse,b);
 const pilot={g,b,field:{nMax:L.vec(g.k).fill(1e21),melt:L.vec(g.k)}};
 assert.deepEqual(C.refine(p,pilot),[]);
 const layer=Math.floor(g.pump.sizes.length/2);
 pilot.field.nMax[layer*g.nr]=0;
 const marks=C.refine(p,pilot);
 const nominal=L.mesh(p,b),refined=L.mesh(p,b,marks);
 assert.ok(marks.some(v=>v[2]===1));
 assert.ok(refined.pump.sizes.length>nominal.pump.sizes.length);
 assert.ok(refined.pump.sizes.some(v=>v>4));
 assert.equal(refined.pump.left,nominal.pump.left);
 assert.equal(refined.pump.right,nominal.pump.right);
});


test("The collar removes interface aberration and the residual starts at fourth order",()=>{
 const p={...model(),collarA:0,collarB:1},b=L.beam(p),focus=300e-6;
 assert.equal(C.pupilPhase(p,b,focus,0,0),0);
 assert.equal(C.pupilPhase(p,b,focus,1,1),0);
 const edge=C.pupilPhase(p,b,focus,1,0);
 assert.ok(edge>0);
 const small=C.pupilPhase(p,b,focus,.1,0);
 assert.ok(Math.abs(C.pupilPhase(p,b,focus,.05,0)/small-1/16)<.001);
 const residual=C.pupilPhase({...p,sphericalB:.25},b,focus,1,1);
 assert.ok(Math.abs(residual-Math.PI/2)<1e-14);
});

test("The Gaussian chirp preserves injected pulse energy and reports signed GDD",()=>{
 const p=model({chirpB:-12}),b=L.beam(p),g=L.mesh(p,b),time=L.timeline(p,b);
 const t=C.clock(p,b,g,time),power=t.power[1];
 let energy=0;
 for(let i=0;i<power.length;i++){
   if(!power[i])continue;
   energy+=power[i]*t.dt*(t.phases[1].re[i]**2+t.phases[1].im[i]**2);
 }
 assert.ok(Math.abs(energy/(p.energyB*1e-9*b.eff)-1)<1e-11);
 assert.ok(C.pulseBandwidth(p.widthB,p.chirpB).gdd<0);
 assert.ok(Math.abs(C.pulseBandwidth(p.widthB,p.chirpB).width0*Math.hypot(1,p.chirpB)-p.widthB)<1e-14);
 assert.ok(Math.abs(C.chirpPhase(.2,.4,-12)+C.chirpPhase(.2,.4,12))<1e-14);
});

for(const method of [{pumpRadial4:true},{pumpRadial4:true,pumpPade:true},{pumpRadial4:false,pumpPade:true}]){
test("Radial link is unitary and reversible "+JSON.stringify(method),()=>{
 const p=model({...method,pumpDiffraction:2}),b=L.beam(p),g=L.mesh(p,b);
 const k=2*Math.PI*b.n/(p.lambda*1e-9),distance=3.2e-6;
 for(let m=0;m<3;m++){
   const re=Float64Array.from(g.radius,r=>Math.sin(1e6*r)),im=Float64Array.from(g.radius,r=>Math.cos(1.3e6*r));
   const a=re.slice(),l=im.slice();
   const forward=C.radialLink(p,g,m,distance,k,distance),backward=C.radialLink(p,g,m,-distance,k,distance);
   forward(re,im,0);
   assert.ok(Math.abs(re.reduce((sum,v,i)=>sum+v*v+im[i]*im[i],0)-a.reduce((sum,v,i)=>sum+v*v+l[i]*l[i],0))<1e-10);
   backward(re,im,0);
   for(let j=0;j<re.length;j++){
     assert.ok(Math.abs(re[j]-a[j])<1e-11);
     assert.ok(Math.abs(im[j]-l[j])<1e-11);
   }
 }
});
}

test("A chirped aberrated input transports both arms through the normal entry point",()=>{
 const p=model({energy:.05,energyB:.07,width:.2,widthB:.35,chirpB:-3,collarA:.9,sphericalB:.1,pumpRadial4:true,pumpLaunch:"surface"});
 const r=X.run(p);
 assert.ok(r.pair.A.absorbed>0&&r.pair.B.absorbed>0);
 assert.ok(r.pair.causal.source.B.gdd<0);
 assert.ok(Math.max(...Object.values(r.check))<1e-8);
});


test("The envelope clock rejects an aliased source chirp",()=>{
 const p=model({chirpA:200}),b=L.beam(p),g=L.mesh(p,b);
 assert.throws(()=>C.clock(p,b,g,L.timeline(p,b)),/Фаза чирпа недоразрешена/);
});

test("Optical subcycling changes the optical clock independently of the material and mesh",()=>{
 const a=model({opticalTicks:1}),b={...a,opticalTicks:2};
 const coarse=X.run(a),fine=X.run(b);
 assert.deepEqual(coarse.g.Z,fine.g.Z);
 assert.deepEqual(coarse.g.R,fine.g.R);
 assert.deepEqual(coarse.signal.map(v=>v.t),fine.signal.map(v=>v.t));
 assert.equal(coarse.pair.causal.dt_fs,2*fine.pair.causal.dt_fs);
 assert.ok(Math.max(...Object.values(fine.check))<1e-8);
 assert.ok(Math.abs(coarse.absorbed/fine.absorbed-1)<.01);
 const row=X.summary(fine);
 assert.ok(row.heatQ10_um<=row.heatQ50_um&&row.heatQ50_um<=row.heatQ90_um);
 assert.ok(row.coreAbs_nJ<=row.absorbed_nJ);
 for(const opticalTicks of [0,1.5,5,NaN])assert.throws(()=>L.validate({...a,opticalTicks}));
});
test("A finer optical clock preserves the reflector round trip",()=>{
 for(const opticalTicks of [1,2,4]){
   const p=model({opticalTicks,energyB:0,kerr:0,beta:0,alpha:0,vectorPump:false});
   const b=L.beam(p),g=L.mesh(p,b),tick=g.pump.tick*1e12;
   const time={ts:Array.from({length:Math.ceil(.4/tick)},(_,i)=>-.4+i*tick)};
   const solver=C.make(p,b,g,time),density=L.vec(g.k),empty=L.vec(g.k);
   const i=6;
   density.fill(2e26,i*g.nr,(i+1)*g.nr);
   const expected=Math.round(2*(g.z[i]-g.z[0])*b.n/L.c/g.pump.tick);
   let first=-1;
   for(let j=1;j<time.ts.length;j++){
     solver.step(j,g.pump.tick,density,L.vec(g.k),L.vec(g.k),L.vec(g.k),empty);
     if(solver.returned().returnA>0){first=j;break}
   }
   assert.equal(first,expected+1);
 }
});

test("Padé [2/2] converges at fourth order in a two-ring eigenmode",()=>{
 // For m=0 and edges 0,1,2, the symmetric radial matrix has eigenvalues 0 and -8/3.
 const g={nr:2,area:[Math.PI,3*Math.PI],radius:[.5,1.5],R:[0,1,2],fullRadial:{}};
 const p={fullPump:true,pumpPade:true,pumpRadial4:false,pumpDiffraction:1};
 function error(count){
   const h=1/count,k=1;
   const move=C.radialLink(p,g,0,h,k,h);
   const re=new Float64Array([Math.sqrt(3)/2,-.5]),im=new Float64Array(2);
   for(let i=0;i<count;i++)move(re,im,0);
   return Math.hypot(re[1]+.5*Math.cos(-1/3),im[1]+.5*Math.sin(-1/3));
 }
 const e4=error(4),e8=error(8);
 assert.ok(e4/e8>15.8&&e4/e8<16.1);
});
