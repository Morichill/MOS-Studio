"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const J=require("../src/junction.js"),D=require("../src/drift.js"),L=require("../src/physics.js");
const small={nx:8,nz:7,access:3};
function near(a,b,tol=1e-10){
 A.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol,JSON.stringify({a,b,tol}));
}
test("2D geometry rejects inconsistent materials, mesh and body contacts",()=>{
 A.equal(J.settings({stack:"bulk"}).body,"tied");
 for(const bad of [{nx:8.5},{gate_nm:45},{stack:"bulk",body:"floating"},{donors_cm3:3e16},
   {film_nm:40},{nz:60,nx:120,access:32},{work_V:Infinity},{oops:false}])A.throws(()=>J.settings(bad));
});
test("cell areas, gate and junction faces, mirror symmetry",()=>{
 for(const stack of ["soi","bulk"]){
   const p=J.settings({stack,nx:15,nz:13}),g=J.makeGrid(p);
   near(g.Z[g.j0],p.junction_nm);near(2*g.X[p.access],-p.gate_nm);
   near(g.area.reduce((s,v)=>s+v),g.thickness*(p.gate_nm+2*p.extension_nm),1e-7);
   for(let i=0;i<g.nx;i++)for(let j=0;j<g.nz;j++)
     near(g.dop[i*g.nz+j],g.dop[(g.nx-1-i)*g.nz+j]);
 }
});
test("Scharfetter-Gummel Bernoulli function, derivative and drift limit",()=>{
 for(const x of [-60,-5,-.05,-.001,0,1e-12,.002,.1,1,6,40]){
   const b=J.bern(x);
   near(J.bern(-x),x+b);
   near(J.derivative(x,b),(J.bern(x+1e-5)-J.bern(x-1e-5))/2e-5,1e-8);
 }
 near(J.bern(0),1);near(J.bern(-300),300);
});
test("banded solve handles two independent right-hand sides and diagonal extremes",()=>{
 const n=19,h=4,w=2*h+1,M=new Float64Array(n*w);
 const u=Float64Array.from({length:n},(_,i)=>Math.sin(i)),v=u.map(i=>i*i-3);
 const b=new Float64Array(n),c=b.slice();
 for(let i=0;i<n;i++)for(let j=Math.max(0,i-h);j<=Math.min(n-1,i+h);j++){
   const k=i===j?14:Math.cos(i+2*j);
   M[i*w+h+j-i]=k;b[i]+=k*u[j];c[i]+=k*v[j];
 }
 J.solveBand(M,b,h,c);
 for(let i=0;i<n;i++){near(b[i],u[i]);near(c[i],v[i])}
 A.throws(()=>J.solveBand(new Float64Array(3),new Float64Array(1),1),/Singular/);
});
test("dynamic acceptor occupancy, detailed balance, capture and implicit Jacobian",()=>{
 const m=J.material(J.settings({level_eV:.03,sigma_n:3e-15,sigma_p:4e-16}));
 const evalAt=(n,h,old=.17,inv=.003)=>J.trap(m,n,h,old,inv,new Float64Array(9));
 const n=.03,h=.12,e=1e-7,r=evalAt(n,h);
 near(r[3]-r[4],.003*(r[0]-.17),1e-16);
 for(const [index,dn,dh] of [[0,1,2],[3,5,6],[4,7,8]]){
   near((evalAt(n+e,h)[index]-evalAt(n-e,h)[index])/(2*e),r[dn],1e-8);
   near((evalAt(n,h+e)[index]-evalAt(n,h-e)[index])/(2*e),r[dh],1e-8);
 }
 const eq=evalAt(n,m.ni*m.ni/n,1,0);near(eq[3],0,1e-20);near(eq[4],0,1e-20);
 near(eq[0],n/(n+m.n1));
});
test("equilibrium satisfies Boltzmann, Gauss and zero current for both stacks",()=>{
 for(const d of [{stack:"bulk"},{stack:"soi"},{stack:"soi",body:"tied"}]){
   const p=J.settings({...small,...d,drain_V:0,volume_cm3:1e15,backInterface_cm2:1e10});
   const m=J.material(p),g=J.makeGrid(p),dev=D.make(p,g),eq=dev.dc();
   near(eq.gauss_fC,0,1e-10);
   for(const v of eq.current)near(v,0,2e-12);
   for(let i=0;i<g.k;i++){
     near(eq.y[3*i+1]*eq.y[3*i+2]/(m.ni*m.ni),1);
     A.ok(eq.f[i]>=0&&eq.f[i]<=1);
   }
   const next=dev.evolve(eq,.01);
   near(next.ne,eq.ne,1e-7);near(next.nh,eq.nh,1e-7);
   for(const v of next.current)near(v,0,1e-9);
 }
});
test("contact charges give displacement current and both species budgets close",()=>{
 for(const device of [{stack:"bulk"},{},{body:"tied"}]){
   const p=J.settings({...small,...device,volume_cm3:3e16}),d=D.make(p),dc=d.dc();
   let prev=dc,active=0;
   for(const dt of [.02,.1,2,12,100]){
     const next=d.evolve(prev,dt,prev===dc?d.grid.area.map(()=>.002):null);
     near(next.errN,0,1e-5);near(next.errP,0,1e-5);near(next.errTrap,0,1e-6);
     near(next.kcl_mA,0,1e-9);near(next.gauss_fC,0,1e-9);
     near(next.transport_mA[2],0);
     for(const [j,value] of next.displacement_mA.entries())
       near(value*dt,next.charge_fC[j]-prev.charge_fC[j]);
     active=Math.max(active,Math.abs(next.current[2]));prev=next;
   }
   A.ok(active>1e-6);
 }
});
test("uniform oxide charge corresponds to the analytic flat-band translation",()=>{
 const p=J.settings(small),g=J.makeGrid(p),sheet=1.5e11;
 const shift=L.q*sheet*p.oxide_nm*1e-7/(p.dielectric*L.e0*.01);
 const dc=D.make(p,g,{oxide:g.x.map(()=>sheet)}).dc();
 const shifted=D.make({...p,gate_V:p.gate_V+shift},g).dc();
 near(dc.current[1],shifted.current[1],1e-12);near(dc.surface_V,shifted.surface_V,1e-12);
});
test("equilibrium spatial symmetry of mirrored beam at zero drain bias",()=>{
 const p=J.settings({...small,stack:"bulk",drain_V:0}),dev=D.make(p);
 const r=dev.evolve(dev.dc(),.3,dev.grid.area.map(()=>.0005));
 near(r.current[0],r.current[1],1e-12);A.ok(Math.abs(r.current[1])>1e-6);
});
