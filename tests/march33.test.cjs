"use strict";
const test=require("node:test"),assert=require("node:assert/strict");
const M=require("../src/march.js"),L=globalThis.Laser,C=globalThis.CausalPump;
const R=require("../src/return-wave.js"),W=require("../tools/wang-analysis.cjs");
const D=require("../tools/memory33.cjs"),O=require("../tools/overlap33.cjs");
const read=require("../tools/study-table.cjs");
function near(a,b,t=1e-10){assert.ok(Math.abs(a-b)<=t,`${a} vs ${b}`)}
test("Lossless variable-step link conserves stored and travelling energy",()=>{
 for(const fs of [3,20,90]){
   const l=R.delayLine(fs*1e-15,2,12e-15);
   const re=new Float64Array(2),im=re.slice();
   let sent=0,received=0;
   for(let s=1;s<=400;s++){
     const dt=(s%13+1)*1.3e-15;
     const a=l.prepare(dt);
     const memory=l.energy();
     assert.equal(l.prepare(dt),a);
     assert.equal(l.energy(),memory);
     for(let j=0;j<2;j++){
       re[j]=Math.sin(s+j);im[j]=Math.cos(1.7*s-j);
       sent+=dt*(re[j]**2+im[j]**2);
       received+=dt*((re[j]*a+l.hr[j])**2+(im[j]*a+l.hi[j])**2);
     }
     l.commit(re,im,0,dt);
   }
   near((sent-received-l.energy())/sent,0,2e-13);
 }
});
test("A link delays a low-frequency envelope by the specified flight time",()=>{
 const l=R.delayLine(47e-15,1,12e-15),dt=10e-15;
 let weight=0,moment=0;
 for(let i=0;i<200;i++){
   const x=i===0?1:0,a=l.prepare(dt),y=a*x+l.hr[0];
   l.commit([x],[0],0,dt);
   weight+=y;moment+=i*y;
 }
 near(weight,1);near(moment,4.7);
});
test("The two launch arms have equal diffraction and can be superposed in the linear limit",()=>{
 const g={nr:2,nz:3,k:6,z:[1e-6,2e-6,3e-6],dz:[1e-6,1e-6,1e-6],volume:new Float64Array(6).fill(1e-20)};
 const field=new Float64Array([1,0,0,0,0,0]),zeros=new Float64Array(6);
 const input={re:field,im:zeros};
 function experiment(A,B){
   const links=[0,1,2].map(()=>((x,y,offset)=>{
     for(let j=offset;j<offset+6;j+=2){
       const a=x[j],b=x[j+1];x[j]=.8*a-.6*b;x[j+1]=.6*a+.8*b;
       const s=y[j],t=y[j+1];y[j]=.8*s-.6*t;y[j+1]=.6*s+.8*t;
     }
   }));
   const ports={entered:0,out:0,absorbed:0,radial:0,born:0,induced:0,tpa:0};
   const predict=(power,dt,n,l,dN,dU,cb)=>{for(let j=0;j<6;j++)cb(j,3.48**2,.001,.001,0,0)};
   const wave=R.make({o:M.options({bidirectional:true}),p:L.preset("wangPupil"),g,
     b:{n:3.48,m:{gap:1.12},photon:1e-19,eff:1,peak:1},input,modes:3,links,predict,
     damping:[[1,1],[1,1],[1,1]],ports});
   const dU=zeros.slice();
   wave.pass(1,1e-14,zeros,zeros,zeros.slice(),dU,A,B,20);
   wave.finish();
   near((ports.out+ports.absorbed+ports.reflected+ports.stored)/ports.entered,1,1e-10);
   return dU;
 }
 const a=experiment(1,0),b=experiment(0,1),c=experiment(.6,.4);
 assert.ok(a[0]>a[1]&&a[2]<a[3]);
 for(let j=0;j<6;j++){near(a[j]/b[j],1,1e-7);near(c[j]/a[j],1,1e-7)}
});
test("Independent pulse quadratures conserve input energies through overlap and sign reversal",()=>{
 for(const delay of [-50,-4,0,20,50]){
   const {ts,A,B,last}=M.clock(M.options({delay}));
   assert.ok(ts.every((t,i)=>!i||t>ts[i-1]));
   function energy(v){return v.reduce((sum,x,i)=>!i?0:sum+x*(ts[i]-ts[i-1])*.001,0)}
   near(energy(A),140);near(energy(B),400);assert.equal(A[last+1],0);
 }
});
test("Nested output windows do not remesh the common interior",()=>{
 const p=L.preset("wangPupil");
 const a=M.geometry(M.options({end:360}),p),b=M.geometry(M.options({end:400}),p);
 assert.deepEqual(a.z,b.z.slice(0,a.nz));assert.deepEqual(a.R,b.R);
 near(a.volume.reduce((u,v)=>u+v)/(Math.PI*a.rmax**2*360e-6),1,1e-11);
});
test("Compact wide-angle propagation is reversible on the uniform annuli",()=>{
 const p=L.preset("wangPupil"),g=M.geometry(M.options({dr:.16}),p);
 const x=g.radius.map((r,j)=>Math.sin(.21*j)),y=x.slice(),ref=x.slice();
 for(const h of [2e-6,-2e-6])C.padeDiffraction(g,0,h,1.4e7,true,true)(x,y,0);
 for(let j=0;j<x.length;j++){near(x[j],ref[j]);near(y[j],ref[j])}
});
test("Invalid and unsupported forward/return settings are rejected",()=>{
 for(const setting of [{nt:1},{dx:1},{end:600},{mode:"bad"},{B:-1},{impact:1.1},{fs:Infinity},
   {selfConsistent:true},{A:0,B:0},{dr:.001},{returnFs:0}])assert.throws(()=>M.options(setting));
});
test("Observation model and thermal gate are independent",()=>{
 const r=W.record();
 assert.equal(r.positive.record,1);assert.deepEqual(r.zeros,[-4,-2]);assert.equal(r.text,false);
 assert.equal(W.record({mix:.5}).crosses,false);
 assert.throws(()=>W.record({mix:-1}));
 const v={name:"a",balance:1e-10,Tmax_K:400,zT_um:300,absorbed_nJ:110,median_um:300,
   center_um:300,residual:1e-8,edgeRatio:.5,phase:.1};
 assert.equal(W.compare(v,v).pass,1);
 assert.equal(W.compare(v,v).finePass,0);
 assert.equal(W.compare(v,{...v,Tmax_K:406}).pass,0);
 assert.throws(()=>W.compare(v,{...v,B:700}));
});
test("Recombination correction has an independent 20 ps anchor and a controlled quadrature",()=>{
 for(const density of [0,1e19,1e20]){
   const a=D.response({density}),b=D.response({density,order:4096});
   near(a(20,400).score,400/345);
   near(a(-2).score,b(-2).score,3e-6);
 }
 assert.ok(D.bound(10)>5e19&&D.bound(10)<5.2e19);
 assert.equal(D.response({density:1e20})(-2).record,1);
 assert.throws(()=>D.response({distribution:[{weight:.9,density_cm3:1}]}));
});
test("Probe overlap uses cylindrical cell volumes and rejects a different grid",()=>{
 const g={k:2,nr:1,z:[1e-6,2e-6],R:[0,1],Z:[0,1,2],volume:[1,3]};
 const a={density:[1e25,2e25],g},b={fluence:[2,1],g};
 const v=O.distribution(a,b,20);
 near(v.mean/1e19,1.75);near(v.histogram.reduce((s,x)=>s+x.weight,0),1);
 assert.throws(()=>O.distribution(a,{...b,g:{...g,R:[0,2]}}));
});
test("GPU and CPU sweep reference has complete dimensions and explicit sign tests",()=>{
 const rows=read("record33-range",2*21*21);
 assert.equal(rows.reduce((s,v)=>s+v.cases,0),10450818);
 assert.equal(rows.reduce((s,v)=>s+v.crosses,0),1524730);
 assert.equal(rows.reduce((s,v)=>s+v.text,0),0);
 assert.ok(rows.every(v=>v.positive===v.cases));
});
