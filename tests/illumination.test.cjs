"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const J=require("../src/junction.js"),I=require("../src/illumination.js"),L=require("../src/physics.js");
const T=require("../src/transient.js"),H=require("../src/mosheat.js");
const p=J.settings({nx:8,nz:6,access:2}),g=J.makeGrid(p);
const light=(l={},d=p)=>I.illuminate(d,J.makeGrid(d),I.settings({quadrature:6,...l}));
function near(a,b,epsilon=1e-8){
 A.ok(Number.isFinite(a)&&Math.abs(a-b)<=epsilon,JSON.stringify({a,b,epsilon}));
}
test("input shape options and unit bounds reject silent overrides",()=>{
 for(const bad of [{side:"x"},{shape:"banana"},{fwhm_ps:.001},{alpha_cm:-.3},{second:{delay_ps:1}},
   {second:{fwhm_ps:Infinity}},{second:null},{quadrature:3},{side:"front",cap_k:2}])A.throws(()=>I.settings(bad));
});
test("lossless layers and absorbing Si preserve normal-incidence power from either side",()=>{
 for(const stack of ["bulk","soi"])for(const side of ["front","back"])for(const lambda_nm of [400,532,980,1064,1260,1550]){
   const q=J.settings({stack}),grid=J.makeGrid(q);
   const v=I.layer(q,grid,I.settings({lambda_nm,side,cap_k:side==="back"?3:0}));
   near(v.R+v.abs+v.T,1,1e-10);
   A.ok(v.R>=0&&v.T>=0&&v.abs>=0);
   if(lambda_nm===1550)near(v.abs,0);
 }
});
test("normal-incidence single film agrees with the Airy formula",()=>{
 const d=J.settings({stack:"bulk",oxide_nm:82}),g=J.makeGrid(d);
 const l=I.settings({side:"front",lambda_nm:1550}),v=I.layer(d,g,l);
 const r=(1-l.oxide_n)/(1+l.oxide_n),s=(l.oxide_n-v.n)/(l.oxide_n+v.n);
 const phase=2*r*s*Math.cos(4*Math.PI*l.oxide_n*d.oxide_nm/l.lambda_nm);
 near(v.R,(r*r+s*s+phase)/(1+(r*s)**2+phase),1e-12);
 near(v.field(0),v.T);near(v.field(g.thickness),v.T);
});
test("Gaussian thin-slab TPA independently integrated in x, y and time",()=>{
 const d=J.settings({stack:"bulk",bulk_nm:100,gate_nm:2800,extension_nm:800,width_um:5,nx:12,nz:6,access:3});
 const l=I.settings({side:"front",waist_um:.65,fwhm_ps:.4,energy_pJ:23,quadrature:12,focus_um:.05});
 const v=light(l,d).report;
 const distance=v.zr_um*2*Math.atan(.05/v.zr_um)*1e-4;
 const temporal=1e12*Math.sqrt(2*Math.LN2/Math.PI)/l.fwhm_ps;
 const signal=v.beta*distance*(l.energy_pJ*v.eff*v.T*1e-12)**2*temporal/(Math.PI*(l.waist_um*1e-4)**2);
 near(v.tpa/(signal/(2*v.photon)),1,2e-8);
});
test("complete one-photon aperture agrees with absorbed fluence",()=>{
 const d=J.settings({stack:"bulk",bulk_nm:100,gate_nm:2800,extension_nm:800,width_um:5,nx:12,nz:6,access:3});
 const v=light({side:"front",lambda_nm:532,energy_pJ:1,waist_um:.45,quadrature:10},d).report;
 near(v.deposited_pJ/(v.eff*v.abs),1,1e-8);near(v.tpa,0);
});
test("TPA scales with energy squared, OPA linearly, and neither generates in the dark",()=>{
 const a=light({lambda_nm:1064,energy_pJ:2}).report,b=light({lambda_nm:1064,energy_pJ:6}).report;
 near(b.opa/a.opa,3);near(b.tpa/a.tpa,9);
 near(light({energy_pJ:0}).report.born,0);
 near(light({transmission:0}).report.born,0);
 near(light({fwhm_ps:.2}).report.tpa/light({fwhm_ps:1e4}).report.tpa,5e4,1e-5);
});
test("concurrent double pulse, separated pulses and label interchange",()=>{
 const a={energy_pJ:33,fwhm_ps:.22,offset_um:-.25},b={energy_pJ:19,fwhm_ps:.85,waist_um:1.3,offset_um:.1};
 const first=light(a).report,overlap=light({...a,second:a,delay_ps:0}).report;
 near(overlap.born/first.born,4);near(overlap.mixed/first.born,2);
 near(light({...a,second:a,delay_ps:20}).report.born/first.born,2);
 const left=light({...a,second:b,delay_ps:.25}),right=light({...b,second:a,delay_ps:-.25});
 near(left.report.tpa/right.report.tpa,1);
 for(let i=0;i<g.k;i++)near(left.pairs[i],right.pairs[i],1e-11);
});
test("two extreme durations share one normalized time mesh without losing a pulse",()=>{
 const l=I.settings({fwhm_ps:10000,delay_ps:-500,second:{fwhm_ps:.15}});
 const opt=light(l),{edges,fractions}=T.timeline(l,opt,T.settings());
 A.ok(edges.every((x,j)=>!j||x>edges[j-1]));
 for(let i=0;i<5;i++)near(fractions.reduce((s,row)=>s+row[i],0),1,1e-12);
 const peak=fractions.reduce((sum,w,j)=>sum+.5*(edges[j]+edges[j+1])*w[4],0);
 near(peak,opt.clock[4].t,.005);
});
test("spatial quadrature respects lateral mirror symmetry for five beam shapes",()=>{
 for(const shape of ["gauss","flat","inverse","super","ring"]){
   const a=light({shape,offset_um:-.22,waist_um:.42}),b=light({shape,offset_um:.22,waist_um:.42});
   near(a.report.born/b.report.born,1,1e-12);
   for(let i=0;i<g.nx;i++)for(let j=0;j<g.nz;j++)
     near(a.pairs[i*g.nz+j],b.pairs[(g.nx-1-i)*g.nz+j],1e-11);
 }
});
test("mid-plane field ratio is periodic in BOX optical thickness",()=>{
 const l=I.settings(),p2={...p,box_nm:p.box_nm+l.lambda_nm/(2*l.oxide_n)};
 const a=I.layer(p,g,l),b=I.layer(p2,g,l);
 near(a.field(30),b.field(30),1e-12);near(a.R,b.R,1e-12);
});
test("adiabatic optical energy is conserved in a closed domain",()=>{
 const opt=light(),params=H.settings({source:"total",contacts:"adiabatic",back:"adiabatic",gate:"adiabatic"});
 const h=H.make(p,g,opt,params);
 h.advance(0,.1,[1,1,1,1,1]);h.advance(1,1,[0,0,0,0,0]);h.advance(101,100,[0,0,0,0,0]);
 near(h.stats.injected_fJ,opt.report.deposited_pJ*1e3,1e-10);
 near(h.stats.escaped_fJ,0);near(h.stats.maxError_fJ,0,1e-12);
 A.ok(h.stats.peak_K>0&&h.stats.lattice_fJ>h.stats.hot_fJ);
});
test("charge monitor accounts for energy-independent instrument bandwidth",()=>{
 const f=T.filter(0,5,4,10);near(f.end,5*(1-Math.exp(-.4)));
 near(f.area+10*f.end,20);near(T.filter(2,8,7,0).area,56);
});
