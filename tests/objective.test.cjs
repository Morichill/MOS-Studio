"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const J=require("../src/junction.js"),I=require("../src/illumination.js"),V=require("../src/objective.js");
const L=require("../src/physics.js"),F=require("../src/focus.js"),M=require("../src/mos2d.js");
const {rule}=require("../src/screening.js");
const device={nx:8,access:2,nz:6},p=J.settings(device),g=J.makeGrid(p);
function near(a,b,t=1e-10){A.ok(Math.abs(a-b)<t,a+" vs "+b)}
test("oblique TE and TM amplitudes independently satisfy flux conservation in absorbing Si",()=>{
 for(const side of ["front","back"])for(const angle of [0,.45,.82,.97])for(const tm of [true,false]){
   const l=I.settings({lambda_nm:532,side}),o=I.layer(p,g,l);
   const v=I.transfer(p,g,l,o,angle,tm);
   const absorbed=rule(64,g.thickness).reduce((s,r)=>s+r.weight*v.field(r.x)*1e-7*o.alpha,0);
   near(absorbed+v.R+v.T,1);
 }
});
test("Gaussian pupil tends to the analytic paraxial focus in the low-angle limit",()=>{
 const d=J.settings({stack:"bulk",bulk_nm:100,oxide_nm:2}),grid=J.makeGrid(d);
 const l=I.settings({side:"back",waist_um:8,focus_um:.1,pupilNA:.25,objective:"vector"});
 const o=I.layer(d,grid,l),v=V.pupil(d,grid,l,l,o,I.transfer);
 const nominal=o.field(100)*l.energy_pJ*1e-4*o.eff*2/(Math.PI*l.waist_um**2);
 near(v.slice(100).at(0,0)/nominal,1,.002);
});
test("rotating linear polarization and circular polarization give the vector symmetry limits",()=>{
 const calc=polarization=>{
   const l=I.settings({objective:"vector",polarization,waist_um:.65}),o=I.layer(p,g,l);
   return V.pupil(p,g,l,l,o,I.transfer).slice(30);
 };
 const x=calc("x"),y=calc("y"),c=calc("circular");
 near(x.at(.23,.45),y.at(.45,.23));near(c.at(.32,.43),c.at(.43,.32));
 near(c.at(.32,.43),.5*(x.at(.32,.43)+y.at(.32,.43)),1e-13);
});
test("joint radial, angular and spectral convergence in the actual Si film",()=>{
 const testBeam=options=>I.illuminate(p,g,I.settings({objective:"vector",quadrature:5,...options})).report;
 const a=testBeam({spectralNodes:15}),b=testBeam({angleOrder:48,radialSamples:64,spectralNodes:25});
 near(a.born/b.born,1,1e-4);A.ok(a.objective.A.reflection<1&&a.objective.A.reflection>0);
 near(a.objective.A.reflection+a.objective.A.transmission,1,1e-9);
 A.throws(()=>testBeam({shape:"ring"}),/Gaussian/);
});
test("depth targeting integrates partial volumes and never recommends an unphysical exposure",()=>{
 const t={top_nm:11,bottom_nm:51};
 const opt={pairs:g.area.map(()=>1),dose:g.area.map(()=>1),density:Array.from({length:5},()=>g.area.map(()=>0))};
 const a=F.profile(g,p,opt,t);near(a.stats.share,1/3);near(a.stats.center_nm,60);
 near(a.stats.z50_nm,60);near(a.stats.z90_nm,108);
 const target={...t,samples:3,jitter_um:.1};
 const l={quadrature:4};
 const v=F.scan({target,device,light:l});
 near(v.depth.reduce((s,r)=>s+r.pairs,0),v.summary.best.total);
 A.ok(v.summary.best.worst<=v.summary.best.share);
 const chosen=M.simulate({device,light:v.summary.chosen,mode:"optics"});
 near(v.summary.best.total,chosen.report.optics.born,1e-7);
 A.equal(F.scan({target,device,light:{...l,energy_pJ:0}}).summary.best,null);
 A.equal(F.scan({target,device,light:{...l,energy_pJ:10000}}).summary.best,null);
 A.throws(()=>F.scan({target:{...target,which:"second"},device,light:l}));
});
