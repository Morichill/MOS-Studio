"use strict";
const {test}=require("node:test");
const A=require("node:assert/strict");
const M=require("../src/mos2d.js"),F=require("../src/intraband.js");
const L=require("../src/physics.js"),P=require("../src/complementary.js");
const cfg={device:{nx:8,nz:6,access:2},time:{samples:4,growth:1.4,tail_ps:400},
 light:{quadrature:4,lambda_nm:1550,energy_pJ:35}};
const near=(x,y,tol=1e-10)=>A.ok(Math.abs(x-y)<tol,x+" vs "+y);
function run(opts={}){
 const heat={fca:{mode:"dark"}};
 return M.simulate({...cfg,heat,...opts});
}
test("Drude loss has its extremum at omega*tau=1 and scales as inverse effective mass",()=>{
 const photon=L.h*L.c/1550e-9,tau=L.h/(2*L.pi*photon)*1e15;
 const q=(m,t)=>F.cross(photon,3.4757,m,t)*1e18;
 near(q(.26,2*tau),q(.26,tau/2));
 near(q(.52,tau)*2,q(.26,tau));
 A.ok(q(.26,tau)>q(.26,tau/2));
 A.ok(q(.26,50)>1.5&&q(.26,50)<1.7);
});
test("dark carriers absorb without generating pairs and without changing isothermal transport",()=>{
 const noPairs={...cfg.light,beta_cm_GW:0};
 const first=run({light:noPairs}),second=run({light:{...noPairs,energy_pJ:70}});
 const r=first.report.transient;
 near(r.balance.generated,0);A.ok(r.fca.absorbed_fJ>0);
 near(r.thermal.injected_fJ,r.fca.absorbed_fJ);
 near(second.report.transient.fca.absorbed_fJ,2*r.fca.absorbed_fJ);
 near(r.ports.D.Q_fC,0,1e-8);
 A.ok(r.thermal.peak_K>0);
 const hot=run({light:noPairs,heat:{fca:{},mobilityExponent:2.2}}).report.transient;
 A.ok(Math.abs(hot.ports.D.Q_fC)>1e-8);
});
test("two pulses, optical energy, occupancy, temperature and terminal charges are distinct budgets",()=>{
 const input={light:{...cfg.light,second:{energy_pJ:22},delay_ps:-.1},heat:{fca:{},source:"total"}};
 const e=run(input),r=e.report.transient;
 const a=run({...input,heat:{source:"total"}}).report.transient;
 near(r.fca.absorbed_fJ,r.fca.electron_fJ+r.fca.hole_fJ);
 near(r.thermal.injected_fJ,r.fca.absorbed_fJ+1e3*e.report.optics.deposited_pJ);
 near(a.ports.D.Q_fC,r.ports.D.Q_fC);
 near(e.fields.reduce((s,z)=>s+z.fca_J_cm3*z.dx_nm*z.dz_nm*3e-3,0),r.fca.absorbed_fJ);
 A.ok(e.trace.every((row,i)=>!i||row.fca_fJ>=e.trace[i-1].fca_fJ));
 A.ok(r.thermal.maxError_fJ<1e-10&&r.balance.kcl_mA<1e-9);
});
test("pMOS inversion exchanges optical parameters and the separate energy reservoirs",()=>{
 const input={...cfg,device:{...cfg.device,channel:"p"},heat:{fca:{tau_n_fs:20}}};
 const p=M.simulate(input),a=M.simulate(P.dual(input));
 A.deepEqual(p.config,M.settings(p.config));
 near(p.report.transient.fca.electron_fJ,a.report.transient.fca.hole_fJ);
 near(p.report.transient.fca.hole_fJ,a.report.transient.fca.electron_fJ);
 near(p.report.transient.thermal.peak_K,a.report.transient.thermal.peak_K);
});
test("zero fluence, sampled heat, diagnostics and invalid input",()=>{
 const r=run({light:{...cfg.light,energy_pJ:0}}).report.transient;
 A.equal(r.fca.absorbed_fJ,0);A.equal(r.fca.share,0);
 const a=run({time:{...cfg.time,shotSeed:7},heat:{fca:{},source:"total"}}).report.transient;
 near(a.thermal.injected_fJ,a.fca.absorbed_fJ+a.shot.absorbed_fJ);
 for(const fca of [null,{tau_n_fs:0},{mode:"wrong"},{mass_p:-1}])
   A.throws(()=>M.settings({heat:{fca}}));
});
test("intraband absorption also applies to a repeatable stochastic ensemble",()=>{
 const v={...cfg,heat:{fca:{},mobilityExponent:2.2}};
 const {summary,samples}=require("../src/ensemble.js").ensemble({...v,shots:2});
 near(summary.continuous.QD_fC,run(v).report.transient.ports.D.Q_fC);
 for(const r of samples)near(r.QD_fC,run({...v,time:{...v.time,shotSeed:r.seed}}).report.transient.ports.D.Q_fC);
});
