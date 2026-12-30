"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const M=require("../src/mos2d.js"),G=require("../src/aging.js"),S=require("../src/shot.js");
const {ensemble}=require("../src/ensemble.js"),{fit,basis}=require("../src/setfit.js");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os"),cp=require("node:child_process");
const device={nx:8,access:2,nz:6},time={samples:4,growth:1.35,tail_ps:500},light={quadrature:4};
function simulate(p={},t={},l={},o={}){
 return M.simulate({device:{...device,...p},time:{...time,...t},light:{...light,...l},...o});
}
function near(a,b,tol=1e-10){
 A.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol,JSON.stringify({a,b,tol}));
}
test("strict configuration, replay and resource bounds",()=>{
 for(const bad of [{mode:"raw"},{mode:"pulse",aging:{}},{mode:"sweep",heat:{}},{mode:"all",time:{shotSeed:7}},
   {mode:"sweep",aging:{pulses:1.2}},{time:{resistance_ohm:0,capacitance_fF:2}},
   {time:{growth:1}},{device:{width_um:"4"}},{heat:{gate:"sinked"}},{junk:{}},null])A.throws(()=>M.settings(bad));
 for(const mode of ["all","pulse","sweep","optics"]){
   const config=M.settings({mode});A.deepEqual(M.settings(config),config);
 }
});
test("dark control, signs, partition of current and terminal energy",()=>{
 const dark=simulate({}, {}, {energy_pJ:0}).report;
 near(dark.transient.ports.D.Q_fC,0,1e-9);A.equal(dark.transient.ports.S.gain,null);
 const {report:r,trace}=simulate({stack:"bulk"});
 const t=r.transient;
 near(t.work_fJ,.5*t.ports.D.Q_fC+.55*t.ports.G.Q_fC);
 for(const k of "SDGB"){
   const port=t.ports[k];near(port.Q_fC,port.transport_fC+port.displacement_fC);
   near(port.Q_fC,port.readQ_fC+port.readLast_mA*t.tau_ps,1e-9);
   for(const v of trace)near(v["dI"+k+"_mA"],v["disp"+k+"_mA"]+v["transport"+k+"_mA"]);
 }
 near(t.balance.sumQ_fC,0,1e-8);near(t.balance.generated,r.optics.born,1e-8);
});
test("resistive and capacitive electrodes satisfy loaded KCL at every accepted step",()=>{
 for(const terminal of ["D","S"]){
   const r=simulate({stack:"bulk"},{terminal,resistance_ohm:1000,capacitance_fF:42});
   const t=r.report.transient;
   A.ok(t.circuit.error_mA<1e-9&&Math.abs(t.circuit.peak_mV)>.001);
   for(const v of r.trace)near(v.load_mV,-1000*v.supply_mA,1e-7);
   near(t.circuit.supply_fC,t.ports[terminal].Q_fC+42*t.circuit.final_mV*.001);
 }
});
test("intensity-sum pulses, same time as twice the energy, same transport in both models",()=>{
 const a=simulate({}, {}, {energy_pJ:70}),b=simulate({}, {}, {second:{energy_pJ:35},delay_ps:0});
 near(a.report.optics.born,b.report.optics.born,1e-9);
 near(a.report.transient.ports.D.Q_fC,b.report.transient.ports.D.Q_fC,1e-9);
});
test("selective contact drains stored holes and closes the tail",()=>{
 const floating=simulate({}, {tail_ps:1e4}),tied=simulate({body:"tied"},{tail_ps:1e4});
 A.ok(floating.report.flags.includes("TAIL_OPEN"));A.ok(!tied.report.flags.includes("TAIL_OPEN"));
 A.ok(floating.report.transient.finalH>10&&Math.abs(tied.report.transient.finalH)<.01);
 A.ok(floating.report.transient.ports.D.Q_fC>10*tied.report.transient.ports.D.Q_fC);
});
test("two optical heat hypotheses are separate from electrical work",()=>{
 const full=simulate({}, {}, {},{heat:{source:"total"}}),excess=simulate({}, {}, {},{heat:{}});
 const t=full.report.transient;
 near(t.thermal.injected_fJ,full.report.optics.deposited_pJ*1e3);
 A.ok(excess.report.transient.thermal.peak_K<t.thermal.peak_K);
 near(t.ports.D.Q_fC,excess.report.transient.ports.D.Q_fC);
 near(Math.max(...full.fields.map(v=>v.peakTemperature_K)),t.thermal.peak_K);
});
test("finite site creation matches direct iteration with recovery and read delay",()=>{
 const a=G.settings({pulses:91,anneal_s:.1,read_s:.09,rate_Hz:9e3}),cost=3e10,capacity=2e12;
 let s=0;
 for(let j=0;j<a.pulses;j++){
   s*=Math.exp(-1/(a.rate_Hz*a.anneal_s));s+=(capacity-s)*(-Math.expm1(-cost/capacity));
 }
 near(G.accumulate(cost,capacity,a)/(s*Math.exp(-a.read_s/a.anneal_s)),1,1e-12);
 near(G.accumulate(1,1e19,G.settings({pulses:1e6})),1e6,.001);
 near(G.accumulate(0,capacity,a),0);
 A.throws(()=>G.settings({interfaceFraction:.6,volumeFraction:.5}));
});
test("no imposed defect sites by default, history never alters the first pulse",()=>{
 const aging={points:7,outputPoints:4},a=simulate({}, {}, {},{aging}),b=simulate({}, {}, {},
   {aging:{...aging,pulses:1e6,volumeFraction:.0001,interfaceFraction:.001}});
 near(a.report.aging.shift_mV,0);A.equal(a.report.aging.itCount,0);
 A.deepEqual(a.trace,b.trace);
 A.ok(b.report.aging.shift_mV>0&&b.report.aging.afterMu<b.report.aging.beforeMu);
 A.ok(b.report.aging.energyFraction<=.0011&&b.report.flags.includes("SCENARIO_ONLY"));
});
test("no fictitious threshold if the criterion is outside the sweep",()=>{
 const res=G.features([{gate_V:0,i:1},{gate_V:1,i:2}],"i",4);
 A.equal(res.threshold_V,null);A.equal(res.swing_mV,null);
 const log=G.features([{gate_V:0,i:.001},{gate_V:.2,i:.1},{gate_V:1,i:.4}],"i",.01);
 near(log.threshold_V,.1);near(log.swing_mV,100);
});
test("shot counts recover Poisson probability, mean and variance in the rare-event limit",()=>{
 const g={area:Float64Array.of(1),k:1},p={width_um:1};
 const o={density:[[.5],[0],[0],[0],[0]],report:{born:.5,photon:1e-19}};
 let mean=0,second=0,zero=0;
 const n=10000;
 for(let j=0;j<n;j++){
   const x=S.sampler(j+1,p,g,o),added=[0];x.step([1,0,0,0,0],added);
   const v=x.report.born;A.equal(v,added[0]);mean+=v/n;second+=v*v/n;zero+=+(v===0)/n;
 }
 near(mean,.5,.02);near(second-mean*mean,.5,.035);near(zero,Math.exp(-.5),.02);
});
test("shot source accounts for exactly the photons deposited and replays its seed",()=>{
 const cfg={shotSeed:97},o={heat:{source:"total"}};
 const r=simulate({},cfg,{},o),t=r.report.transient;
 near(t.shot.born,t.balance.generated);near(t.shot.absorbed_fJ,t.thermal.injected_fJ);
 A.deepEqual(r,simulate({},cfg,{},o));A.ok(Number.isInteger(t.shot.born));
 const e=ensemble({device,light:{...light,energy_pJ:0},time,shots:4});
 A.equal(e.summary.zeros,4);near(e.summary.stats.QD_fC.mean,0);
 A.throws(()=>ensemble({shots:1}));A.throws(()=>ensemble({shots:5,first:4294967294}));
});
test("analytic rise and double decay recover a synthetic curve on a held-out interval",()=>{
 const points=Array.from({length:351},(_,j)=>{
   const t=j*10-500;return [t,.4*basis(t,9,3e5)+2*basis(t,9,80)];
 });
 const {summary:s}=fit({points,slow_ns:300});
 near(s.fast_mA,2,1e-5);near(s.slow_mA,.4,1e-5);near(s.fast_ps,80,.001);near(s.rise_ps,9,.001);
 A.ok(s.heldRMS_mA<1e-5);A.equal(s.held,150);
 A.throws(()=>fit({points:[...points,points[0]]}));
});
test("autonomous bundle exports MOS tables, rejects preexisting output and needs no source files",()=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"mos-2D-"));
 try{
   fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),path.join(dir,"run.cjs"));
   fs.writeFileSync(path.join(dir,"p.json"),JSON.stringify({device,light,time,heat:{},aging:{points:5,outputPoints:3}}));
   const run=()=>cp.spawnSync(process.execPath,["run.cjs","mos2d","p.json","out"],{cwd:dir,encoding:"utf8"});
   const first=run();A.equal(first.status,0,first.stderr);
   A.equal(JSON.parse(first.stdout).parameters.device.nx,device.nx);
   for(const k of ["fields","metrics","trace","transfer","output"])A.ok(fs.statSync(path.join(dir,"out",k+".csv")).size>50);
   A.notEqual(run().status,0);
 }finally{fs.rmSync(dir,{recursive:true,force:true})}
});
