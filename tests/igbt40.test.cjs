"use strict";
const A=require("node:assert/strict"),test=require("node:test");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const S=require("../src/igbt.js"),X=require("../src/experiment.js"),P=require("../src/plasma.js");
const root=path.join(__dirname,".."),read=require("../tools/study-table.cjs");
const example=name=>require("../examples/"+name+"40.json");
const near=(x,y,tol=1e-10)=>A.ok(Math.abs(x-y)<=tol*Math.max(1,Math.abs(y)),x+" vs "+y);
const result=S.simulate(example("igbt"));
const joint=S.simulate(example("joint"));
test("IGBT · strict inputs and unreachable gate bias fail explicitly",()=>{
 A.deepEqual(example("igbt"),S.defaults);
 for(const r of [[],null,1,{mode:"gauss"},{power:10},{recovery:-.1},{channelRecovery:1.01},{peak_cm3:"0"},
   {extraGate_cm3:-1},{limitChannel:399},{quality:1.5},{pulses:1.5},{center_um:351.1},{width_ps:.19},
   {wavelength_nm:NaN},{limitP:Infinity},{mode:"laser",extraGate_cm3:1},JSON.parse('{"__proto__":{}}')])
   A.throws(()=>S.parse(r));
 A.throws(()=>S.simulate({gate_V:8,current_Acm2:300}),/канала/);
 A.throws(()=>P.base(S.parameters(S.defaults),{x:[1e-5,2e-5,3e-5],dz:[1e-5,1e-5,1e-5]},[0,0,0],false,{n:[],p:[]}),/подвижность/);
});
test("IGBT · inverse mobility is bounded, with a precise break-even condition",()=>{
 for(const [mu,limit] of [[400,550],[1200,1400],[420,470]])for(const N of [0,1e4,1e12,1e14,1e16,1e18]){
   const r=f=>S.ratio(N,mu,limit,f,S.defaults);
   A.ok(r(0)<=1&&r(1)*mu<=limit&&r(1)>=r(.6));
   const b=S.budget(N,mu,limit,S.defaults);
   if(N===0)A.equal(b.critical,null);
   else if(b.critical<1)near(r(b.critical),1);
   else A.ok(r(1)<=1);
   near(S.ratio(N,mu,mu,1,S.defaults),r(0));
 }
});
test("IGBT · unperturbed and zero-energy runs recover the reference state exactly",()=>{
 for(const cfg of [{peak_cm3:0},{mode:"laser",energy_nJ:0,quality:1,side:"back"}]){
   const {summary,tables}=S.simulate(cfg);
   for(const a of tables.metrics)for(const col of ["Vce_V","muChannel","muBaseN","t10_ns","Q_uCcm2"])
     near(a[col],tables.metrics[0][col]);
   A.deepEqual(summary.requiredFractionAtPeak,{n:null,p:null,channel:null});
   A.equal(summary.channelBreakEven.minimumRecovery,0);
   if(cfg.mode==="laser")A.equal(summary.optical.peakPosition_um,null);
 }
});
test("IGBT · capture affects charge, redistribution and t10 without changing intrinsic mobility",()=>{
 const [r,d,b]=result.tables.metrics;
 const find=key=>result.tables.mechanisms.find(row=>row.state===key);
 const capture=find("captureOnly"),scattering=find("scatteringOnly");
 near(capture.muFixedN,r.muFixedN);near(capture.muFixedP,r.muFixedP);
 A.ok(capture.Q_uCcm2<r.Q_uCcm2&&capture.Vce_V>r.Vce_V+.12);
 A.ok(scattering.muFixedN<r.muFixedN&&d.muN<r.muN&&d.muP<r.muP);
 A.ok(b.t10_ns<r.t10_ns&&b.muN>r.muN&&b.Vce_V>r.Vce_V);
 near(b.muN,1290.46358,1e-6);
 A.equal(result.summary.channelBreakEven.minimumRecovery,null);
 A.equal(result.summary.requiredFractionAtPeak.channel,null);
});
test("IGBT · independent channel, base and oxide-charge controls",()=>{
 const [r,d,b]=joint.tables.metrics;
 const channel=S.simulate(example("channel")).tables.metrics;
 near(b.base_V,result.tables.metrics[2].base_V);near(b.muChannel,channel[2].muChannel,1e-5);
 near(channel[2].Q_uCcm2,channel[0].Q_uCcm2);near(channel[2].base_V,channel[0].base_V);
 A.ok(d.muChannel<r.muChannel&&b.muChannel>r.muChannel&&b.Vce_V<r.Vce_V);
 const z=S.simulate({...example("channel"),chargedFraction:1});
 const only=z.tables.mechanisms.find(r=>r.state==="chargeOnly");
 near(only.muChannel,400);A.ok(only.threshold_V<5&&only.Vce_V<channel[0].Vce_V);
 const off=S.simulate({...example("joint"),recovery:0,channelRecovery:0});
 for(const k of ["muChannel","muP","muN","Vce_V","Q_uCcm2","t10_ns"])near(off.tables.metrics[1][k],off.tables.metrics[2][k]);
 A.ok(!off.summary.flags.includes("HYPOTHETICAL_RECOVERY"));
});
test("IGBT · solve the recovery required at the same target current",()=>{
 const inv=joint.summary.channelBreakEven;
 near(inv.minimumRecovery,.5623,2e-4);
 const [r,,b]=S.paired({...example("joint"),channelRecovery:inv.minimumRecovery}).states;
 near(b.m.muChannel,inv.minimumMu);near(b.m.Vce_V,r.m.Vce_V);
 const [c,,d]=S.paired({...example("joint"),capture_cm2:1.1e-16}).states;
 A.ok(d.m.Vce_V>c.m.Vce_V);
});
test("IGBT · current and turn-off balance, nonnegative densities, independent voltage sum",()=>{
 for(const {tables:t} of [joint,result]){
   const v=t.iv.find(r=>r.J_Acm2===100);
   for(const r of t.metrics){
     near(v[r.state+"_V"],r.Vce_V);near(r.drift_V+r.stop_V,r.base_V);
     near(r.Vce_V,r.base_V+r.channel_V+.6849311321295519+.04);
     A.ok(r.balance<1e-9&&r.offBalance<1e-8&&r.residual<1e-8&&r.offResidual<1e-7);
     near(t.tail[0][r.state],1);
     A.ok(t.tail.every((a,i)=>a[r.state]>=0&&(!i||a[r.state]<=t.tail[i-1][r.state])));
     A.ok(t.depth.every(a=>a[r.state+"Holes"]>=0));
     near(t.depth.reduce((sum,a)=>sum+a.dx_um*a[r.state+"Holes"],0)*1.602176634e-17,r.Q_uCcm2);
   }
   near(t.depth.reduce((v,r)=>v+r.dx_um,0),350);
   near(t.channel.reduce((v,r)=>v+r.weight,0),1);
 }
});
test("IGBT · 2 nm layer integral and arbitrary focus position",()=>{
 for(const center_um of [1.1245,154.237,315.999,349.234]){
   const {ctx}=S.paired({center_um,sigma_um:.002});
   near(ctx.profile.reduce((s,v,i)=>s+v*ctx.g.dz[i],0),2e14*2e-9*Math.sqrt(2*Math.PI),2e-6);
 }
});
test("IGBT · back illumination preserves the physical coordinate and labels the dose as conditional",()=>{
 const {summary:s,tables:t}=S.simulate({mode:"laser",side:"back",center_um:330,quality:1});
 A.ok(Math.abs(s.optical.peakPosition_um-330)<5&&s.flags.includes("DOSE_UNCALIBRATED"));
 for(const rows of [t.channel,t.depth]){
   const key=rows===t.channel?"x_nm":"x_um";
   A.ok(rows.every((r,i)=>!i||r[key]>rows[i-1][key]));
 }
 A.ok(s.optical.maxLocal_cm3>t.metrics[1].peak_cm3);
 A.ok(Math.abs(t.metrics[1].peak_um-330)<6);
});
test("IGBT · limits on auxiliary curves never erase valid operating points",()=>{
 const a=S.simulate({peak_cm3:0,extraGate_cm3:4e17,chargedFraction:1,gate_V:12});
 A.ok(a.summary.unavailableControls.some(v=>v.state==="scatteringOnly"&&v.code==="CHANNEL_LIMIT"));
 A.equal(a.tables.metrics.length,3);
 const r=S.simulate({peak_cm3:1e16,sigma_um:65,capture_cm2:1e-15,quality:1,current_Acm2:1});
 A.ok(r.summary.flags.includes("HIGH_FIELD")&&r.summary.curves.combined.firstHigh_Acm2>1);
 for(const a of r.tables.metrics)A.ok(r.tables.tail.at(-1)[a.state]<=.1000001);
});
test("IGBT · series axes, dimension limit and independent recomputation",()=>{
 const a={config:example("joint"),positions_um:[150,330],captures_cm2:[1e-16],peaks_cm3:[2e14]};
 const t=S.sweep(a).tables.frontier;
 near(t[0].combined_V,joint.tables.metrics[2].Vce_V);
 A.equal(t.length,2);
 for(const v of [{...a,bad:0},{...a,config:{mode:"laser"}},{...a,peaks_cm3:[]},{...a,positions_um:[2,2]},
   {...a,captures_cm2:[NaN]},{...a,positions_um:Array.from({length:4097},(_,i)=>i/15)}])A.throws(()=>S.sweep(v));
});
test("IGBT · released tables, convergence and focus controls",()=>{
 for(const [k,v] of Object.entries(result.tables)){
   const exported=fs.readFileSync(path.join(root,"data","igbt40-"+k+".csv"),"utf8");
   A.equal(exported.trim().replaceAll("\r",""),X.csv(v).trim().replaceAll("\r",""));
 }
 const table=read("impact40");
 for(const name of ["joint","igbt","channel","laser"]){
   const rows=table.filter(r=>r.name===name&&r.state==="combined");
   A.equal(rows.length,3);near(+rows[1].Vce_V,+rows[2].Vce_V,.003);
   near(+rows[1].t10_ns,+rows[2].t10_ns,.025);
 }
 for(const name of ["base40","frontier40"]){
   const t=read(name);A.equal(t.length,1155);
   A.ok(t.every(r=>+r.residual<1e-7&&Math.abs(+r.delta_mV-r.dBase_mV-r.dChannel_mV)<1e-8));
 }
});
test("IGBT · standalone binary exports a fresh folder and refuses overwrites",t=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"mos-igbt-"));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const file=path.join(dir,"MOS-Solve.cjs");fs.copyFileSync(path.join(root,"MOS-Solve.cjs"),file);
 for(const mode of ["igbt","igbt-scan"]){
   const out=path.join(dir,mode),input=out+".json";
   fs.writeFileSync(input,JSON.stringify(mode==="igbt"?example("joint"):
     {config:{},positions_um:[50],peaks_cm3:[2e14],captures_cm2:[1e-16]}));
   const run=()=>spawnSync(process.execPath,[file,mode,input,out],{cwd:dir,windowsHide:true,encoding:"utf8"});
   const p=run();A.equal(p.status,0,p.stderr);
   const v=JSON.parse(fs.readFileSync(path.join(out,"summary.json")));
   A.ok(v.flags.includes("HYPOTHETICAL_RECOVERY"));
   if(mode==="igbt")near(v.metrics[2].Vce_V,joint.tables.metrics[2].Vce_V);else A.equal(v.count,1);
   A.notEqual(run().status,0);
 }
});
