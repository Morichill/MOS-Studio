"use strict";
// Reproducible experiments. All model parameters not overridden here use the distributed presets.
const X=require("../src/experiment.js"),L=globalThis.Laser,D=globalThis.Device,fs=require("node:fs"),path=require("node:path");
process.chdir(path.join(__dirname,".."));
const write=(k,rows)=>fs.writeFileSync("data/"+k+".csv",X.csv(rows)+"\n");
const project=(k,p)=>fs.writeFileSync("examples/"+k+".json",JSON.stringify({format:"MOS-Studio/2",params:L.validate(p)},null,2));
const P=(k,o={})=>({...L.preset(k),...o});
const doc={},datasets={};
const run=(k,v)=>X.run(P(k,v));
function summarize(r){
 const s=X.summary(r),e=r.electrical;
 return {...s,muMin:Math.min(...r.profiles.map(v=>v.mu??Infinity)),tauMin:Math.min(...r.profiles.map(v=>v.tau??Infinity)),
 Tpeak_ps:r.signal.reduce((a,b)=>a.Tmax>b.Tmax?a:b).t,front_F:r.b.F0*1e-4,ev:r.b.ev,
 direct:e.peak.direct,channel:e.peak.channel,Qsig:e.integral,deltaT:r.peaks.tMax.peak,
 n0:e.pre.ns,n1:e.post.ns,shift_V:r.dev.shift,C_uFcm2:r.dev.base.C*100,
 peak_rU:r.peaks.absorbed.r,Uwidth:r.peaks.absorbed.span,gateMean:r.dev.def,filtered:e.filtered.filtered,final_Tmax:r.signal.at(-1).Tmax,
 invBalance:r.dev.final.bulk?.check||0,offBalance:e.post.tail?.err||0};
}
function study(name,list){
 const rows=list.map(([k,o={},other={}])=>({name:k,...other,...summarize(run(k,o))}));
 doc[name]=rows;write(name,rows);console.log(name,rows.length);
}
for(const k of Object.keys(L.presetChanges)){
 if(["power","mos1550","mosVolume","mosInterface","mosPair","wangPair","wangFront","meltCycle","wangMotion","fastFreeze","wangConverge","wangCausal","wangSurface","wangFull","wangPupil"].includes(k))continue; // Replicate the original 2.0 series. The new benchmark is in study21.cjs.
 const r=run(k);project(k,r.p);const {out,transfer}=D.iv(r);
 datasets[k]={s:summarize(r),out,transfer,axis:X.axial(r,r.p.probeR),response:r.signal,radial:X.crossSection(r,r.p.probeZ)};
 write(k+"-axis",datasets[k].axis);write(k+"-transient",r.signal);write(k+"-output",out);write(k+"-transfer",transfer);
 if(k==="buried"){
  const {pre,post}=r.electrical;
  datasets[k].tails=[pre.tail.data,post.tail.data];
  write("buried-off",datasets[k].tails.flatMap((rows,i)=>rows.map(v=>({stage:i?"after":"before",...v}))));
 }
}
doc.presets=Object.keys(datasets).map(v=>({name:v,...datasets[v].s}));
const cols=Object.fromEntries(doc.presets.flatMap(v=>Object.keys(v).map(k=>[k,null])));
write("presets",doc.presets.map(v=>({...cols,...v})));
study("grid",["buried","ring","gan","gaas","nano"].flatMap(k=>[1,2,3].map(quality=>[k,{quality}])));
study("duration",[.2,.35,.5,.75,1,1.5,2,3,5,7.5,10,20,50,100,200,500,1000,2000,5000,10000].map(width=>["buried",{width,delay:0}]));
study("waist",[.8,1,1.2,1.4,1.6,1.8,2,2.4,3,4].map(waist=>["buried",{waist}]));
study("shape",L.enums.shape.map(shape=>["buried",{shape}]));
study("pulse",L.enums.pulse.map(pulse=>["buried",{pulse},{pulse}]));
study("focus",["front","back"].flatMap(source=>Array.from({length:19},(_,i)=>["buried",{focus:i*5,source},{xFocus:source==="front"?5*i:90-5*i}])));
study("manual",Array.from({length:23},(_,i)=>["igbt",{energy:0,damage:"manual",manualZ:i*4+1,manualN:2e15,manualSigma:2},{x:i*4+1}]));
study("mos-depth",[.002,.005,.01,.014,.02,.025,.03,.04,.05,.06,.07,.08,.10,.15,.25,.5].map(x=>["sheet",{manualZ:x},{x}]));
study("mos-oxide",[2,3,5,7,9,12].map(tox=>["sheet",{tox},{tox}]));
study("hemt",["gan","gaas"].flatMap(k=>[.5,1,1.5,2].map(f=>{
 const barrier=P(k).barrier*f;return [k,{barrier,energy:0,damage:"manual",manualZ:(barrier+8)*.001,manualSigma:.005,manualN:2e17},{barrier}];
})));
study("probe-filters",[0,.1,.5,1,2,5,10,20,50,100,200,500].map(rc=>["mos",{rc,tail:2500},{rc}]));
study("uncertainty",[.4,.8,1.2].flatMap(beta=>[.4,.8,1.6].flatMap(Us=>[.5e-15,1e-15,2e-15].map(sigma=>["buried",{beta,Us,sigma},{Us,sigma}]))));
study("benchmark",[300,500,1000,3000,10000].map((tau,i)=>["igbt",{depth:316,energy:0,tau,jTest:100},{tau,TCAD:[8.25,5.80,4.15,2.83,2.50][i],NB:Math.pow(.0315,2)/(1620*tau*1e-9)}]));
study("wavelength",["mos","gan","gaas"].flatMap(k=>[355,405,532,600,650,800,850,980,1064,1300,1550].map(lambda=>[k,{lambda}])));
doc.mc=[];
for(let count of [5000,50000,250000]){
 const v=X.mcCheck(P("buried"),count,421);
 const {bins,...summary}=v;doc.mc.push(summary);write("mc-"+count,bins);
}
write("mc",doc.mc);
const Z=[[0,0],[.005,2e16],[.01,2e17],[.014,3e17],[.018,2e17],[.022,5e16],[.03,0],[5,0]];
const fit=[.08,.15,.3,.5,.7,.9,1.1,1.4].map(x=>[x,5e15*(-Math.expm1(-((x/.8)**2)))]);
for(let [f,head,pairs] of [["profile","x_um;Nt_cm3",Z],["fit","U_J_cm3;Nt_cm3",fit]]){
 fs.writeFileSync("examples/"+f+".csv",[head,...pairs.map(a=>a.map(v=>String(v).replace(".",",")).join(";"))].join("\r\n"));
}
project("profile-loaded",P("sheet",{damage:"measured",profile:Z}));
project("benchmark",P("igbt",{depth:316,energy:0,tau:1000,jTest:100}));
project("early-532",P("mos",{L:.05,film:50,tox:5,width:2,pulse:"rect",input:"peak",peakPower:Math.PI*.025,trans:1,vg:0,vd:.5,mu:340,lambda:532,delay:1,probeZ:.025}));
fs.writeFileSync("data/study.json",JSON.stringify({doc,datasets}));
console.log("done");

