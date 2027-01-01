"use strict";
const fs=require('node:fs'),path=require('node:path');
const root=path.resolve(__dirname,".."),target=path.join(root,"data");
const assert=require("node:assert/strict");

const S=require(path.join(root,"src/igbt.js")),X=require(path.join(root,"src/experiment.js"));
const summary=[],all=[];
for(const quality of [1,2,3])for(const sigma_um of [2.5,5,10]){
 const params={config:{sigma_um,quality,extraGate_cm3:0,recovery:.6,channelRecovery:0},
  positions_um:Array.from({length:101},(_,i)=>i/2),peaks_cm3:[1e15/sigma_um],captures_cm2:[0,1e-16,1.1e-16,2e-16,3e-16]};

 const runs=S.sweep(params).tables.frontier;
 for(const r of runs)all.push({quality,sigma_um,...r});
 for(const capture_cm2 of params.captures_cm2){
  const group=runs.filter(r=>r.capture_cm2===capture_cm2);
  for(const key of ['delta_mV','dBase_mV']){
   const min=group.reduce((a,b)=>a[key]<b[key]?a:b);
   const p=S.paired({...params.config,center_um:min.center_um,peak_cm3:min.peak_cm3,capture_cm2});
   const baseSheet=p.states[0].b.indices.reduce((sum,k)=>sum+p.ctx.profile[k]*p.ctx.g.dz[k]*100,0);
   const negative=group.filter(r=>r[key]<0);
   summary.push({quality,sigma_um,capture_cm2,peak_cm3:min.peak_cm3,metric:key,center_um:min.center_um,min_mV:min[key],base_mV:min.dBase_mV,channel_mV:min.dChannel_mV,damage_mV:1e3*(min.damage_V-min.reference_V),dQ_pct:min.dQ_pct,baseSheet_cm2:baseSheet,low_um:negative.at(0)?.center_um??"",high_um:negative.at(-1)?.center_um??""});
  }
 }
}

// Near the emitter the Gaussian is clipped at x=1 µm by the base boundary.
// Normalize the sheet of active traps in that region alone, keeping capture,
// current, channel response and the two independent recovery knobs separate.
const fixed=[],sheetTarget=1e11*Math.sqrt(2*Math.PI);
function sheet(pair){
 const {ctx,states:[ref]}=pair;
 return ref.b.indices.reduce((sum,k)=>sum+ctx.profile[k]*ctx.g.dz[k]*100,0);
}
function append(c,kind,pair){
 const {states:[ref,damage,both]}=pair;
 const delta=(key,v=both)=>1e3*(v.m[key]-ref.m[key]);
 const baseSheet_cm2=sheet(pair);
 if(kind==="equal")assert.ok(Math.abs(baseSheet_cm2/sheetTarget-1)<1e-12);
 assert.ok(Math.abs(delta("Vce_V")-delta("channel_V")-delta("base_V"))<1e-8);
 assert.ok(both.m.muChannel<=400+1e-8);
 fixed.push({kind,...c,baseSheet_cm2,delta_mV:delta("Vce_V"),channel_mV:delta("channel_V"),
  base_mV:delta("base_V"),damage_mV:delta("Vce_V",damage),muN:both.m.muN,muP:both.m.muP,
  muChannel:both.m.muChannel,deltaQ_pct:100*(both.m.Q_uCcm2/ref.m.Q_uCcm2-1),maxField_Vcm:both.m.maxField_Vcm});
}
for(const sigma_um of [2.5,5,10])for(const quality of [2,3]){
 for(let j=0;j<=160;j++){
   const center_um=j/10;
   const c={center_um,sigma_um,quality,peak_cm3:1e15/sigma_um,channelRecovery:0,recovery:.6,capture_cm2:1e-16,current_Acm2:100};
   const pair=S.paired(c);
   append(c,"nominal",pair);
   const equal={...c,peak_cm3:c.peak_cm3*sheetTarget/sheet(pair)};
   append(equal,"equal",S.paired(equal));
 }
}
const response=[];
const project=require("../examples/igbt/emitter.json");
for(const current_Acm2 of [20,50,100,150,200,300]){
 for(const capture_cm2 of [1e-17,1e-16,3e-16,1e-15]){
   const c={...project,current_Acm2,capture_cm2};
   const change=f=>{
     const [a,,b]=S.paired({...c,recovery:f}).states;
     return 1000*(b.m.Vce_V-a.m.Vce_V);
   };
   const end=change(1),damage_mV=change(0),delta_mV=change(.6);
   let lo=0,hi=1;
   if(damage_mV>0&&end<0)for(let k=0;k<32;k++){
     const mid=(lo+hi)/2;
     if(change(mid)<0)hi=mid;else lo=mid;
   }
   response.push({current_Acm2,capture_cm2,damage_mV,delta_mV,full_mV:end,
     recCross:damage_mV>0&&end<0?hi:""});
 }
}
assert.equal(all.length,4545);assert.equal(fixed.length,1932);assert.equal(response.length,24);
assert.ok(all.every(r=>r.damage_V>=r.reference_V&&r.dChannel_pct<1e-8&&r.maxField_Vcm<1e4));
for(const [file,t] of Object.entries({summary,all,fixed,response})){
 const name=path.join(target,"emitter40-"+file+".csv");
 fs.writeFileSync(name,X.csv(t)+"\r\n");
 console.log(file,t.length);
}
