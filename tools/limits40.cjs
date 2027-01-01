"use strict";
// Isolation of electron and hole recovery. Bisection only inside bracketed
// sign changes. The model does not assume Uce monotone in the mobility.
const S=require("../src/igbt.js"),fs=require("node:fs"),path=require("node:path"),X=require("../src/experiment.js");
function point(input){
 const {states:[r,d,b]}=S.paired(input);
 return {delta_mV:1e3*(b.m.Vce_V-r.m.Vce_V),dBase_mV:1e3*(b.m.base_V-r.m.base_V),
   damage_mV:1e3*(d.m.Vce_V-r.m.Vce_V),muN:b.m.muN,muP:b.m.muP,
   dOhmic_mV:1e3*(b.m.ohmic_V-r.m.ohmic_V),dQ_pct:100*(b.m.Q_uCcm2/r.m.Q_uCcm2-1)};
}
function root(c,key,l,h){
 const fn=v=>point({...c,[key]:v}).delta_mV;
 const y=fn(l);
 if(y*fn(h)>0)return "";
 for(let i=0;i<30;i++){
   const v=(l+h)/2;
   if(fn(v)*y>0)l=v;else h=v;
 }
 return (l+h)/2;
}
const thresholds=[],times=[];
for(const quality of [1,2,3]){
 for(const center_um of [20,30,40,80,150,300,330]){
   const c={center_um,quality};
   const both=point(c);
   thresholds.push({center_um,quality,...both,nOnly_mV:point({...c,limitP:420}).delta_mV,
     pOnly_mV:point({...c,limitN:1200}).delta_mV,
     recCross:root(c,"recovery",0,1),captureCross:root(c,"capture_cm2",0,1e-15),
     jointCross:root({...c,extraGate_cm3:2e15},"capture_cm2",0,2e-15)});
 }
 const pair=S.paired({quality,extraGate_cm3:2e15});
 for(const a of pair.states)for(const step of [.042,.021,.0105,.00525]){
   const trace=a.b.turnOff(a.point,step);
   times.push({quality,step,state:a.m.state,count:trace.data.length,t10_ns:trace.t10,final:trace.data.at(-1).fraction,
     err:trace.err,maxResidual:trace.maxResidual});
 }
}
for(const [name,v] of Object.entries({threshold40:thresholds,time40:times}))
 fs.writeFileSync(path.join(__dirname,"..","data",name+".csv"),X.csv(v)+"\r\n");
