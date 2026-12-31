"use strict";
// Cross-check the independently digitised axes of Figs. 1, 2 and
// 5–7 in the Teng manuscript. All times below are in ps. Amplitude
// and decay times are read from the 0.6 V slice, never re-fitted.
const read=require("./study-table.cjs");
const {publish}=require("./publish39.cjs");

function response(a,b,tau){
 if(!(a>=0&&b>a&&tau>0&&Number.isFinite(tau)))throw Error("Invalid post-peak integration");
 return .001*tau*Math.exp(-a/tau)*(-Math.expm1(-(b-a)/tau));
}
function identify(amplitude,fast,slow,a,b,delta){
 const f=response(a,b,fast);
 const qFast=amplitude*f;
 if(slow===null)return {qFast,max_pC:qFast,slow_mA:null,physical:null};
 if(!(slow>fast))throw Error("Invalid decay order");
 const s=response(a,b,slow),slow_mA=(delta-qFast)/(s-f);
 return {qFast,max_pC:amplitude*s,slow_mA,physical:+(slow_mA>=0&&slow_mA<=amplitude)};
}
function constant(t1,t2,width,first,second){
 if(t2<t1+width||!(width>0))throw Error("Disjoint equal windows required");
 return first>second&&second>0?.001*(t2-t1)/Math.log(first/second):null;
}
function integrate(current,key,a,b){
 const wave=current.filter(r=>r.time_ps>=a&&r.time_ps<=b);
 if(!wave.length||wave[0].time_ps!==a||wave.at(-1).time_ps!==b)return null;
 let result=0;
 for(let i=1;i<wave.length;i++){
   const prev=wave[i-1],now=wave[i];
   result+=.0005*(now.time_ps-prev.time_ps)*(now[key]+prev[key]);
 }
 return result;
}
const intervals=[[100,500],[500,1000],[1000,3000],[3000,5000],[5000,10000],[8000,10000],[1000,10000]];
function calculate(){
 const curve=read("teng-charge37"),current=read("teng-current37"),model=read("long38");
 const windows=[],diagnostics=[],offsets=[];
 const lab=new Map(curve.map(v=>[v.time_ps,v]));
 for(const vg of [0,1]){
   const {peak_mA,fast_ps,slow_ns}=read("teng-bias37").find(r=>r.gate_V===vg&&r.drain_V===.6);
   const tau=slow_ns===null?null:slow_ns*1000;
   const predicted=new Map(model.filter(r=>r.gate_V===vg&&r.geom==="base").map(v=>[v.time_ps,v.model_pC]));
   const q=t=>lab.get(t)["vg"+vg+"_pC"];
   const biases=[0,...[-1000,-500].map(t=>1000*(q(-100)-q(t))/(-100-t))];
   const header={gate_V:vg,drain_V:.6,peak_mA,fast_ps,slow_ns};
   for(const [a,b] of intervals){
     const delta=q(b)-q(a),measured=integrate(current,"vg"+vg+"_mA",a,b);
     const simulation=predicted.get(b)-predicted.get(a);
     const base=identify(peak_mA,fast_ps,tau,a,b,delta);
     const adjusted=[];
     for(const shift of [-20,0,20])for(const dc of biases){
       const corrected=delta-.001*(b-a)*dc;
       const v=identify(peak_mA,fast_ps,tau,a-shift,b-shift,corrected);
       adjusted.push(v.slow_mA??(corrected-v.qFast));
     }
     windows.push({...header,from_ps:a,to_ps:b,fig2_pC:delta,fig1_pC:measured,model_pC:simulation,
       mean_mA:1000*delta/(b-a),model_mA:1000*simulation/(b-a),
       fastOnly_pC:base.qFast,upper_pC:base.max_pC,residual_pC:delta-base.qFast,
       slow_mA:base.slow_mA,physical:base.physical,diagnostic:tau?"amplitude_mA":"residual_pC",
       min:Math.min(...adjusted),max:Math.max(...adjusted)});
   }
   for(const [i,dc] of biases.entries()){
     const corrected=t=>q(t)-q(-100)-.001*(t+100)*dc;
     const target=i?corrected(10000):q(10000);
     offsets.push({gate_V:vg,mode:["published","pre1000","pre500"][i],start_ps:[null,-1000,-500][i],
       dc_uA:1000*dc,target_pC:target,model_pC:predicted.get(10000),
       errPct:100*(predicted.get(10000)/target-1)});
     const first=corrected(3000)-corrected(1000),last=corrected(10000)-corrected(8000);
     const expected=tau?Math.exp(-7000/tau):null;
     diagnostics.push({...header,mode:offsets.at(-1).mode,first_pC:first,last_pC:last,observedRatio:last/first,
       expectedRatio:expected,tauEffective_ns:constant(1000,8000,2000,first,last)});
   }
 }
 return {windows,diagnostics,offsets};
}
function generate(){
 const r=calculate();
 publish("decayTest",r.windows);publish("late",r.diagnostics);publish("offset",r.offsets);
 return r;
}
if(require.main===module)generate();
module.exports={generate,calculate,identify,response,constant,integrate};
