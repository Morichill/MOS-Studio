"use strict";
// Paired, post-exposure Si IGBT calculations. Coordinate x is always measured
// from the emitter. Mobilities are low-field values in cm²/(V s).
const L=require("./physics.js"),P=require("./plasma.js"),D=require("./device.js");
const defaults=Object.freeze({
  "mode": "gaussian",
  "recovery": 0.6,
  "extraGate_cm3": 0,
  "peak_cm3": 200000000000000,
  "center_um": 150,
  "sigma_um": 5,
  "energy_nJ": 1.5,
  "width_ps": 0.2,
  "waist_um": 1.4,
  "wavelength_nm": 1550,
  "pulses": 1,
  "side": "front",
  "tau_ns": 1000,
  "current_Acm2": 100,
  "gate_V": 15,
  "scatter_cm3": 50000000000000000,
  "capture_cm2": 1e-16,
  "limitN": 1400,
  "limitP": 470,
  "activation_cm3": 100000000000000,
  "quality": 2,
  "channelRecovery": 0.6,
  "limitChannel": 550,
  "chargedFraction": 0,
  "dose_Jcm3": 0.8,
  "ceiling_cm3": 5000000000000000
});
const bounds={
 extraGate_cm3:[0,1e18],recovery:[0,1],channelRecovery:[0,1],peak_cm3:[0,1e18],center_um:[0,351],sigma_um:[.002,120],
 energy_nJ:[0,100],width_ps:[.2,10000],waist_um:[.5,20],wavelength_nm:[400,1600],
 pulses:[1,1e6],tau_ns:[300,10000],current_Acm2:[1,300],gate_V:[8,20],
 scatter_cm3:[1e15,1e20],capture_cm2:[0,1e-13],limitN:[1200,1800],limitP:[420,700],
 limitChannel:[400,1000],activation_cm3:[1e10,1e20],quality:[1,3],chargedFraction:[-1,1],
 dose_Jcm3:[.01,10000],ceiling_cm3:[1e10,1e18]
};
function parse(raw){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Ожидается объект параметров IGBT.");
 for(const key of Object.keys(raw))if(!Object.hasOwn(defaults,key))throw Error("Неизвестный параметр IGBT: "+key);
 const c={...defaults,...raw};
 if(!["gaussian","laser"].includes(c.mode)||!["front","back"].includes(c.side))throw Error("Проверьте mode и side.");
 for(const [key,[a,b]] of Object.entries(bounds)){
   const v=c[key];
   if(!Number.isFinite(v)||v<a||v>b||(["quality","pulses"].includes(key)&&!Number.isInteger(v)))
     throw Error(key+" ∈ ["+a+" … "+b+"]");
 }
 if(c.mode==="laser"&&c.extraGate_cm3)throw Error("Дополнительный слой доступен только для заданного профиля.");
 return c;
}
function parameters(c){
 return {...L.preset("power"),quality:c.quality,tau:c.tau_ns,jTest:c.current_Acm2,vg:c.gate_V,
   scatter:c.scatter_cm3,sigma:c.capture_cm2,damage:c.mode==="laser"?"dose":"manual",
   manualZ:c.center_um,manualN:c.peak_cm3,manualSigma:c.sigma_um,
   energy:c.mode==="laser"?c.energy_nJ:0,width:c.width_ps,lambda:c.wavelength_nm,waist:c.waist_um,
   focus:c.side==="back"?351-c.center_um:c.center_um,source:c.side,pulses:c.pulses,Us:c.dose_Jcm3,ceiling:c.ceiling_cm3};
}
// Refine around a prescribed layer independently of the optical Rayleigh range.
// Keep both material interfaces on cell faces, even for sub-10 nm profiles.
function prescribed(p,c){
 const edges=[0,p.driftStart,p.depth-p.fsWidth,p.depth];
 const n=[64,128,256][p.quality-1];
 for(const [l,r,count] of [[0,1,n],[1,316,n],[316,351,n/4]]){
   for(let j=1;j<count;j++)edges.push(l+(r-l)*Math.sin(Math.PI/2*j/count)**2);
 }
 const per=n/16;
 const layers=[[p.manualZ,p.manualSigma],[.018,.012]];
 for(const [center,sigma] of layers)for(let j=-6*per;j<=6*per;j++){
   const x=center+sigma*(j+.5)/per;
   if(x>0&&x<p.depth&&edges.every(e=>Math.abs(x-e)>1e-6))edges.push(x);
 }
 edges.sort((a,b)=>a-b);
 const dz=Float64Array.from(edges.slice(1),(r,i)=>(r-edges[i])*1e-6);
 const x=Float64Array.from(edges.slice(1),(r,i)=>(r+edges[i])*5e-7);
 // Three-point Gauss–Legendre average. Interface faces may cut the fine
 // uniform layer grid at any offset, including in the central cell.
 function density(u){
   return L.defect(p,0,0,u)+c.extraGate_cm3*Math.exp(-.5*((u-.018)/.012)**2);
 }
 const profile=x.map((u,i)=>{
   const y=u*1e6,d=.5*Math.sqrt(.6)*dz[i]*1e6;
   return (5*density(y-d)+8*density(y)+5*density(y+d))/18;
 });
 return {g:{x,dz,nz:x.length},profile,optical:null};
}
function irradiated(p){
 const {g,depth,check,peaks}=L.simulate(p);
 return {g,profile:depth,optical:{check,activeRadius_um:p.activeR,maxLocal_cm3:peaks.Nt.peak,
   maxTemperature_K:p.T0+peaks.tMax.peak,peakPairs_cm3:peaks.nMax.peak,
   peakPosition_um:peaks.Nt.z===null?null:g.swap(peaks.Nt.z*1e-6)*1e6}};
}
// The extra positive scattering rate and the removable pre-existing rate
// are independent assumptions. Fraction zero is the damage-only null model.
function budget(N,mu,limit,c){
 const cost=N/c.scatter_cm3;
 const removable=(1-mu/limit)*(-Math.expm1(-N/c.activation_cm3));
 return {cost,removable,critical:removable>0?cost/removable:null};
}
function ratio(N,mu,limit,f,c){
 const {cost,removable}=budget(N,mu,limit,c);
 return 1/(1+cost-f*removable);
}
function channel(p,c,g,N,f,trapped){
 const gate=D.gate(p),rows=[];
 let sum=0,w=0,sheet=0;
 for(let i=0;i<g.nz;i++){
   const x=g.x[i]*1e9,d=g.dz[i]*1e9;
   if(x>=p.driftStart*1000)continue;
   const a=Math.exp(-(x-.5*d)/p.gateDepth)*(-Math.expm1(-d/p.gateDepth));
   const local=p.mu*ratio(N[i],p.mu,c.limitChannel,f,c);
   sum+=a*local;w+=a;sheet+=a*trapped[i]*p.gateDepth*1e-7;
   rows.push({x_nm:x,Nt_cm3:N[i],local,weight:a});
 }
 rows.sort((a,b)=>a.x_nm-b.x_nm);
 const s={mu:sum/w,Vt:gate.Vt-L.q*1e4*c.chargedFraction*sheet/gate.C,T:p.T0};
 const {sat,u,gm}=D.igbtCap(p,s,p.vg);
 if(p.jTest>sat)throw Object.assign(Error("Ток выше предела канала ("+sat.toPrecision(4)+" А/см²). Повысьте Uзэ или уменьшите J."),{code:"CHANNEL_LIMIT",sat});
 return {s,rows,sat,sheet,drop:2*p.jTest/gm/(u+Math.sqrt(Math.max(0,u*u-2*p.jTest/gm)))};
}
function weighted(b,x){
 let n=0,p=0,mn=0,mp=0;
 for(let i=0;i<x.length;i++){
   const holes=b.dx[i]*x[i],electrons=b.dx[i]*(x[i]+b.don[i]);
   p+=holes;n+=electrons;mn+=electrons*b.mn[i];mp+=holes*b.mp[i];
 }
 return {n:mn/n,p:mp/p};
}
// Invert just the compact channel drop for a fixed base solution. No fit to
// the reference I-V. A null result means no feasible recovery in [0,1].
function breakEven(ctx,ref,both){
 const {c,p}=ctx;
 const {u}=D.igbtCap(p,both.ch.s,p.vg);
 const headroom=ref.m.Vce_V-both.m.Vce_V+both.m.channel_V;
 const v=Math.min(headroom,u);
 const mu=v>0?400*p.jTest/(p.gmArea*v*(u-.5*v)):null;
 const terms=both.ch.rows.map(r=>({w:r.weight,...budget(r.Nt_cm3,p.mu,c.limitChannel,c)}));
 const sum=terms.reduce((s,r)=>s+r.w,0);
 const at=f=>p.mu*terms.reduce((s,r)=>s+r.w/(1+r.cost-f*r.removable),0)/sum;
 const lo=at(0),hi=at(1);
 const result={available_V:headroom,minimumMu:mu,atZero:lo,atFull:hi,minimumRecovery:null};
 if(mu===null||mu>hi+1e-10)return result;
 if(mu<=lo+1e-10)return {...result,minimumRecovery:0};
 let a=0,b=1;
 for(let i=0;i<48;i++){
   const m=(a+b)/2;
   if(at(m)<mu)a=m;else b=m;
 }
 return {...result,minimumRecovery:b};
}
function solve(ctx,state,flags,reference){
 const {p,c,g,profile,zero}=ctx;
 const traps=flags.capture?profile:zero,mobile=flags.scatter?profile:zero;
 const f=flags.bulk?c.recovery:0;
 const transport={n:mobile.map(N=>ratio(N,p.bulkMu,c.limitN,f,c)),
                  p:mobile.map(N=>ratio(N,p.bulkMup,c.limitP,f,c))};
 const b=P.base(p,g,traps,false,transport);
 const point=b.at(p.jTest);
 const ch=channel(p,c,g,mobile,flags.channel?c.channelRecovery:0,flags.charge?profile:zero);
 const curve={maxField_Vcm:0,firstHigh_Acm2:null};
 const voltage=J=>D.voltage(p,{...ch.s,bulk:{drop:()=>{
   const v=J===p.jTest?point:b.at(J);
   curve.maxField_Vcm=Math.max(curve.maxField_Vcm,v.maxField);
   if(v.maxField>1e4)curve.firstHigh_Acm2=Math.min(J,curve.firstHigh_Acm2??J);
   return v.v;
 }}},p.vg,J);
 const mean=weighted(b,point.x),fixed=weighted(b,reference?.point.x??point.x);
 const peak=b.indices.reduce((a,k,i)=>profile[k]>profile[b.indices[a]]?i:a,0),k=b.indices[peak];
 const m={state,Vce_V:voltage(p.jTest),Q_uCcm2:point.Q*1e6,muN:b.mn[peak],muP:b.mp[peak],
   peak_cm3:state==="reference"?0:profile[k],peak_um:profile[k]>0?g.x[k]*1e6:"",muChannel:ch.s.mu,threshold_V:ch.s.Vt,
   base_V:point.v,channel_V:ch.drop,drift_V:point.vd,stop_V:point.vf,muBaseN:mean.n,muBaseP:mean.p,
   muFixedN:fixed.n,muFixedP:fixed.p,maxField_Vcm:point.maxField,ohmic_V:point.ohmic,
   balance:Math.abs(point.inj-point.front-point.loss)/point.inj,residual:point.err};
 return {b,ch,point,voltage,m,curve};
}
function paired(raw){
 const c=parse(raw),p=parameters(c);
 const input=c.mode==="laser"?irradiated(p):prescribed(p,c);
 const ctx={p,c,...input,zero:L.vec(input.g.nz)};
 const effects={capture:true,scatter:true,charge:true};
 const reference=solve(ctx,"reference",{});
 const damage=solve(ctx,"damage",effects,reference);
 const combined=solve(ctx,"combined",{...effects,bulk:true,channel:true},reference);
 return {ctx,states:[reference,damage,combined],effects};
}
function tail(states,quality){
 const times=new Set();
 for(const a of states){
   const t=a.b.turnOff(a.point,[.042,.021,.0105][quality-1]);
   if(t.t10===null)throw Error("Заряд не снизился до 10% за расчётное время.");
   Object.assign(a.m,{t10_ns:t.t10,offBalance:t.err,offResidual:t.maxResidual,recombined:t.rec});
   a.trace=t.data;
   for(const v of t.data)times.add(v.t);
 }
 // Plot up to at least the last 10% crossing. Beyond the end of a much
 // faster branch use its stated detection floor, never extend the slope.
 const stop=Math.max(Math.min(...states.map(s=>s.trace.at(-1).t)),...states.map(s=>s.m.t10_ns));
 times.add(stop);
 return [...times].sort((a,b)=>a-b).filter(t=>t<=stop).map(time_ns=>{
   const row={time_ns};
   for(const a of states){
     const t=a.trace,j=t.findIndex(v=>v.t>=time_ns),r=t[j],l=t[j-1];
     if(j<0){
       if(t.at(-1).fraction>=1e-7)throw Error("Недостаточная длительность расчёта спада.");
       row[a.m.state]=0;
     }else row[a.m.state]=r.t===time_ns?r.fraction:l.fraction+(r.fraction-l.fraction)*(time_ns-l.t)/(r.t-l.t);
   }
   return row;
 });
}
function simulate(raw={}){
 const {ctx,states,effects}=paired(raw),{p,c,g,profile,optical}=ctx;
 const [ref,damage,both]=states;
 const metrics=states.map(a=>a.m);
 const maxJ=Math.min(300,...states.map(a=>a.ch.sat*.99999));
 const grid=new Set([p.jTest,0,...Array.from({length:40},(_,i)=>(i+1)*maxJ/40)]);
 const iv=[...grid].sort((a,b)=>a-b).map(J_Acm2=>({J_Acm2,...Object.fromEntries(
   states.map(a=>[a.m.state+"_V",a.voltage(J_Acm2)]))}));
 const depth=ref.b.indices.map((k,i)=>{
   const row={x_um:g.x[k]*1e6,Nt_cm3:profile[k],dx_um:g.dz[k]*1e6,ND_cm3:ref.b.don[i]*1e15};
   for(const {m,b,point} of states){
     row[m.state+"N"]=b.mn[i];row[m.state+"P"]=b.mp[i];row[m.state+"Holes"]=point.x[i]*1e15;
   }
   return row;
 });
 const channel=both.ch.rows.map(({x_nm,Nt_cm3,local,weight},i)=>({x_nm,Nt_cm3,weight,
   reference:ref.ch.rows[i].local,damage:damage.ch.rows[i].local,combined:local}));
 const mechanisms=states.map(a=>({...a.m})),unavailableControls=[];
 for(const [state,toggle] of Object.entries({captureOnly:{capture:true},scatteringOnly:{scatter:true},
   chargeOnly:{charge:true},bulkRecovery:{...effects,bulk:true},channelRecovery:{...effects,channel:true}})){
   try{mechanisms.push(solve(ctx,state,toggle,ref).m)}
   catch(error){
     if(error.code!=="CHANNEL_LIMIT")throw error;
     unavailableControls.push({state,code:error.code,maxCurrent_Acm2:error.sat});
   }
 }
 const traces=tail(states,c.quality);
 const peak=both.m.peak_cm3,gatePeak=Math.max(...channel.map(r=>r.Nt_cm3));
 const flags=["POST_PULSE_ONLY","NO_BREAKDOWN","QUASINEUTRAL_1D"];
 if(c.recovery||c.channelRecovery)flags.push("HYPOTHETICAL_RECOVERY");
 if(optical){
   flags.push("DOSE_UNCALIBRATED","AREA_AVERAGE");
   if(optical.maxTemperature_K>=1687||optical.peakPairs_cm3>=1e20)flags.push("STRONG_EXCITATION");
 }
 if(states.some(a=>a.curve.maxField_Vcm>1e4))flags.push("HIGH_FIELD");
 if(metrics.some(a=>Object.values(a).some(v=>typeof v==="number"&&!Number.isFinite(v))))throw Error("Неустойчивое решение IGBT.");
 const summary={parameters:c,flags,optical,metrics,channelPeak_cm3:gatePeak,cells:g.nz,
   channelBreakEven:breakEven(ctx,ref,both),unavailableControls,tailFloor:1e-7,
   curves:Object.fromEntries(states.map(a=>[a.m.state,a.curve])),
   requiredFractionAtPeak:{n:peak<1?null:budget(peak,p.bulkMu,c.limitN,c).critical,
     p:peak<1?null:budget(peak,p.bulkMup,c.limitP,c).critical,
     channel:gatePeak<1?null:budget(gatePeak,p.mu,c.limitChannel,c).critical}};
 return {summary,tables:{metrics,iv,depth,channel,tail:traces,mechanisms}};
}
function sweep(raw){
 if(!raw||typeof raw!=="object"||Object.keys(raw).some(k=>!["config","positions_um","peaks_cm3","captures_cm2"].includes(k)))
   throw Error("Проверьте параметры серии IGBT.");
 const c=parse(raw.config);
 if(c.mode!=="gaussian")throw Error("Для серии задайте профиль gaussian.");
 const {positions_um,peaks_cm3,captures_cm2}=raw;
 const axes=[positions_um,peaks_cm3,captures_cm2];
 if(!axes.every(a=>Array.isArray(a)&&a.length&&a.length===new Set(a).size&&a.every(Number.isFinite))||
   axes.reduce((v,a)=>v*a.length,1)>4096)throw Error("Нужны три числовые оси без повторов, до 4096 сочетаний.");
 const frontier=[];
 for(const capture_cm2 of captures_cm2)for(const peak_cm3 of peaks_cm3)for(const center_um of positions_um){
   const {ctx,states:[ref,damage,both]}=paired({...c,center_um,peak_cm3,capture_cm2});
   const a=ref.m,b=both.m,inverse=breakEven(ctx,ref,both);
   frontier.push({capture_cm2,peak_cm3,center_um,extraGate_cm3:c.extraGate_cm3,
     reference_V:a.Vce_V,damage_V:damage.m.Vce_V,combined_V:b.Vce_V,
     delta_mV:1000*(b.Vce_V-a.Vce_V),dBase_mV:1000*(b.base_V-a.base_V),
     dChannel_mV:1000*(b.channel_V-a.channel_V),dQ_pct:100*(b.Q_uCcm2/a.Q_uCcm2-1),
     dFixedN_pct:100*(b.muFixedN/a.muFixedN-1),dFixedP_pct:100*(b.muFixedP/a.muFixedP-1),
     dChannel_pct:100*(b.muChannel/a.muChannel-1),maxField_Vcm:b.maxField_Vcm,
     requiredMu:inverse.minimumMu??"",requiredFraction:inverse.minimumRecovery??"",
     residual:Math.max(a.residual,damage.m.residual,b.residual)});
 }
 return {summary:{config:c,positions_um,peaks_cm3,captures_cm2,count:frontier.length,
   flags:["POST_PULSE_ONLY","NO_BREAKDOWN","QUASINEUTRAL_1D",...(c.recovery||c.channelRecovery?["HYPOTHETICAL_RECOVERY"]:[]),
     ...(frontier.some(r=>r.maxField_Vcm>1e4)?["HIGH_FIELD"]:[])]},tables:{frontier}};
}
module.exports={defaults,parse,parameters,budget,ratio,breakEven,paired,simulate,sweep,tail};
