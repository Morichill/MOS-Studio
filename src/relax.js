"use strict";
// Optional handoff to isothermal drift-diffusion after the hot-carrier
// interval. Transfer absolute illuminated and dark states separately.
// No subtraction, clipping or charge renormalisation at the interface.
const E=require("./emc.js"),J=require("./junction.js"),D=require("./drift.js");
const {Q}=require("./pic.js"),{filter}=require("./transient.js");
function settings(raw,cfg){
 const c=J.checked(raw,{end_ps:10000,initial_fs:5,growth:1.13},
   {end_ps:[1,1e7],initial_fs:[.1,100],growth:[1.01,1.3]},{},"continuation");
 if(cfg.emc.resistance_ohm||c.end_ps<=cfg.emc.end_ps+.001*cfg.emc.dt_fs)
   throw Error("Continuation needs fixed contact potentials and a later end time");
 return c;
}
function handoff(device,w){
 const {dc,p,g}=device,v=J.material(p).V;
 const y=dc.y.slice();
 let ne=0,nh=0;
 for(let a=0;a<g.k;a++){
   const scale=g.area[a]*p.width_um;
   const n=w.bank.n[a],h=w.bank.h[a];
   ne+=n;nh+=h;
   y[3*a]=w.field.potential[a]/v;y[3*a+1]=n/scale;y[3*a+2]=h/scale;
 }
 return {...dc,y,ne,nh,charge_fC:Array.from(w.field.terminalQ,x=>Q*x)};
}
function continueRun(start,params){
 const {device,cfg,dark,worlds}=start,{p,g}=device;
 const tau=cfg.emc.bandwidth_GHz?1000/(2*Math.PI*cfg.emc.bandwidth_GHz):0;
 let {read,integral,measured,time}=start;
 const branches=[dark,...worlds].map(w=>({state:handoff(device,w),
   solver:D.make(p,g),count:w.count??-cfg.fingers}));
 const init=branches.map(b=>b.state);
 const difference=key=>branches.reduce((s,b)=>s+b.count*b.state[key],0);
 const transferN=difference("ne"),transferH=difference("nh");
 const checkpoints=[50,100,200,500,1000,1500,2000,3000,5000,10000,1e5,1e6,params.end_ps]
  .filter(t=>t>time&&t<=params.end_ps);
 const rows=[];
 let step=params.initial_fs*.001,maxKCL=0,error=0,gauss=0;
 let ne=transferN,nh=transferH;
 for(const mark of checkpoints){
   while(time<mark){
     const dt=Math.min(step,mark-time),next=dt===mark-time?mark:time+dt;
     let input=0;
     for(const b of branches){
       const s=b.state=b.solver.evolve(b.state,dt);
       input-=b.count*s.current[0];
       ne-=b.count*(s.lostN+s.outN);nh-=b.count*(s.lostP+s.outP);
       maxKCL=Math.max(maxKCL,Math.abs(s.kcl_mA));
       gauss=Math.max(gauss,Math.abs(s.gauss_fC));
     }
     const filtered=filter(read,input,dt,tau);
     read=filtered.end;measured+=filtered.area;integral+=dt*input;
     const deltaN=difference("ne"),deltaH=difference("nh");
     error=Math.max(error,Math.abs(deltaN-ne),Math.abs(deltaH-nh));
     rows.push({time_ps:next,step_ps:dt,source_mA:input,read_mA:read,
       source_fC:integral,read_fC:measured,deltaN,deltaH});
     time=next;
     step=Math.min(step*params.growth,.045*time);
   }
 }
 const originQ=init.reduce((s,v,i)=>s+branches[i].count*v.charge_fC[0],0);
 return {parameters:params,rows,summary:{handoff_ps:start.time,transferN,transferH,
   initialMetal_fC:originQ,initialRead_mA:start.read,initialSource_fC:start.integral,
   finalSource_fC:integral,finalRead_fC:measured,finalRead_mA:read,finalN:ne,finalH:nh,
   steps:rows.length,end_ps:time,errorParticles:error,kcl_mA:maxKCL,gauss_fC:gauss,
   flags:["DD_CONTINUATION","MOMENTUM_RELAXED",...(Math.abs(read)>.01*Math.abs(start.read)?["TAIL_OPEN"]:[])]}};
}
function run(input,progress=()=>{}){
 if(!input||typeof input!=="object"||Array.isArray(input))throw Error("Invalid hybrid input");
 const {continuation,...raw}=input;
 const params=settings(continuation,E.settings(raw));
 const data=E.simulate(raw,f=>progress(.9*f),state=>continueRun(state,params));
 progress(1);
 return data;
}
// Branch the *same* random trajectory at prescribed times. The
// continuation consumes copies of the arrays, leaving the EMC intact.
function branches(raw,times,options={},progress=()=>{}){
 const cfg=E.settings(raw),params=settings(options,cfg),dt=cfg.emc.dt_fs*.001;
 const l=cfg.light,last=Math.max(3*l.fwhm_ps,l.second?l.delay_ps+3*l.second.fwhm_ps:0);
 if(!Array.isArray(times)||times.length<1||times.length>20||
    times.some(t=>!Number.isFinite(t)||t<last||t>cfg.emc.end_ps||Math.abs(t/dt-Math.round(t/dt))>1e-8))
   throw Error("Invalid handoff instants");
 const steps=new Set(times.map(t=>Math.round(t/dt))),branches=[];
 if(steps.size!==times.length)throw Error("Duplicate handoff instant");
 const run=E.simulate(raw,progress,null,{steps,capture:state=>branches.push(continueRun(state,params))});
 if(branches.length!==times.length)throw Error("Missed handoff");
 return {...run,branches};
}
module.exports={settings,handoff,continueRun,run,branches};
