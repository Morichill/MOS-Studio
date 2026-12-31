"use strict";
// Terminal traces, closed carrier budgets and a separate monitor response.
const L=require("./physics.js"),J=require("./junction.js"),D=require("./drift.js");
const Q=L.q*1e15,quadrature=require("./screening.js").rule(12,1),K=4*Math.LN2;
const defaults={samples:8,growth:1.16,tail_ps:10000,bandwidth_GHz:20,detail:"full",
  terminal:"D",resistance_ohm:0,capacitance_fF:0,shotSeed:0,cycles:1,period_ps:10000};
function settings(raw={}){
 const p=J.checked(raw,defaults,{samples:[3,100],growth:[1.015,2],tail_ps:[1,1e7],
   bandwidth_GHz:[0,1e4],resistance_ohm:[0,1e8],capacitance_fF:[0,1e7],shotSeed:[0,4294967295],
   cycles:[1,64],period_ps:[1,1e9]},
   {detail:["full","trace","summary"],terminal:["D","S"]},"time");
 if(!Number.isInteger(p.samples))throw Error("Invalid time.samples");
 if(!Number.isInteger(p.shotSeed))throw Error("Invalid time.shotSeed");
 if(!Number.isInteger(p.cycles))throw Error("Invalid time.cycles");
 if(!p.resistance_ohm&&p.capacitance_fF)throw Error("A capacitive load requires positive resistance");
 return p;
}
// Exact normal integral to round-off. Use narrow subintervals even where
// two distant pulses share a time mesh. Each active term sums to one.
function fraction(left,right,c){
 if(!c.c)return 0;
 if(c.rect)return Math.max(0,Math.min(right,c.t+c.w/2)-Math.max(left,c.t-c.w/2))/c.w;
 const a=Math.max(-4,(left-c.t)/c.w),b=Math.min(4,(right-c.t)/c.w);
 if(b<=a)return 0;
 const n=Math.ceil((b-a)*2),d=(b-a)/n;
 let f=0;
 for(let i=0;i<n;i++)for(const u of quadrature){
   const x=a+(i+u.x)*d;
   f+=u.weight*Math.exp(-K*x*x);
 }
 return f*d*Math.sqrt(K/Math.PI);
}
function timeline(l,opt,t){
 const edges=[];
 if(t.cycles>1){
   // Each block ends at the left edge of the next exposure. Repeat the
   // optical source only. The device and monitor keep their full state.
   const last=timeline(l,opt,{...t,cycles:1});
   const span=last.edges.at(-1)-t.tail_ps-last.edges[0];
   if(t.period_ps<span+1)throw Error("Period must exceed pulse window by at least 1 ps");
   const block=timeline(l,opt,{...t,cycles:1,tail_ps:t.period_ps-span});
   const fractions=[],ends=[];
   edges.push(block.edges[0]);
   for(let j=0;j<t.cycles;j++){
     const v=j===t.cycles-1?last:block;
     for(let k=1;k<v.edges.length;k++){
       const x=v.edges[k]+j*t.period_ps;
       if(x<=edges.at(-1))throw Error("Time resolution exceeded");
       edges.push(x);fractions.push(v.fractions[k-1]);
     }
     ends.push(edges.length-1);
   }
   return {edges,fractions,ends};
 }
 function pulse(center,w){
   for(let j=-3*t.samples;j<=3*t.samples;j++)edges.push(center+j*w/t.samples);
 }
 pulse(0,l.fwhm_ps);
 if(l.shape==="gate")for(let j=0;j<=t.samples;j++)edges.push((j/t.samples-.5)*l.fwhm_ps);
 if(l.second)pulse(l.delay_ps,l.second.fwhm_ps);
 const end=Math.max(...edges)+t.tail_ps;
 // Start with short steps after each pulse, also in a long inter-pulse gap.
 function tail(center,w){
   let x=center+3*w,step=w/t.samples;
   while(x<end){
     step*=t.growth;x+=step;
     if(x<end)edges.push(x);
   }
 }
 tail(0,l.fwhm_ps);
 if(l.second)tail(l.delay_ps,l.second.fwhm_ps);
 edges.push(end);edges.sort((a,b)=>a-b);
 const unique=[edges[0]];
 for(const x of edges.slice(1))if(x>unique.at(-1)+1e-6)unique.push(x);
 unique[unique.length-1]=end;
 const fractions=unique.slice(1).map((right,j)=>opt.clock.map(c=>fraction(unique[j],right,c)));
 const sums=opt.clock.map((c,i)=>fractions.reduce((a,f)=>a+f[i],0));
 for(const f of fractions)for(let i=0;i<f.length;i++)if(sums[i])f[i]/=sums[i];
 return {edges:unique,fractions,ends:[unique.length-1]};
}
function filter(old,input,dt,tau){
 if(!tau)return {end:input,area:input*dt};
 const delta=(input-old)*(-Math.expm1(-dt/tau));
 return {end:old+delta,area:input*dt-tau*delta};
}
function trace(p,g,l,t,opt,d,dc,h=null){
 const {edges,fractions,ends}=timeline(l,opt,t),n=edges.length;
 const history=[];
 let initialQ=0,initialH=0,initialCount=0,localPeak=0,localRead=0;
 const random=t.shotSeed?require("./shot.js").sampler(t.shotSeed,p,g,opt):null;
 const all=[1,1,1,1,1];
 const thermal=h?require("./mosheat.js").make(p,g,opt,h):null;
 const fca=h?.fca?require("./intraband.js").make(p,g,opt,h.fca,dc,t.cycles):null;
 let thermalRow=thermal?{dT_K:0,channel_K:0,hot_fJ:0,lattice_fJ:0,outHeat_fJ:0}:null;
 if(fca)thermalRow.fca_fJ=0;
 let work_fJ=0;
 const full=t.detail==="full",keep=t.detail!=="summary";
 const node=t.terminal==="D"?"drain":"source",idx=D.terms.indexOf(t.terminal);
 if(t.resistance_ohm)d.connect(dc,t.terminal,t.resistance_ohm,t.capacitance_fF);
 const circuit={terminal:t.terminal,supply_V:(dc.bias[node]??0)+dc.current[idx]*t.resistance_ohm/1000,
   peak_mV:0,peak_ps:null,error_mA:0,supply_fC:0};
 let voltage=0,supply=0;
 const tau=t.bandwidth_GHz?1e3/(2*Math.PI*t.bandwidth_GHz):0;
 const sums=()=>[0,0,0,0],raw=sums(),monitor=sums(),integral=sums(),filtered=sums(),peak=sums(),when=sums();
 const peakRead=sums(),tRead=sums(),cond=sums(),disp=sums();
 const balance={kcl_mA:Math.abs(dc.kcl_mA),gauss_fC:Math.abs(dc.gauss_fC),step_pairs:0,generated:0,
   nOut:0,pOut:0,nLoss:0,pLoss:0,nError:0,pError:0,trapError:0};
 let prev=dc,peakState=dc,highest=0,maxDeltaP=0,minDeltaP=0,maxDeltaN=0,minDeltaN=0,peakHole=dc;
 const rows=[],add=L.vec(g.k);
 function row(s,j){
   const r={t_ps:edges[j],dt_ps:j?edges[j]-edges[j-1]:0,born:s.born,
     excess_e:s.ne-dc.ne,excess_h:s.nh-dc.nh,captured:s.occupied-dc.occupied,
     bodySignal_mV:1e3*(s.center_V-dc.center_V),surface_mV:1e3*(s.surface_V-dc.surface_V),
     sheet_cm2:s.sheet_cm2,mobility:s.mu,kcl_mA:s.kcl_mA,gauss_fC:s.gauss_fC,
     nLoss:s.lostN,pLoss:s.lostP,nOut:s.outN,pOut:s.outP,load_mV:voltage*1e3,supply_mA:supply,work_fJ,...thermalRow};
   for(let i=0;i<4;i++){
     const a=D.terms[i];
     r["dI"+a+"_mA"]=raw[i];r["read"+a+"_mA"]=monitor[i];r["Q"+a+"_fC"]=integral[i];
     r["transport"+a+"_mA"]=s.transport_mA[i]-dc.current[i];
     r["disp"+a+"_mA"]=s.displacement_mA[i];
   }
   rows.push(r);
 }
 if(keep)row(dc,0);
 for(let j=1;j<n;j++){
   const dt=edges[j]-edges[j-1],weights=fractions[j-1];
   add.fill(0);
   if(random)random.step(weights,add);
   else for(let b=0;b<5;b++)if(weights[b]){
     const w=weights[b],density=opt.density[b];
     for(let k=0;k<g.k;k++)add[k]+=density[k]*w;
   }
   let trial=null;
   const empty=random&&prev===dc&&random.report.born===0;
   if(thermal){
     // Use midpoint carrier densities in the Drude loss. When mobility
     // changes, correct transport once with the updated lattice temperature.
     if(fca&&h.fca.mode==="dynamic"&&(weights[0]||weights[1])&&!empty)
       trial=d.evolve(prev,dt,add);
     const extra=fca?fca.advance(weights,prev,trial??prev):null;
     thermalRow=thermal.advance(edges[j],dt,random?all:weights,random?.density,extra);
     if(fca)thermalRow.fca_fJ=fca.stats.absorbed_fJ;
     if(h.mobilityExponent)d.thermalMobility(thermal.H,h);
   }
   const s=empty&&!(fca&&h.mobilityExponent)?dc:trial&&!h.mobilityExponent?trial:d.evolve(prev,dt,add);
   // Potential of the back gate can differ from that of a selective tie.
   const bodyPlate=p.stack==="soi"?p.back_V:p.body_V;
   work_fJ+=dt*((s.bias.source??0)*s.current[0]+s.bias.drain*s.current[1]-p.drain_V*dc.current[1]+
     p.gate_V*s.current[2]+p.body_V*(s.transport_mA[3]-dc.current[3])+bodyPlate*s.displacement_mA[3]);
   const lastV=voltage;
   voltage=(s.bias[node]??0)-(dc.bias[node]??0);
   supply=s.current[idx]-dc.current[idx]+t.capacitance_fF*(voltage-lastV)/dt;
   circuit.supply_fC+=supply*dt;
   if(Math.abs(voltage*1e3)>Math.abs(circuit.peak_mV)){
     circuit.peak_mV=voltage*1e3;circuit.peak_ps=edges[j];
   }
   circuit.error_mA=Math.max(circuit.error_mA,Math.abs(s.loadError_mA));
   balance.generated+=s.born;balance.nOut+=s.outN;balance.pOut+=s.outP;
   balance.nLoss+=s.lostN;balance.pLoss+=s.lostP;
   balance.kcl_mA=Math.max(balance.kcl_mA,Math.abs(s.kcl_mA));
   balance.gauss_fC=Math.max(balance.gauss_fC,Math.abs(s.gauss_fC));
   balance.step_pairs=Math.max(balance.step_pairs,Math.abs(s.errN),Math.abs(s.errP),Math.abs(s.errTrap));
   for(let i=0;i<4;i++){
     raw[i]=s.current[i]-dc.current[i];
     const read=filter(monitor[i],raw[i],dt,tau);
     monitor[i]=read.end;
     integral[i]+=raw[i]*dt;filtered[i]+=read.area;
     cond[i]+=(s.transport_mA[i]-dc.current[i])*dt;
     disp[i]+=s.displacement_mA[i]*dt;
     if(Math.abs(raw[i])>Math.abs(peak[i])){
       peak[i]=raw[i];when[i]=edges[j];
       if(i===1)peakState=s;
     }
     if(Math.abs(monitor[i])>Math.abs(peakRead[i])){
       peakRead[i]=monitor[i];tRead[i]=edges[j];
     }
   }
   if(s.nh-dc.nh>maxDeltaP){maxDeltaP=s.nh-dc.nh;peakHole=s}
   maxDeltaN=Math.max(maxDeltaN,s.ne-dc.ne);
   minDeltaN=Math.min(minDeltaN,s.ne-dc.ne);
   minDeltaP=Math.min(minDeltaP,s.nh-dc.nh);
   highest=Math.max(highest,Math.abs(s.center_V-dc.center_V));
   if(keep)row(s,j);
   if(Math.abs(raw[1])>Math.abs(localPeak))localPeak=raw[1];
   if(Math.abs(monitor[1])>Math.abs(localRead))localRead=monitor[1];
   if(j===ends[history.length]){
     history.push({cycle:history.length+1,end_ps:edges[j],born:balance.generated-initialCount,
       beforeH:initialH,afterH:s.nh-dc.nh,captured:s.occupied-dc.occupied,peak_mA:localPeak,
       readPeak_mA:localRead,final_mA:raw[1],QD_fC:integral[1]-initialQ,total_fC:integral[1]});
     initialCount=balance.generated;initialH=s.nh-dc.nh;initialQ=integral[1];localPeak=localRead=0;
   }
   prev=s;
 }
 balance.nError=prev.ne-dc.ne-balance.generated+balance.nOut+balance.nLoss;
 balance.pError=prev.nh-dc.nh-balance.generated+balance.pOut+balance.pLoss;
 balance.trapError=prev.occupied-dc.occupied-balance.nLoss+balance.pLoss;
 const injected=random?random.report.born:opt.report.born*t.cycles;
 balance.generationError=balance.generated-injected;
 balance.sumQ_fC=integral.reduce((a,b)=>a+b,0);
 const ports={};
 for(let i=0;i<4;i++){
   const q=integral[i],gain=injected>1e-6?q/(Q*injected):null;
   ports[D.terms[i]]={dc_mA:dc.current[i],peak_mA:peak[i],peak_ps:when[i],last_mA:raw[i],
     Q_fC:q,transport_fC:cond[i],displacement_fC:disp[i],gain,readPeak_mA:peakRead[i],
     readPeak_ps:tRead[i],readQ_fC:filtered[i],readLast_mA:monitor[i]};
 }
 circuit.final_mV=voltage*1e3;
 const report={steps:n-1,start_ps:edges[0],end_ps:edges.at(-1),tau_ps:tau,circuit,work_fJ,
   maxExcessH:maxDeltaP,maxExcessN:maxDeltaN,minExcessH:minDeltaP,minExcessN:minDeltaN,maxSurface_mV:highest*1e3,
   finalH:prev.nh-dc.nh,finalN:prev.ne-dc.ne,finalCaptured:prev.occupied-dc.occupied,ports,balance};
 if(random)report.shot=random.report;
 if(fca)report.fca=fca.stats;
 if(t.cycles>1)report.cycles=history;
 if(thermal){
   report.thermal=thermal.stats;
   d.thermalMobility();
 }
 const vt=J.material(p).V;
 const fields=full?d.profile(dc).map((a,i)=>({...a,generated_cm3:(random?random.realized[i]:t.cycles*opt.pairs[i])*1e18,
     dose_J_cm3:random?random.dose[i]:opt.dose[i]*t.cycles,
     peakDn_cm3:(peakState.y[3*i+1]-dc.y[3*i+1])*1e18,
     peakDp_cm3:(peakState.y[3*i+2]-dc.y[3*i+2])*1e18,
     peakPhi_mV:(peakState.y[3*i]-dc.y[3*i])*vt*1e3,
     finalDn_cm3:(prev.y[3*i+1]-dc.y[3*i+1])*1e18,
     finalDp_cm3:(prev.y[3*i+2]-dc.y[3*i+2])*1e18,
     bodyDelta_cm3:(peakHole.y[3*i+2]-dc.y[3*i+2])*1e18,
     finalDf:prev.f[i]-dc.f[i]})):[];
 if(thermal)for(let i=0;i<fields.length;i++)fields[i].peakTemperature_K=thermal.highest[i];
 if(fca)for(let i=0;i<fields.length;i++)fields[i].fca_J_cm3=fca.total[i];
 return {report,rows,fields};
}
module.exports={settings,fraction,timeline,filter,trace};
