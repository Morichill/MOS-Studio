"use strict";
// Paired dark/illuminated ensemble Monte Carlo with a single AC source
// node. The spatial domain is the SOI film. Contacts supply both signs.
const J=require("./junction.js"),I=require("./illumination.js");
const PIC=require("./pic.js"),V=require("./valleys.js"),G=require("./inject.js"),F=require("./flight.js");
const {layout}=require("./multigate.js");
const {vec}=require("./physics.js");
const {Q}=PIC;
const controls={
 seed:2027,dt_fs:2,weight:6,minPhoto:64,capacity:60000,relax_ps:4,end_ps:15,bin_fs:100,
 bin_meV:1,acoustic:1,phonons:1,impurities:1,screen_cm3:1e18,diffuse:.12,holeRate:1,
 resistance_ohm:0,capacitance_fF:0,bandwidth_GHz:20,detail:"trace",fieldMode:"coupled",integrator:"explicit",
 pairs:"none",snapshot_ps:-1,reservoir:"mb",contactDonors_cm3:0,contact_nm:25
};
const bounds={seed:[1,4294967295],dt_fs:[.1,5],weight:[.01,100],minPhoto:[1,50000],
 capacity:[128,500000],relax_ps:[0,200],end_ps:[.1,2000],bin_fs:[.1,10000],
 bin_meV:[.1,5],acoustic:[0,10],phonons:[0,10],impurities:[0,10],screen_cm3:[1e16,1e20],
 diffuse:[0,1],holeRate:[.25,12],resistance_ohm:[0,5000],capacitance_fF:[0,1e5],bandwidth_GHz:[0,10000],
 snapshot_ps:[-1,2000],contactDonors_cm3:[0,2e19],contact_nm:[1,1000]};
function settings(raw={}){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid EMC experiment");
 const {device,light,emc,fingers=1,pitch_um,groups,reverse=false,...rest}=raw;
 if(Object.keys(rest).length)throw Error("Unknown EMC option "+Object.keys(rest)[0]);
 const p=J.settings(device),l=I.settings(light),c=J.checked(emc??{},controls,bounds,
    {detail:["trace","summary","full","mechanisms"],fieldMode:["coupled","dark"],integrator:["explicit","split"],
     pairs:["none","packets","electrons","mobile"],reservoir:["mb","fd"]},"emc");
 if(c.contactDonors_cm3&&(c.contactDonors_cm3<=p.acceptors_cm3||
      c.contact_nm>p.extension_nm||c.contact_nm<2*p.extension_nm/p.access))
   throw Error("Contact requires n-type doping and a length between two access cells and the full extension");
 if(c.pairs!=="none"&&c.minPhoto!==1)throw Error("Equal-weight packets require emc.minPhoto=1");
 if(c.snapshot_ps!==-1&&(c.snapshot_ps<0||c.snapshot_ps>c.end_ps||c.detail!=="full"))
   throw Error("Set detail=full and choose snapshot_ps between zero and end_ps");
 if(c.fieldMode==="dark"&&c.resistance_ohm)throw Error("Prescribed dark field requires a fixed source voltage");
 if(p.stack!=="soi"||p.body!=="floating")throw Error("EMC requires a floating SOI nMOS");
 if(![c.seed,c.minPhoto,c.capacity].every(Number.isInteger)||c.bin_fs<c.dt_fs||
    (c.capacitance_fF>0&&!c.resistance_ohm))throw Error("Invalid EMC bin, seed, capacity, or load");
 const span=.001*(p.gate_nm+2*p.extension_nm),pitch=pitch_um??span;
 if(!Number.isInteger(fingers)||fingers<1||fingers>64||typeof reverse!=="boolean"||
   !Number.isFinite(pitch)||pitch<span-1e-10||pitch>100||fingers>1&&l.shape==="gate")
   throw Error("Invalid EMC array");
 const blocks=layout(l,fingers,pitch,reverse).length,limit=groups??blocks;
 if(!Number.isInteger(limit)||limit<1||limit>blocks||c.capacity*(limit+1)>5e6)
   throw Error("Invalid EMC group count or allocation");
 const start=Math.min(-3*l.fwhm_ps,l.second?l.delay_ps-3*l.second.fwhm_ps:0);
 const last=Math.max(3*l.fwhm_ps,l.second?l.delay_ps+3*l.second.fwhm_ps:0);
 if(c.end_ps<last||c.end_ps-start+c.relax_ps>c.dt_fs*2000||
    (c.end_ps-start)*1000/c.bin_fs>250000)throw Error("EMC window must contain both pulses and fit the time-step budget");
 return {device:p,light:l,emc:c,fingers,groups:limit,pitch_um:pitch,reverse};
}
function groupSources(cfg,grid){
 const {device:p,light:l,groups,pitch_um,reverse,fingers}=cfg;
 const rows=layout(l,fingers,pitch_um,reverse).sort((a,b)=>Math.abs(a.beam.offset_um)-Math.abs(b.beam.offset_um));
 const sources=[];
 for(let i=0;i<groups;i++){
   const slice=rows.slice(Math.floor(i*rows.length/groups),Math.floor((i+1)*rows.length/groups));
   const count=slice.reduce((n,r)=>n+r.count,0);
   let combined;
   for(const r of slice){
     const optical=I.illuminate(p,grid,r.beam);
     if(!combined)combined={clock:optical.clock,report:{...optical.report,born:0},
       density:optical.density.map(()=>vec(grid.k))};
     const factor=r.count/count;
     combined.report.born+=factor*optical.report.born;
     for(let m=0;m<5;m++)for(let a=0;a<grid.k;a++)combined.density[m][a]+=factor*optical.density[m][a];
   }
   sources.push({count,optical:combined,fingers:slice.flatMap(r=>r.indices)});
 }
 return sources;
}
function world(device,cfg,tables,source=[]){
 const bath=G.baths(device,cfg),bank=F.particles(device,cfg,tables),field=device.field;
 const incoming=vec(4),terminal=vec(4),previous=vec(4);
 bath.populate(bank);field.update(bank.deposit());
 let emitted=0,generated=0;
 function step(left,dt,sourceV){
   previous.set(field.terminalQ);incoming.fill(0);
   bath.inject(bank,dt,incoming);
   const right=left+dt;
   while(emitted<source.length&&source[emitted].time<right){
     const e=source[emitted++],span=Math.min(dt,right-e.time);
     bank.add(e.x,e.z,e.electron,e.weight,e.tag,span);
     bank.add(e.x,e.z,e.hole,e.weight,G.hash(e.tag^0x72efa983),span);
     generated+=e.weight;
   }
   const metal=field.update(bank.advance(dt,incoming),sourceV);
   for(let j=0;j<4;j++)terminal[j]=Q*(metal[j]-previous[j]+incoming[j])/dt;
   return terminal;
 }
 return {field,bank,step,fluxes:bath.fluxes,generated:()=>generated};
}
// With fixed particles each Poisson domain is affine in the source
// voltage. Eliminate all capacitors and the resistor by one scalar solve.
function loadStep(instant,old,dt,g,c,internal){
 if(!g)return {voltage:0,delta:0,read:-instant,residual:0};
 const delta=-(instant+g*old)/(g+(c+internal)/dt);
 const voltage=old+delta;
 return {voltage,delta,read:g*voltage,residual:instant+g*voltage+(c+internal)*delta/dt};
}
function snapshot({worlds,dark,device,time}){
 const {g,p}=device,fields=[],spectrum=[];
 const bg=dark.bank.kineticMap();
 for(const r of bg.spectrum)spectrum.push({time_ps:time,group:-1,...r});
 for(const w of worlds){
   const m=w.bank.kineticMap();
   for(const r of m.spectrum)spectrum.push({time_ps:time,group:w.index,...r});
   for(let a=0;a<g.k;a++){
     const i=(a/g.nz)|0,j=a%g.nz;
     const density=1e18/(g.area[a]*p.width_um);
     const factor=Q*1e-15*density;
     fields.push({time_ps:time,group:w.index,x_nm:g.x[i],z_nm:g.z[j],dx_nm:g.dx[i],dz_nm:g.dz[j],
       potential_V:w.field.potential[a],
       delta_V:w.field.potential[a]-dark.field.potential[a],Ex_V_nm:w.field.ex[a],Ez_V_nm:w.field.ez[a],
       electrons:w.bank.n[a],holes:w.bank.h[a],darkElectrons:dark.bank.n[a],darkHoles:dark.bank.h[a],
       n_cm3:w.bank.n[a]*density,p_cm3:w.bank.h[a]*density,
       energyN_eV:m.kineticN[a],energyH_eV:m.kineticH[a],
       excess_J_cm3:factor*(m.kineticN[a]+m.kineticH[a]-bg.kineticN[a]-bg.kineticH[a]),
       jx_A_cm2:1e5*factor*(m.flowH[a]-m.flowN[a]),
       deltaJx_A_cm2:1e5*factor*(m.flowH[a]-m.flowN[a]-bg.flowH[a]+bg.flowN[a])});
   }
 }
 return {fields,spectrum};
}
function simulate(raw,progress=()=>{},finish=null,probe=null){
 const cfg=settings(raw),{device:p,light:l,emc:c,fingers}=cfg;
 const device=PIC.prepare(p,c),{g,dc,nt}=device,tables=V.makeTables(p.temperature_K,c);
 const sources=groupSources(cfg,g),dark=world(device,c,tables);
 const worlds=sources.map(({count,optical,fingers:members},index)=>{
   const pulse=G.pulse(p,g,l,{...c,seed:G.hash(c.seed+index)},optical);
   const child={...device,field:PIC.poisson(p,g,dc,nt)};
   return {...world(child,c,tables,pulse.source),index,count,members,
     pairs:optical.report.born,components:pulse.components};
 });
 const dt=.001*c.dt_fs,pre=Math.ceil(c.relax_ps/dt);
 const first=Math.floor(Math.min(-3*l.fwhm_ps,l.second?l.delay_ps-3*l.second.fwhm_ps:0)/dt);
 const end=Math.ceil(c.end_ps/dt),stride=Math.max(1,Math.round(c.bin_fs/c.dt_fs));
 const conductance=c.resistance_ohm?1000/c.resistance_ohm:0;
 const caps=device.field.capacitance.map(row=>fingers*row[0]);
 const filter=c.bandwidth_GHz?-Math.expm1(-dt*2*Math.PI*c.bandwidth_GHz*.001):1;
 const diagnostic=c.detail==="mechanisms";
 const capture=c.snapshot_ps<0?end:Math.round(c.snapshot_ps/dt);
 let maps={fields:[],spectrum:[]};
 let fluxN=0,fluxH=0,combinedN=0,combinedH=0,returned=0,binReturn=0,metal=0;
 const trace=[],currents=vec(4),sum=vec(4);
 let node=0,read=0,integral=0,measured=0,darkSum=0,dcBefore=0,noiseBefore=0,numBefore=0;
 let maxKCL=0,maxLoad=0,maxNode=0,minRead=Infinity,maxRead=-Infinity,maxTime=0,largest=0;
 let nbin=0,binD=0,binRead=0,binDark=0,binNode=0,ev=0,hh=0,recordPeak=-Infinity;
 const center=(Math.floor(g.nx/2))*g.nz;
 const fraction=Math.max(1,Math.floor((end-first+pre)/50));
 for(let step=first-pre;step<end;step++){
   const left=step*dt,t=(step+1)*dt;
   // Control experiment only. Particles feel the *previous* dark field.
   // Reconstruct electrode charge from the actual mobile populations.
   if(c.fieldMode==="dark")for(const w of worlds){
     w.field.ex.set(dark.field.ex);w.field.ez.set(dark.field.ez);
   }
   const baseline=dark.step(left,dt,0);
   dark.bank.finishStep(dt);
   if(step<first){
     if(step>=first-Math.floor(pre/2)){
       dcBefore+=baseline[1];noiseBefore+=baseline[1]**2;numBefore++;
     }
   }else darkSum+=baseline[1];
   currents.fill(0);
   fluxN=0;fluxH=0;returned=0;
   for(const w of worlds){
     const I=w.step(left,dt,node);
     if(diagnostic){
       const count=w.count*Q/dt;
       // Injection uses common streams. After dark subtraction only
       // the unequal outgoing fluxes at S remain, plus displacement.
       fluxN+=count*(dark.bank.sourceExit[0]-w.bank.sourceExit[0]);
       fluxH+=count*(w.bank.sourceExit[1]-dark.bank.sourceExit[1]);
       returned+=count*w.bank.sourceExit[0];
     }
     for(let j=0;j<4;j++)currents[j]+=w.count*(I[j]-baseline[j]);
     largest=Math.max(largest,w.bank.size());
   }
   if((step-first+pre)%fraction===0)progress((step-first+pre)/(end-first+pre));
   if(diagnostic)binReturn+=filter*(returned-binReturn);
   if(step<first){
     for(const w of worlds)w.bank.finishStep(dt);
     continue;
   }
   const load=loadStep(currents[0],node,dt,conductance,c.capacitance_fF,caps[0]);
   node=load.voltage;
   if(conductance){
     for(const w of worlds)w.field.shiftSource(load.delta,node);
     for(let j=0;j<4;j++)currents[j]+=caps[j]*load.delta/dt;
   }
   for(const w of worlds)w.bank.finishStep(dt,c.fieldMode==="dark"?dark.field:w.field);
   read+=filter*(load.read-read);
   if(diagnostic){
     combinedN+=filter*(fluxN-combinedN);
     combinedH+=filter*(fluxH-combinedH);
     metal+=filter*(-currents[0]-fluxN-fluxH-metal);
   }
   if(!Number.isFinite(read)||Math.abs(node)>5)throw Error("EMC source voltage diverged");
   maxNode=Math.max(maxNode,Math.abs(node));maxLoad=Math.max(maxLoad,Math.abs(load.residual));
   const kcl=currents[0]+currents[1]+currents[2]+currents[3];
   maxKCL=Math.max(maxKCL,Math.abs(kcl));
   integral-=dt*currents[0];measured+=dt*read;
   nbin++;binRead+=read;binDark+=baseline[1]*fingers;binNode+=node;
   for(let j=0;j<4;j++)sum[j]+=currents[j];
   binD+=worlds[0].field.potential[center]-dark.field.potential[center];
   if(probe&&probe.steps.has(step+1))probe.capture({device,dark,worlds,read,integral,measured,cfg,time:t});
   if(c.detail==="full"&&step+1===capture)maps=snapshot({worlds,dark,device,time:t});
   if(nbin===stride||step===end-1){
     let born=0;ev=0;hh=0;
     for(const w of worlds){
       born+=w.count*w.generated();
       for(let a=0;a<g.k;a++){
         ev+=w.count*(w.bank.n[a]-dark.bank.n[a]);
         hh+=w.count*(w.bank.h[a]-dark.bank.h[a]);
       }
     }
     const signal=binRead/nbin;
     const moment=t-.5*dt*nbin;
     if(moment>=first*dt){
       if(signal>maxRead){maxRead=signal;maxTime=moment}
       minRead=Math.min(minRead,signal);
       recordPeak=Math.max(recordPeak,sum[1]/nbin);
     }
     if(c.detail!=="summary")trace.push({time_ps:moment,end_ps:t,step_ps:dt*nbin,
       pairs:born,deltaN:ev,deltaH:hh,deltaS_mA:sum[0]/nbin,deltaD_mA:sum[1]/nbin,
       deltaG_mA:sum[2]/nbin,deltaB_mA:sum[3]/nbin,darkD_mA:binDark/nbin,
       source_mV:1e3*binNode/nbin,body_mV:1e3*binD/nbin,read_mA:signal,
       source_fC:integral,read_fC:measured});
     if(diagnostic)Object.assign(trace.at(-1),{endRead_mA:read,electron_mA:combinedN,hole_mA:combinedH,
       displacement_mA:metal,external_mA:read-combinedN-combinedH-metal,return_mA:binReturn,
       limit_mA:dark.fluxes[0]*fingers*Q});
     binRead=0;binNode=0;binD=0;binDark=0;nbin=0;sum.fill(0);
   }
 }
 progress(1);
 const background=dark.bank.summary();
 const blocks=worlds.map(w=>({group:w.index,fingers:w.members,expected:w.pairs,generated:w.generated(),
   components:w.components,...w.bank.summary()}));
 const ledgers=[background,...blocks],pairs=blocks.reduce((s,b)=>s+b.fingers.length*b.generated,0);
 const dcD=darkSum*fingers/(end-first);
 const flags=["CLASSICAL_MB","FIXED_TRAP_CHARGE","FAST_WINDOW","MODEL_GEOMETRY"];
 if(c.reservoir==="fd")flags.push("FD_INJECTION_ONLY");
 if(c.contactDonors_cm3)flags.push("CONTACT_PROFILE");
 if(c.fieldMode==="dark")flags.push("PRESCRIBED_DARK_FIELD");
 if(c.pairs==="electrons"||c.pairs==="mobile")flags.push("BINARY_SCATTERING");
 if(ledgers.some(v=>v.pairError_eV>1e-9||v.omittedWeight>.01*v.mobileWeight))flags.push("CHECK_BINARY");
 if(cfg.groups<layout(l,fingers,cfg.pitch_um,cfg.reverse).length)flags.push("GROUPED_FINGERS");
 if(ledgers.some(v=>v.upperTable))flags.push("ENERGY_TABLE_EXCEEDED");
 if(maxKCL>1e-6||maxLoad>1e-8)flags.push("CHECK_KCL");
 if(Math.abs(trace.at(-1)?.read_mA??read)>.02*Math.abs(maxRead))flags.push("TAIL_OPEN");
 const summary={pairs,steps:end-first,pre,dt_fs:c.dt_fs,bin_ps:dt*stride,seed:c.seed,weight:c.weight,
   groups:worlds.length,fingers,peak_mA:maxRead,peak_ps:maxTime,min_mA:minRead,drainPeak_mA:recordPeak,
   dc_mA:dcD,dd_mA:dc.current[1]*fingers,pre_mA:numBefore?dcBefore*fingers/numBefore:null,
   preRms_mA:numBefore?fingers*Math.sqrt(Math.max(0,noiseBefore/numBefore-(dcBefore/numBefore)**2)):null,
   source_fC:integral,read_fC:measured,deltaN:ev,deltaH:hh,kcl_mA:maxKCL,load_mA:maxLoad,
   node_mV:maxNode*1e3,device_fF:caps[0],maxParticles:largest,
   errorParticles:Math.max(...ledgers.flatMap(v=>[Math.abs(v.residualN),Math.abs(v.residualH)])),
   errorKinetic_eV:Math.max(...ledgers.map(v=>Math.abs(v.residual_eV))),
   maxFlight_nm:Math.max(...ledgers.map(v=>v.maxFlight_nm)),flags};
 if(c.reservoir==="fd"||c.contactDonors_cm3){
   summary.incomingElectron_mA=dark.fluxes[0]*fingers*Q;
   summary.incomingHole_mA=dark.fluxes[1]*fingers*Q;
 }
 const result={config:cfg,summary,trace,blocks,background,...maps};
 if(finish)result.continuation=finish({device,dark,worlds,read,integral,measured,cfg,time:end*dt});
 return result;
}
module.exports={controls,settings,groupSources,loadStep,world,snapshot,simulate};
