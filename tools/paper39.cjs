"use strict";
// Study 2.19. Raw simulations are separate from post-processing so a
// missing or incompatible checkpoint cannot silently change a cohort.
const A=require("node:assert/strict");
const read=require("./study-table.cjs"),{publish}=require("./publish39.cjs");
const {teng,sets,seeds}=require("./cases38.cjs");
const {get,mean,stats,combined}=require("./stat38.cjs");
const {limits,compare}=require("./estimate39.cjs");
const {inspect}=require("../src/contacts.js");

const paths={reference:"t_rf10d6",step1:"c_step1_v1",fine:"c_fine_v1",joint:"c_joint_v1",
             s2:"k_s2_v1",s1:"k_s1_v1"};
function checks(d){
 const s=d.summary,log=[d.background,...d.blocks];
 const upper=log.reduce((t,v)=>t+v.upperTable,0);
 A.equal(upper,0);
 A.ok(s.kcl_mA<1e-6&&s.errorKinetic_eV<1e-3&&s.errorParticles<1e-3);
 return {flights:log.reduce((t,v)=>t+v.flights,0),kcl_mA:s.kcl_mA,particles:s.errorParticles,
   kinetic_eV:s.errorKinetic_eV,maxFlight_nm:s.maxFlight_nm,upper};
}
function window(d){
 // The common 19.8 ps endpoint is the last full bin shared by the
 // 20 ps and 45 ps histories. Never interpolate different final bins.
 const t=d.trace.filter(row=>row.end_ps<19.8+1e-9),last=t.at(-1);
 A.equal(t.length,81);
 for(let i=0;i<t.length;i++){
    A.ok(Math.abs(t[i].end_ps-(.25*(i+1)-.45))<1e-9);
    A.ok(Math.abs(t[i].step_ps-.25)<1e-9);
 }
 const peak=t.reduce((a,b)=>a.read_mA>=b.read_mA?a:b);
 return {end_ps:19.8,peak_mA:peak.read_mA,peak_ps:peak.time_ps,charge_fC:last.read_fC,source_fC:last.source_fC,
   dark_mA:mean(t.map(r=>r.darkD_mA)),holes:last.deltaH};
}
function member(kind,index,name){
 const d=get(name),{emc:c,device:p}=d.config;
 A.equal(c.seed,seeds[index]);
 A.equal(p.gate_V,1);A.equal(p.drain_V,.6);
 return {kind,index,name,seed:c.seed,integrator:c.integrator,nx:p.nx+2*p.access,nz:p.nz,
    dt_fs:c.dt_fs,weight:c.weight,groups:d.config.groups,...window(d),...checks(d)};
}
function splitMesh(){
 const newRows=sets.splitMesh.map((name,i)=>member("splitMesh",i,name));
 const controls=["s1","s2","joint"].flatMap(kind=>[0,1,2,3].map(i=>member(kind,i,paths[kind]+"_s"+i)));
 const rows=[...controls,...newRows];
 const summary=["s1","s2","joint"].flatMap(k=>compare(rows,"splitMesh",k,4));
 publish("jointMembers",newRows,4);
 publish("joint",summary,15);
 return summary;
}
// Cross the mesh and particle weight at constant step, integrator and bias.
// Each seed occurs in all four cells of the design. Reconstruct the
// additive interaction in physical units, before any normalization.
function factorial(rows){
 const comparisons=[["spatial","s1"],["weight","s1"],["splitMesh","weight"],["splitMesh","spatial"]];
 const contrasts=comparisons.flatMap(([k,b])=>compare(rows,k,b,4));
 function cell(kind,i,key){
   const group=rows.filter(v=>v.kind===kind&&v.index===i);
   A.equal(group.length,1);
   return group[0][key];
 }
 const interaction=contrasts.slice(0,5).map(({metric})=>{
   const dx=[],dw=[],both=[],cross=[];
   for(let i=0;i<4;i++){
     const v=k=>cell(k,i,metric);
     const base=v("s1"),space=v("spatial"),weight=v("weight"),joint=v("splitMesh");
     dx.push(.5*((space-base)+(joint-weight)));
     dw.push(.5*((weight-base)+(joint-space)));
     both.push(joint-base);
     cross.push(joint-space-weight+base);
   }
   const x=stats(dx),w=stats(dw),net=stats(both),mix=stats(cross);
   return {metric,n:4,mesh:x.avg,meshHalf:x.half,weight:w.avg,weightHalf:w.half,
     net:net.avg,netHalf:net.half,interaction:mix.avg,interactionHalf:mix.half};
 });
 return {contrasts,interaction};
}
function splitAxes(){
 const rows=sets.splitAxes.map((name,i)=>member(i%2?"weight":"spatial",Math.floor(i/2),name));
 const old=sets.splitMesh.flatMap((name,i)=>[member("splitMesh",i,name),member("s1",i,paths.s1+"_s"+i)]);
 const result=factorial(old.concat(rows));
 publish("axesMembers",rows,8);
 publish("axes",result.contrasts,20);
 publish("interaction",result.interaction,5);
 return result;
}
function precision(){
 const data=[];
 for(const [kind,path] of Object.entries(paths)){
   for(let index=0;index<12;index++){
     const name=(index<4?path:"j_"+kind)+"_s"+index;
     data.push(member(kind,index,name));
   }
 }
 const result=limits(data);
 publish("members",data,72);
 publish("precision",result,90);
 return result;
}

function contacts(){
 const rows=[],members=[],ratios=[];
 const goals=read("teng38",24);
 for(const kind of ["direct","tip","nplus"])for(const gate_V of [0,1]){
   const batch=[];
   for(const drain_V of [.1,.6,1]){
     const id=(kind==="tip"?"z_":"m_")+kind+"_v"+gate_V+"d"+drain_V*10+"_s";
     const runs=[0,1].map(i=>get(id+i));
     const config=runs[0].config,trace=combined(runs);
     const best=key=>trace.reduce((p,r)=>r[key]>p[key]?r:p);
     const peak=best("read_mA"),instant=best("endRead_mA");
     const ref=goals.find(v=>v.gate_V===gate_V&&v.drain_V===drain_V);
     const probe=inspect(config).summary;
     A.ok(Math.abs(probe.Sn_incoming_mA-instant.limit_mA)<1e-10);
     for(const [index,d] of runs.entries()){
       const v=d.summary;
       A.equal(v.seed,seeds[index]);
       A.equal(d.config.emc.integrator,"explicit");A.equal(d.config.emc.end_ps,25);
       A.equal(d.config.emc.reservoir,"mb");A.equal(d.config.emc.dt_fs,2);
       members.push({kind,gate_V,drain_V,index,name:id+index,seed:v.seed,
         peak_mA:v.peak_mA,dc_mA:v.dc_mA,read_fC:v.read_fC,...checks(d)});
     }
     const dc_mA=mean(runs.map(r=>r.summary.dc_mA)),sd=stats(runs.map(r=>r.summary.peak_mA)).sd;
     const point={kind,gate_V,drain_V,n:2,donors_cm3:config.device.donors_cm3,
       outer_cm3:probe.contactDonors_cm3,outer_nm:probe.contact_nm,
       peak_mA:peak.read_mA,peak_ps:peak.time_ps,peakSD_mA:sd,observed_mA:ref.observed_mA,
       errPct:100*(peak.read_mA/ref.observed_mA-1),pairs:runs[0].summary.pairs,
       read_fC:trace.at(-1).read_fC,dc_mA,limit_mA:instant.limit_mA,margin_mA:instant.limit_mA-dc_mA,
       at_ps:instant.end_ps,endRead_mA:instant.endRead_mA,electron_mA:instant.electron_mA,
       hole_mA:instant.hole_mA,displacement_mA:instant.displacement_mA,external_mA:instant.external_mA};
     batch.push(point);rows.push(point);
   }
   const [low,mid,high]=batch;
   const calc=high.peak_mA/mid.peak_mA,lab=high.observed_mA/mid.observed_mA;
   ratios.push({kind,gate_V,model:calc,lab,error:100*(calc/lab-1),modelSlope:(high.peak_mA-mid.peak_mA)/.4,
     measuredSlope:(high.observed_mA-mid.observed_mA)/.4,
     lowPeakRatio:low.peak_mA/mid.peak_mA,lowLabRatio:low.observed_mA/mid.observed_mA});
 }
 publish("contacts",rows,18);
 publish("incidence",members,36);
 publish("slopes",ratios,6);
 return rows;
}
function supply(){
 const summary=[],layers=[];
 for(const temperature_K of [250,300,350,400,450])for(const density of [1,2,3,4,6,9,12,16,20]){
   const cfg=teng(1,.6,0,{device:{temperature_K},emc:{contactDonors_cm3:density*1e18,contact_nm:25}});
   const {summary:s,rows}=inspect(cfg);
   const electrons=rows.filter(v=>v.port==="S"&&v.carrier==="n");
   const holes=rows.filter(v=>v.port==="S"&&v.carrier==="p");
   const common={temperature_K,donors_cm3:density*1e18};
   summary.push({...common,mb_mA:s.Sn_mb_mA,fd_mA:s.Sn_fd_mA,deltaPct:s.Sn_deltaPct,
       eta:electrons[0].eta,edgeOccupation:electrons[0].edgeOccupation,
       mb_nm_ps:electrons[0].mb_nm_ps,fd_nm_ps:electrons[0].fd_nm_ps,
       holeMB_mA:s.Sp_mb_mA,holeFD_mA:s.Sp_fd_mA,darkHoleDensity:holes[0].density_cm3});
   if(temperature_K===300)for(const v of rows)layers.push({...common,...v});
 }
 publish("supply",summary,45);publish("faces",layers,216);
 return summary;
}
const tasks={precision,splitMesh,splitAxes,contacts,supply,tail:require("./tail39.cjs").generate};
if(require.main===module){
 const names=process.argv.slice(2);
 for(const key of names.length?names:Object.keys(tasks)){
   if(!Object.hasOwn(tasks,key))throw Error("Unknown study "+key);
   tasks[key]();console.log("Verified and published",key);
 }
}
module.exports={factorial,precision,splitMesh,splitAxes,contacts,supply,checks,window};
