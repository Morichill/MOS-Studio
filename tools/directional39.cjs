"use strict";
// Directional convergence of the split integrator. Only post-processing:
// the solver version and old checkpoints remain intact.
const A=require("node:assert/strict"),fs=require("node:fs"),path=require("node:path");
const {get,mean,stats}=require("./stat38.cjs");
const {compare}=require("./estimate39.cjs");
const {checks,window}=require("./paper39.cjs");
const {seeds}=require("./cases38.cjs");
const P=require("../src/pic.js"),{csv}=require("../src/experiment.js");
const dir=path.join(__dirname,"../data/directional");
const prefixes={base:"k_s1",length:"u_length",depth:"u_depth",both:"x_spatial"};
const contrasts=[["length","base"],["depth","base"],["both","depth"],["both","length"]];
const fields=["peak_mA","charge_fC","source_fC","dark_mA","holes"];

// Integral of (1+tanh((x-b)/a))/2. Keep log cosh stable even at
// sharp junctions. x is distance from the middle of the gate.
function integral(lo,hi,b,a){
 const logcosh=x=>Math.abs(x)+Math.log1p(Math.exp(-2*Math.abs(x)))-Math.LN2;
 return .5*((hi-lo)+a*(logcosh((hi-b)/a)-logcosh((lo-b)/a)));
}
// Independent stationary drift-diffusion control. All mobile densities
// are resolved again from scratch. No revised donor profile is used in
// the archived kinetic runs.
function equilibrium(cfg,average=false){
 const p=cfg.device,g=P.grid(p,cfg.emc),a=p.gradient_nm;
 let total=0,under=0;
 for(let i=0;i<g.nx;i++)for(let j=0;j<g.nz;j++){
    const k=i*g.nz+j;
    if(average){
      // Integrate the symmetric lateral factor separately on both
      // sides of x=0, including the middle cell on the odd mesh.
      const primitive=x=>Math.sign(x)*integral(0,Math.abs(x),g.L,a);
      const fx=(primitive(g.X[i+1])-primitive(g.X[i]))/g.dx[i];
      const fz=integral(-g.Z[j+1],-g.Z[j],-p.junction_nm,a)/g.dz[j];
      const nd=p.donors_cm3*fx*fz;
      g.dop[k]=(nd-p.acceptors_cm3)*1e-18;
      g.ions[k]=(nd+p.acceptors_cm3)*1e-18;
    }
    const donors=(g.dop[k]+p.acceptors_cm3*1e-18)*p.width_um*cfg.fingers*g.area[k];
    total+=donors;
    if(Math.abs(g.x[i])<g.L)under+=donors;
 }
 const result=require("../src/drift.js").make(p,g).dc();
 A.ok(Math.abs(result.kcl_mA)<1e-6);
 return {total,under,current:result.current[1]*cfg.fingers,holes:result.nh*cfg.fingers};
}
function inventory(kind,cfg){
 const p=cfg.device,g=P.grid(p,cfg.emc);
 A.ok(!cfg.emc.contactDonors_cm3&&p.gradient_nm>0&&p.junction_nm<p.film_nm);
 const scale=p.width_um*cfg.fingers;
 const slice=top=>2*integral(0,top,g.L,p.gradient_nm);
 const depth=integral(0,p.film_nm,p.film_nm-p.junction_nm,p.gradient_nm);
 // One nm² times one µm at 10^18 cm⁻³ contains one carrier.
 const ideal=top=>p.donors_cm3*1e-18*slice(top)*depth*scale;
 let total=0,under=0;
 for(let i=0;i<g.nx;i++)for(let j=0;j<g.nz;j++){
   const k=i*g.nz+j,atoms=(g.dop[k]+p.acceptors_cm3*1e-18)*g.area[k]*scale;
   total+=atoms;
   if(Math.abs(g.x[i])<g.L)under+=atoms;
 }
 const ordinary=equilibrium(cfg),averaged=equilibrium(cfg,true);
 A.ok(Math.abs(averaged.total-ideal(g.r))<1e-6&&Math.abs(averaged.under-ideal(g.L))<1e-6);
 return {kind,midDC_mA:ordinary.current,volumeDC_mA:averaged.current,
    dcPct:100*(averaged.current/ordinary.current-1),midH:ordinary.holes,volumeH:averaged.holes,
    nx:g.nx,nz:g.nz,access_nm:g.ax,gate_nm:g.gx,front_nm:g.az,rear_nm:g.bz,
    total,exact:ideal(g.r),totalPct:100*(total/ideal(g.r)-1),
    under,underExact:ideal(g.L),underPct:100*(under/ideal(g.L)-1)};
}
function evaluate(rows){
 const intervals=contrasts.flatMap(([k,b])=>compare(rows,k,b,4));
 const summary=fields.map(metric=>{
   const dx=[],dz=[],joint=[],interaction=[];
   for(let index=0;index<4;index++){
     const y=k=>rows.find(r=>r.kind===k&&r.index===index)[metric];
     const a=y("base"),b=y("length"),c=y("depth"),d=y("both");
     dx.push(.5*((b-a)+(d-c)));
     dz.push(.5*((c-a)+(d-b)));
     joint.push(d-a);
     interaction.push(d-c-b+a);
   }
   const x=stats(dx),z=stats(dz),net=stats(joint),mix=stats(interaction);
   return {metric,n:4,x:x.avg,xHalf:x.half,z:z.avg,zHalf:z.half,
     net:net.avg,netHalf:net.half,interaction:mix.avg,interactionHalf:mix.half};
 });
 return {intervals,summary};
}
function generate(){
 const members=[],grids=[],evolution=[];
 for(const [kind,prefix] of Object.entries(prefixes)){
   const curves=[];
   for(let index=0;index<4;index++){
     const name=prefix+"_v1_s"+index,d=get(name),{emc:c,device:p}=d.config;
     A.equal(c.integrator,"split");A.equal(c.dt_fs,1);A.equal(c.weight,6);
     A.equal(p.gate_V,1);A.equal(p.drain_V,.6);A.equal(c.seed,seeds[index]);
     if(!index)grids.push(inventory(kind,d.config));
     const values=window(d);
     members.push({kind,index,name,seed:c.seed,nx:p.nx+2*p.access,nz:p.nz,
        pairs:d.summary.pairs,dd_mA:d.summary.dd_mA,...values,...checks(d)});
     curves.push(d.trace.slice(0,81));
   }
   for(let i=0;i<81;i++){
     const r=curves.map(t=>t[i]);
     const out={kind,end_ps:r[0].end_ps};
     for(const key of ["pairs","deltaH","deltaN","read_mA","read_fC","body_mV"]){
        out[key]=mean(r.map(v=>v[key]));
     }
     evolution.push(out);
   }
 }
 const {intervals,summary}=evaluate(members);
 const result={members,grids,evolution,intervals,summary};
 fs.mkdirSync(dir,{recursive:true});
 for(const [key,rows] of Object.entries(result)){
   for(const r of rows)for(const v of Object.values(r)){
     A.ok(Number.isFinite(v)||typeof v==="string","Invalid row in "+key);
   }
   fs.writeFileSync(path.join(dir,key+".csv"),csv(rows)+"\r\n");
 }
 return result;
}
if(require.main===module){
 const t=generate();
 for(const r of t.summary)console.log(r.metric,...[r.x,r.xHalf,r.z,r.zHalf,r.net].map(x=>x.toFixed(5)));
 for(const r of t.grids)console.log(r.kind,"donors %",r.totalPct,r.underPct);
}
module.exports={generate,evaluate,integral,inventory,equilibrium};
