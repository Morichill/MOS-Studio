"use strict";
const L=require("../src/physics.js"),S=globalThis.SiFront;
const limits={energy:.02,rise:.05,location:1,balance:1e-6,phase:.4,iteration:1e-6,edge:.02};
const pairs=[
 ["short","middle"],["middle","base"],["base","long"],["base","wider"],["base","z"],["base","r"],
 ["base","t"],["base","joint"],["impact","impactFine"],["echoPilot","echo"],["echo","echoZ"],
 ["echo","echoR"],["echo","echoT"],["echo","echoJoint"],["echo","echoFlight"],["echo","echoLong"],
 ["closed","closedZ"],["closed","closedR"],["closed","closedT"],["closed","closedLong"],["closed","closedJoint"],
 ["closed","closedMid"],["closedMid","closedJoint"],["closedFig4","closedFig4Mid"]
];
const keys=["A","B","fs","ps","delay","impact","mode","wide","vector","bidirectional","selfConsistent","tail"];
// Compare piecewise-constant profiles on the exact intersections of cells.
// No peak registration, smoothing or extrapolation outside the common window.
function norm(a,b,key,bg=0){
 let l1=0,l2=0,linf=0,w1=0,w2=0,wmax=0,i=0,j=0,length=0,zWorst=0;
 while(i<a.length&&j<b.length){
   const x=a[i],y=b[j],ax=x.z_um+.5*x.dz_um,by=y.z_um+.5*y.dz_um;
   const hi=Math.min(ax,by),lo=Math.max(ax-x.dz_um,by-y.dz_um);
   const h=hi-lo,d=Math.abs(x[key]-y[key]),ref=Math.abs(y[key]-bg);
   if(h>1e-10){
     l1+=h*d;l2+=h*d*d;w1+=h*ref;w2+=h*ref*ref;
     if(d>linf){linf=d;zWorst=(hi+lo)/2}
     wmax=Math.max(wmax,ref);length+=h;
   }
   if(ax<=by+1e-10)i++;
   if(by<=ax+1e-10)j++;
 }
 if(!(length>0&&w1>0&&Number.isFinite(l2+w2)))throw Error("Invalid profile pair");
 return {length_um:length,L1:l1/w1,L2:Math.sqrt(l2/w2),Linf:linf/wmax,zWorst_um:zWorst};
}
function norms(coarse,fine,a,b){
 return ["T_K","onAxis_K","dose_J_cm3"].map(key=>{
   const bg=key.endsWith("_K")?300:0;
   return {coarse,fine,key,...norm(a,b,key,bg),...linearError(a,b,key,bg)};
 });
}
// The difference between linear interpolants is piecewise linear too.
// Its absolute maximum is attained at one of their combined knots.
function linearError(a,b,key,bg=0){
 let max=-1,ref=0,at=0;
 function check(points,other){
   let j=0;
   for(const p of points){
     const z=p.z_um;
     if(z<other[0].z_um||z>other.at(-1).z_um)continue;
     while(other[j+1].z_um<z)j++;
     const x=other[j],y=other[j+1],f=(z-x.z_um)/(y.z_um-x.z_um);
     const value=x[key]+f*(y[key]-x[key]);
     ref=Math.max(ref,Math.abs((points===b?p[key]:value)-bg));
     const d=Math.abs(p[key]-value);
     if(d>max){max=d;at=z}
   }
 }
 if(a.length<2||b.length<2)throw Error("Need two cell centres for interpolation");
 check(a,b);check(b,a);
 if(!(max>=0&&ref>0))throw Error("No common profile");
 return {linearInf:max/ref,zLinearWorst_um:at};
}
function compare(a,b){
 if(!a||!b||keys.some(k=>a[k]!==b[k]))throw Error("Incompatible model or input");
 const energy=Math.abs(a.absorbed_nJ/b.absorbed_nJ-1);
 const rise=Math.abs((a.Tmax_K-300)/(b.Tmax_K-300)-1);
 const peak_um=Math.abs(a.zT_um-b.zT_um),center_um=Math.abs(a.center_um-b.center_um);
 const median_um=Math.abs(a.median_um-b.median_um);
 const location=Math.max(peak_um,center_um,median_um);
 const pass=energy<=limits.energy&&rise<=limits.rise&&location<=limits.location&&
   Math.max(a.balance,b.balance)<limits.balance;
 const finePass=pass&&b.residual<=limits.iteration&&b.edgeRatio<=limits.edge&&b.phase<=limits.phase;
 return {coarse:a.name,fine:b.name,energy,rise,peak_um,center_um,median_um,pass:+pass,finePass:+finePass};
}
// Observation model. Do not equate an image threshold with the melt enthalpy.
function record({B=700,ps=10,fs=200,mix=0,bare=625,seed=345,shift=0}={}){
 if(![B,ps,fs,mix,bare,seed,shift].every(Number.isFinite)||B<0||ps<=0||fs<=0||
    mix<0||mix>1||bare<seed||seed<=0)throw Error("Invalid observation parameters");
 const p={...L.preset("wangPupil"),energyB:B,width:fs*.001,widthB:ps,
   thSeed:seed,thBare:bare,siteMix:mix};
 const evaluate=(delay,energy)=>{
   const v=S.split({...p,energyB:energy},delay+shift);
   return {delay_ps:delay,B_nJ:energy,ps,mix,shift,seeded:v.seeded,
     scoreBare:v.bare,scoreSeed:v.front,score:v.score,record:+!v.below};
 };
 const scan=Array.from({length:11},(_,i)=>evaluate(-10+2*i,B));
 const positive=evaluate(20,400);
 const zeros=scan.filter(v=>!v.record).map(v=>v.delay_ps);
 const window=S.windowOf(p);
 return {positive,scan,zeros,window:window&&[window.lo-shift,window.hi-shift],
   crosses:Boolean(positive.record)&&zeros.join(",")==="-4,-2",
   text:Boolean(positive.record)&&zeros.join(",")==="0,2,4"};
}
function records(){
 return [10,11].flatMap(ps=>[0,.1,.25,.5].flatMap(mix=>{
   const r=record({ps,mix});
   return [r.positive,...r.scan];
 }));
}
module.exports={limits,pairs,compare,norm,norms,linearError,record,records};
