"use strict";
// Reconstruct published contrasts and test simple explanations independently
// of the IGBT solver. No observed ratio is passed to the transport model.
const fs=require("node:fs"),path=require("node:path");
const read=require("./study-table.cjs");
const {csv}=require("../src/experiment.js");
const q=1.602176634e-19;
const axes={
 // observable, lower tick y/value, upper tick y/value, log ordinate
 sosHall:["muHallN",967,0,107,800],sf:["sf",687,0,246,15e7],ep:["ep",1509,0,916,1e9],
 mos:["muFE",641,100,274,1000,true],siPHall:["muHallN",750,0,122,100],
 siPN:["nActive",1618,5e19,1084,8.5e20],cv:["nCV",612,5e13,182,7e13,true]
};

function positive(x){
 if(!(Number.isFinite(x)&&x>0))throw RangeError("Expected a finite positive measurement");
 return x;
}
function coordinate(scale,y){
 if(!Object.hasOwn(axes,scale)||!Number.isFinite(y))throw Error("Invalid graph coordinate");
 const [,y0,a,y1,b,log]=axes[scale],t=(y-y0)/(y1-y0);
 return log?a*(b/a)**t:a+t*(b-a);
}
function decode(row,px){
 const {caseId,observable,point,unit,relation,evidence,depth_um,scale,y0_px,y1_px,DOI,locator}=row;
 if(!caseId||!observable||!point||!unit||!row.reference||!row.treatment||!locator||
    !/^10\.\d{4,5}\//.test(DOI)||!["point","at_least"].includes(relation)||
    (relation==="at_least"&&observable!=="extent"))throw Error("Invalid citation or comparison");
 if(observable==="nCV")positive(depth_um);
 else if(depth_um!==null)throw Error("Sample thickness and exposure depth are not observation depths");
 if(evidence==="digitized"){
   if(axes[scale]?.[0]!==observable)throw Error("Graph axis does not match the observable");
 }else if(scale!==null||y0_px!==null||y1_px!==null)throw Error("Coordinates without a graph");
 function value(x,y){
   positive(x);
   if(y===null&&!scale)return {v:x,lo:x,hi:x};
   const v=positive(coordinate(scale,y));
   if(+v.toPrecision(4)!==x)throw Error("Check the digitized value for "+caseId);
   return {v,lo:positive(coordinate(scale,y+px)),hi:positive(coordinate(scale,y-px))};
 }
 const a=value(row.control,y0_px),b=value(row.processed,y1_px);
 return {...row,a,b,ratio:{v:b.v/a.v,lo:b.lo/a.hi,hi:b.hi/a.lo}};
}

// Independent readout perturbations make these envelopes conservative when
// the same baseline marker occurs several times. They are not error bars.
function drop({a,b}){
 return {v:1-b.v/a.v,lo:1-b.hi/a.lo,hi:1-b.lo/a.hi};
}
function inverseDrop({a,b}){return drop({a:b,b:a});}
function divided(A,B){
 const x=[A.lo/positive(B.lo),A.lo/positive(B.hi),A.hi/B.lo,A.hi/B.hi];
 return {v:A.v/B.v,lo:Math.min(...x),hi:Math.max(...x)};
}
function sosCheck(rows,get,put){
 // Calibrate on 2 exposures at 1.5 J/cm2. Unknown nonnegative fractions
 // of the initial inverse mobility multiply the two measured defect counts.
 const anchor="sos15p2",d0=inverseDrop(get(anchor,"muHallN"));
 const channels=["sf","ep"].map(obs=>[obs,drop(get(anchor,obs))]);
 const weights=channels.map(([,a])=>divided(d0,a));
 const lo=Math.min(...weights.map(w=>w.lo)),hi=Math.max(...weights.map(w=>w.hi));
 if(!(0<lo&&hi<1))throw Error("Anchor does not bound two feasible scattering fractions");
 put(get(anchor,"muHallN"),"initialFraction","fraction",null,lo,hi);
 for(const r of rows.filter(r=>r.scale==="sosHall")){
   if(r.caseId===anchor||r.caseId==="sos15p4")continue; // No defect counts for 4 pulses.
   // At fixed anchor, every possible prediction is a convex combination
   // of the pure stacking-fault and pure etch-pit limits.
   const ends=channels.map(([obs,base])=>{
     const x=divided(drop(get(r.caseId,obs)),base);
     return [d0.lo*x.lo,d0.lo*x.hi,d0.hi*x.lo,d0.hi*x.hi];
   }).flat();
   const min=Math.min(...ends),max=Math.max(...ends),obs=inverseDrop(r);
   put(r,"predictedInverseDrop","fraction",null,min,max);
   // Signed distance to the admissible set. Zero just means no exclusion.
   put(r,"inverseGap","fraction",Math.max(0,obs.lo-max)+Math.min(0,obs.hi-min));
 }
}

function resistance(profiles){
 // Ratio of unipolar specific resistances at fixed mobility for the same
 // depth interval. Assumes complete ionization and n = nCV everywhere.
 function integral(side,key){
   let sum=0;
   for(let i=1;i<profiles.length;i++){
     const a=profiles[i-1],b=profiles[i],dz=positive(b.depth_um-a.depth_um);
     sum+=dz*(1/positive(a[side][key])+1/positive(b[side][key]))/2;
   }
   return positive(sum);
 }
 return {v:integral("b","v")/integral("a","v"),lo:integral("b","hi")/integral("a","lo"),
         hi:integral("b","lo")/integral("a","hi")};
}
// Hypothetical initially shallow H sheet, not a reconstruction of the plasma
// treatment. With no drift and reaction, diffusion variance adds over steps.
// A reflecting half-line gives two Gaussian tails bounded by Mills' inequality.
function hydrogenReach(temperatures,seconds=900,distance_um=7.8){
 const {rates}=require("../src/anneal41.js");
 positive(seconds);positive(distance_um);
 const sumD=temperatures.reduce((sum,T)=>sum+positive(rates(positive(T),"VO").DH),0);
 const rms_um=positive(1e4*Math.sqrt(2*positive(sumD)*seconds));
 const z=positive(distance_um/rms_um);
 return {rms_um,diffusivityFactor:z*z,
   log10FractionUpper:Math.min(0,(Math.log(Math.sqrt(2/Math.PI)/z)-z*z/2)/Math.LN10)};
}
function depthCheck(rows,put){
 const prof=rows.filter(r=>r.observable==="nCV").sort((a,b)=>a.depth_um-b.depth_um);
 if(prof.length!==11||prof.some((r,i)=>r.depth_um!==4+i/2||r.scale!=="cv"))
   throw Error("Incomplete C-V depth profile");
 const reach=hydrogenReach([325,350,375,383]);
 const test={caseId:"counterfactualH",observable:"mobileH",point:"main"};
 put(test,"rms","um",reach.rms_um);
 put(test,"factorToOneRms","ratio",reach.diffusivityFactor);
 put(test,"log10FractionUpper","log10_fraction",reach.log10FractionUpper);
 for(const start of [4,6]){
   const window=prof.filter(r=>r.depth_um>=start);
   for(const stride of [1,2]){
     const r=resistance(window.filter((_,i)=>!(i%stride)));
     const id={caseId:"cv"+start+"to9",observable:"nCV",point:"main"};
     put(id,"resistanceRatioStep"+stride/2+"um","ratio",r.v,r.lo,r.hi);
   }
 }
}

// Explicit non-uniqueness example. Both layers have constant Hall mobilities
// u and v, equal Hall factors h, and same-sign carriers. Only the sheets vary.
function twoLayers(mu,R,u=25,v=70,h=.9){
 positive(mu);positive(R);positive(u);positive(v);positive(h);
 if(!(u<v&&u<=mu&&mu<=v))throw RangeError("Hall mobility is outside the two-layer bracket");
 const fast=(mu-u)/(v-u);
 return {slow_cm2:h*(1-fast)/(q*u*R),fast_cm2:h*fast/(q*v*R)};
}
function controls(get,put){
 const m=get("epi","muHallN"),n=get("epi","nActive");
 const rho=k=>1e3/(q*m[k].v*n[k].v);
 put(m,"rho0","mohm_cm",rho("a"));
 put(m,"rho1","mohm_cm",rho("b"));
 put(m,"conductivityRatio","ratio",rho("a")/rho("b"));
 for(const id of ["earles4","earles5","earles6"]){
   const hall=get(id,"muHallP"),rs=get(id,"Rs");
   for(const [key,suffix] of [["a","0"],["b","1"]]){
     const mu=hall[key].v,R=rs[key].v,{slow_cm2,fast_cm2}=twoLayers(mu,R);
     put(hall,"apparentSheet"+suffix,"cm-2",1/(q*mu*R));
     put(hall,"twoLayersSlow"+suffix,"cm-2",slow_cm2);
     put(hall,"twoLayersFast"+suffix,"cm-2",fast_cm2);
   }
 }
 const fz=get("fz","muHallN"),g=fz.ratio.v;
 put(fz,"effectiveMediumFraction","fraction",(g-1)/(6*g+3));
 const L=get("song","Leff");
 put(L,"DtauRatio","ratio",L.ratio.v**2);
 const cell=obs=>get("song",obs);
 for(const [key,suffix] of [["a","0"],["b","1"]]){
   const eff=cell("Voc")[key].v*cell("Jsc")[key].v*cell("FF")[key].v;
   put(cell("eta"),"etaResidual"+suffix,"percentage_points",eff-cell("eta")[key].v);
   const p=get("coh","sigmaP"),n=get("coh","sigmaN"),trap=key==="a"?"H1":"H2";
   put(p,trap+"CaptureRatio","ratio",p[key].v/n[key].v);
   put(p,trap+"LowInjection","us",1e6/(p[key].v*1.7e7*4e13));
 }
}

function analyze(source=read("anneal41",70),px=5){
 if(!(Number.isFinite(px)&&px>=0))throw RangeError("Invalid pixel displacement");
 const out=[],byId=new Map(),rows=source.map(row=>decode(row,px));
 const key=(id,obs,point)=>[id,obs,point].join("/");
 function get(id,obs){
   const r=byId.get(key(id,obs,"main"));
   if(!r)throw Error("Missing observation "+id+"/"+obs);
   return r;
 }
 function put({caseId,observable,point},metric,unit,value,lo=null,hi=null,relation="point"){
   if(value===null)relation="bounds";
   if((lo===null)!==(hi===null)||lo>hi||value===null&&lo===null||
      value!==null&&lo!==null&&!(lo<=value&&value<=hi)||
      [value,lo,hi].some(x=>x!==null&&!Number.isFinite(x)))throw Error("Invalid output "+metric);
   out.push({caseId,observable,point,metric,unit,relation,value,lo,hi});
 }
 for(const r of rows){
   const id=key(r.caseId,r.observable,r.point);
   if(byId.has(id))throw Error("Duplicate observation "+id);
   byId.set(id,r);
   const {v,lo,hi}=r.ratio;
   put(r,"ratio","ratio",v,r.scale?lo:null,r.scale?hi:null,r.relation);
   if(["muHallN","muHallP"].includes(r.observable)){
     const d=inverseDrop(r);
     put(r,"inverseDrop","fraction",d.v,r.scale?d.lo:null,r.scale?d.hi:null);
   }
   if(r.observable==="tau")put(r,"inverseLifetimeDrop","s-1",1e6*(1/r.a.v-1/r.b.v));
 }
 sosCheck(rows,get,put);
 depthCheck(rows,put);
 controls(get,put);
 return out;
}

if(require.main===module){
 const rows=analyze();
 fs.writeFileSync(path.resolve(__dirname,"../data/annealChecks41.csv"),csv(rows)+"\n");
 console.log("annealChecks41",rows.length);
}
module.exports={analyze,coordinate,resistance,twoLayers,hydrogenReach};
