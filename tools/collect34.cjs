"use strict";
const path=require("node:path"),fs=require("node:fs");
const I=require("../src/incubation.js"),S=require("../src/nanoseed.js");
const {csv}=require("../src/experiment.js"),table=require("./study-table.cjs");
const {runs,read,dir}=require("./exposure34.cjs");
const peak=(rows,key)=>rows.reduce((a,b)=>a[key]>=b[key]?a:b);
function save(key,rows){
 const target=path.resolve(__dirname,"../data",key+".csv");
 fs.writeFileSync(target+".tmp",csv(rows)+"\r\n");
 fs.renameSync(target+".tmp",target);
}
function reduce(name,{summary:s,trace,cells,axis}){
 const historic=name==="reference"?"closedFig4":name;
 const old=table("march33").find(r=>r.name===historic);
 const {options}=require("../src/march.js"),expected=options(runs[name]);
 const last=trace.at(-1),Q=peak(cells,"dose_J_cm3"),H=peak(cells,"H_J_cm3"),N=peak(cells,"nPeak_cm3");
 if(Object.keys(expected).some(k=>s[k]!==expected[k])||cells.length!==s.nz*s.nr||
    trace.length!==s.steps||Math.abs(last.absorbed_nJ/s.absorbed_nJ-1)>1e-7||
    Math.abs(H.H_J_cm3/(I.hM*s.Hratio)-1)>1e-7||Math.abs(N.nPeak_cm3/s.nMax_cm3-1)>1e-7||
    !(s.balance<1e-6&&s.defect<1e-6)||
    (old&&Math.abs(old.Tmax_K-s.Tmax_K)>1e-6))throw Error("Mismatch: "+name);
 let volume=0,energy=0,points=0,below=0;
 const layers=[],probe=[];
 for(let i=0;i<s.nz;i++){
   const plane=cells.slice(i*s.nr,(i+1)*s.nr);
   const t=peak(plane,"H_J_cm3"),d=peak(plane,"dose_J_cm3"),n=peak(plane,"nPeak_cm3");
   let depth_nJ=0,opticalDepth=0;
   for(const v of plane){
     const u=v.dose_J_cm3*v.V_um3*.001;
     energy+=u;depth_nJ+=u;
     if(v.dose_J_cm3>=Q.dose_J_cm3*.5){volume+=v.V_um3;below+=u}
     points+=I.point(v.dose_J_cm3,I.defaults).point_cm3*v.V_um3*1e-12;
     if(name==="Aonly")opticalDepth+=2*S.drude(v.nAt20_cm3).alpha_cm*(s.outer/s.nr)*1e-4;
   }
   layers.push({name,z_um:t.z_um,H_J_cm3:t.H_J_cm3,dose_J_cm3:d.dose_J_cm3,
     nPeak_cm3:n.nPeak_cm3,rDose_um:d.r_um,rH_um:t.r_um,rN_um:n.r_um,
     nAtDose_cm3:d.nPeak_cm3,HAtDose_J_cm3:d.H_J_cm3,
     pairsAtDose_cm3:d.pairs_cm3,absorbed_nJ:depth_nJ});
   if(["Aonly","Bonly","B700"].includes(name)){
     if(!axis?.length||!(plane[0].F_J_cm2>=0))throw Error("Missing probe "+name);
     probe.push({z_um:t.z_um,fluence:plane[0].F_J_cm2,n20:plane[0].nAt20_cm3,
       peak20:peak(plane,"nAt20_cm3").nAt20_cm3,transmission:Math.exp(-opticalDepth)});
   }
 }
 const energyError=Math.max(...trace.map(v=>Math.abs(v.hot_nJ+v.carriers_nJ+v.lattice_nJ-v.absorbed_nJ)))/energy;
 if(!(energyError<1e-6&&Math.abs(energy/s.absorbed_nJ-1)<1e-6))throw Error("Energy in "+name);
 const row={name,delay_ps:s.delay,A_nJ:s.A,B_nJ:s.B,ps:s.ps,nz:s.nz,nr:s.nr,steps:s.steps,
    gammaPair:s.gammaPair??require("../src/physics.js").preset("wangPupil").gammaPair,
    seed20_cm3:s.B===0?peak(cells,"nAt20_cm3").nAt20_cm3:null,
    absorbed_nJ:energy,TPA_nJ:s.TPA_nJ,carrier_nJ:last.carriers_nJ,lattice_nJ:last.lattice_nJ,
    core_nJ:last.core_nJ,focal_nJ:last.focal_nJ,halfVolume_um3:volume,halfEnergy_nJ:below,
    equivalent_um3:1000*energy/Q.dose_J_cm3,dose_J_cm3:Q.dose_J_cm3,zDose_um:Q.z_um,
    H_J_cm3:H.H_J_cm3,zH_um:H.z_um,tH_ps:H.tH_ps,Tmax_K:s.Tmax_K,
    doseAtH_J_cm3:H.dose_J_cm3,nAtH_cm3:H.nPeak_cm3,hotAtH_J_cm3:H.hotPeak_J_cm3,
    nPeak_cm3:N.nPeak_cm3,zN_um:N.z_um,tN_ps:N.tN_ps,
    electronPeak_J_cm3:peak(cells,"elecPeak_J_cm3").elecPeak_J_cm3,
    totalPeak_J_cm3:peak(cells,"totalPeak_J_cm3").totalPeak_J_cm3,
    points,energyError,balance:s.balance,edge:s.edgeRatio,phase:s.phase};
 const result=I.assess(row,trace);
 Object.assign(row,{hRatio:row.H_J_cm3/I.hM,ratioLow:N.nPeak_cm3/I.nLow,ratioHigh:N.nPeak_cm3/I.nHigh,
   growthBound:result.growthBound,residual_K:result.residual_K,point_cm3:result.point_cm3,warm_cm3:result.warm_cm3});
 return {row,trace:trace.map(v=>({name,...v})),layers,probe,axis};
}
function fit(obs,model){
 const factor=obs.reduce((s,x,i)=>s+x*model[i],0)/model.reduce((s,x)=>s+x*x,0);
 const mean=obs.reduce((s,x)=>s+x,0)/obs.length;
 const residual=obs.reduce((s,x,i)=>s+(x-factor*model[i])**2,0);
 return {factor,rmse:Math.sqrt(residual/obs.length),r2:1-residual/obs.reduce((s,x)=>s+(x-mean)**2,0)};
}
function scan(row,trace){
 const obs=table("wang34-observations",9),rows=[];
 for(const eta of [1e-6,1e-4,.01])for(const barrier_eV of [.4,.5,.55,.6,.65,.7,.75,.8,.9,1.2]){
   const p=I.settings({barrier_eV,eta});
   const model=obs.map(v=>I.point(row.dose_J_cm3,{...p,pulses:v.count}).point_cm3);
   const {factor,rmse,r2}=fit(obs.map(v=>v.signal),model);
   const coherent=fit(obs.map(v=>v.signal),model.map(x=>x*x));
   const start=I.point(row.dose_J_cm3,{...p,pulses:1});
   const r=I.assess(row,trace,p);
   rows.push({eta,barrier_eV,first_cm3:start.point_cm3,peak100_cm3:r.point_cm3,warm100_cm3:r.warm_cm3,
     survival:r.survival,ratio100:r.point_cm3/start.point_cm3,factor,rmse,r2,
     factor2:coherent.factor,rmse2:coherent.rmse,r2SquaredResponse:coherent.r2});
 }
 const nom=rows.find(v=>v.eta===I.defaults.eta&&v.barrier_eV===I.defaults.barrier_eV);
 return {scan:rows,fit:obs.map(v=>{
   const point=I.point(row.dose_J_cm3,I.settings({pulses:v.count}));
   return {count:v.count,estimate:v.signal,model:nom.factor*point.point_cm3,
     quadratic:nom.factor2*point.point_cm3**2,point_cm3:point.point_cm3};
 })};
}
function computeProbe(records){
 const {Aonly:a,Bonly:b,B700:c}=records;
 const z=a.probe.map(v=>v.z_um);
 const obs=2.85e20; // approximate 140 nJ readout of Fig. 1b; not a fit to Fig. 3e.
 const modelMax=Math.max(...a.probe.map(v=>v.n20));
 const frozen=a.probe.map(v=>v.n20*obs/modelMax);
 const inputs=a.probe.map((v,i)=>({z_um:v.z_um,A_J_cm2:v.fluence,
   B400_J_cm2:b.probe[i].fluence,B700_J_cm2:c.probe[i].fluence,
   n20_cm3:v.n20,ringMax20_cm3:v.peak20,transmission:v.transmission,imposed_cm3:frozen[i]}));
 const nano=[];
 for(const kind of ["calculated","imposed"]){
   for(const delay of [20,...Array.from({length:11},(_,i)=>2*i-10)]){
     const arms=delay===20?b:c;
     for(const [radius,step,order] of delay===20?[[15,.125,48],[30,.25,24],[30,.125,48],[30,.0625,96],[60,.125,48]]:[[30,.125,48]]){
       const config={radius,step,order,frozen:kind==="imposed"?frozen:null};
       nano.push({kind,B_nJ:arms.row.B_nJ,...S.probe(a.axis,arms.axis,z,delay,config)});
     }
   }
 }
 return {inputs,nano};
}
// Labels are used here only, after the fields have been calculated. A single
// nondecreasing observation threshold is possible iff max(missing) < min(seen).
function separation(rows){
 const result=[];
 const delays=rows.filter(v=>v.name.startsWith("site"));
 if(delays.length!==11)throw Error("Delay series incomplete");
 for(const [sign,missing] of [["marks",[-4,-2]],["text",[0,2,4]]]){
   for(const stage of ["delay","positive","singles"]){
     const yes=delays.filter(r=>!missing.includes(r.delay_ps)),no=delays.filter(r=>missing.includes(r.delay_ps));
     if(stage!=="delay")yes.push(rows.find(v=>v.name==="positive"));
     if(stage==="singles")no.push(...rows.filter(v=>["Aonly","Bonly"].includes(v.name)));
     for(const metric of ["H_J_cm3","dose_J_cm3","nPeak_cm3","electronPeak_J_cm3","point_cm3","warm_cm3","points"]){
       const lo=peak(no,metric),hi=yes.reduce((a,b)=>a[metric]<=b[metric]?a:b);
       result.push({sign,stage,metric,absent:lo.name,seen:hi.name,absentMax:lo[metric],seenMin:hi[metric],
         fractionalMargin:1-lo[metric]/hi[metric],interval:+(lo[metric]<hi[metric])});
     }
   }
 }
 return result;
}
function main(){
 const all={};
 for(const k of Object.keys(runs)){
   if(!fs.existsSync(path.join(dir,k+".json.gz")))throw Error("Missing case "+k);
   all[k]=reduce(k,read(k));
 }
 const {inputs,nano}=computeProbe(all),{scan:params,fit:curve}=scan(all.positive.row,all.positive.trace);
 const values=Object.values(all);
 const data={exposure34:values.map(v=>v.row),history34:values.flatMap(v=>v.trace),
    layers34:values.flatMap(v=>v.layers),probe34:inputs,nano34:nano,kinetics34:params,scatter34:curve,
    separation34:separation(values.map(v=>v.row))};
 for(const [file,rows] of Object.entries(data))save(file,rows);
 console.log("Published",Object.entries(data).map(([k,v])=>[k,v.length]));
}
module.exports={reduce,scan,fit,computeProbe,separation};
if(require.main===module)main();
