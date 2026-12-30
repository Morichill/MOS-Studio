"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),R=require("../src/radiation.js");
const Scan=require("../src/charge-scan.js"),L=globalThis.Laser;
process.chdir(path.join(__dirname,".."));
function save(name,rows){
 const file="data/"+name+".csv";
 fs.writeFileSync(file+".tmp",X.csv(rows)+"\r\n");
 fs.renameSync(file+".tmp",file);
}
const sources=[
 ["electron",.1],["electron",1],["proton",1],["proton",10],["proton",100],
 ["alpha",5],["alpha",5.486],["photon",.006],["photon",.01],["photon",.1],["photon",1]
];
const rows=[],scanRows=[];
for(const [configuration,change] of [["rear",{}],["front",{source:"front",focus:.06,probeZ:.06}]]){
 const r=X.run({...L.preset("mos1550"),...change});
 for(const [species,energy] of sources){
   const settings={...R.defaults,species,energy};
   const result=R.compare(r,settings);
   if(!(result.summary.energyError<1e-10))throw Error("Energy residual for "+species);
   rows.push({configuration,...result.summary});
   if(species==="proton"&&energy===10){
     save("track32-"+configuration,result.profile);
     save("ramo32-"+configuration,result.trace);
     for(const count of [4096,16384,65536]){
       const sample=Scan.sample(r,result,settings,count);
       const hits=Scan.cpuScan(sample);
       for(let i=0;i<sample.offsets.length;i++){
         scanRows.push({configuration,count,offset_um:sample.offsets[i],
           laser_fC:sample.total[0]*hits[2*i]/count,proton_fC:sample.total[1]*hits[2*i+1]/count});
       }
     }
   }
 }
}
save("radiation32",rows);
save("scan32",scanRows);
const oxides=[];
for(const oxideDose of [0,100,1000,10000]){
 for(const oxidePos of [0,.5,1]){
   const p={...L.preset("mos1550"),oxidePos,energy:0,damage:"off",tail:20};
   const v=R.oxide(p,{...R.defaults,oxideDose});
   const s=X.summary(X.run({...p,deltaOx:v.trapped_cm2}));
   if(Math.abs(s.dVT_mV-v.oxideShift_mV)>.01)throw Error("Oxide shift mismatch");
   oxides.push({...v,oxidePos,tox_nm:p.tox,poissonShift_mV:s.dVT_mV,
     Id0_mA:s.initial,Id1_mA:s.post,delta_pct:s.delta_pct,mu0:s.mu0_cm2_Vs,mu1:s.mu1_cm2_Vs});
 }
}
save("oxide32",oxides);
const photo=[];
for(const lambda of [532,1064,1550]){
 for(const energy of [.001,.002,.004,.008,.016,.032,.064]){
   const p={...L.preset("mos1550"),quality:2,lambda,energy,source:"front",
     focus:.06,probeZ:.06,propagation:"rays",damage:"off"};
   const r=X.run(p);
   const v=R.thresholds(r,R.defaults);
   photo.push({lambda_nm:lambda,energy_pJ:energy*1000,...v,
     peak_cm3:r.peaks.nMax.peak,pairs:r.generated,feed:r.collection.feed,
     primary_fC:r.mos.charge_fC,peak_mA:r.electrical.peak.delta,Tmax_K:p.T0+r.peaks.tMax.peak,
     status:r.status,flags:r.issues.map(a=>a.code).join("|")});
 }
}
save("photo32",photo);
const emission=[];
for(const lambda of [532,1064,1550]){
 for(const delayB of [-2,-.8,-.4,-.2,0,.2,.4,.8,2]){
   const p={...L.preset("mos1550"),pulse:"pair",energyB:.035,widthB:.43,delayB,lambda};
   const b=L.beam(p),m=Math.ceil(R.defaults.work/b.ev);
   const v=R.emission({p,b},R.defaults,m,R.defaults.work);
   const separate=R.emission({p:{...p,delayB:10},b},R.defaults,m,R.defaults.work);
   emission.push({lambda_nm:lambda,delay_ps:delayB,order:m,spot_um:R.defaults.spotA,
     ratioToSeparated:v.emissionMoment/separate.emissionMoment,gammaLower:v.surfaceGammaLower});
 }
}
save("emission32",emission);
// Constant rectangular collection kernels to illustrate sensitivity to depth.
// The 15/25 µm depths were inferred for different biases on a different diode.
const slabRows=[];
for(const [species,energy] of sources){
 for(const depth of [15,25]){
   const v=R.source(species,energy);
   const deposit=v.deposit(0,depth).ion;
   slabRows.push({species,energy_MeV:energy,slab_um:depth,ion_MeV:deposit,
      generated_fC:deposit*1e6*L.q*1e15/R.defaults.pairCost});
 }
}
save("slab32",slabRows);
const photons=[];
for(const [setup,pairCost,fano] of [["nominal",3.65,.118],["Skipper-123K",3.752,.119]]){
 for(const energy of [.0059,.010,.020]){
   for(const readNoise of [0,5,20]){
     const settings={...R.defaults,species:"photon",energy,pairCost,fano,readNoise};
     const track=R.source("photon",energy),d=39.855;
     photons.push({setup,energy_MeV:energy,pairCost_eV:pairCost,silicon_um:d,
       meanPairs:track.deposit(0,d).ion*1e6/pairCost,...R.photopeak(settings,track,d)});
   }
 }
}
save("photon32",photons);
// J6-2 geometry, Sensors 24 (2024) 8032. Recover the input required by
// this model to match a generated charge; the pulse energy is not a datum.
const pin={...L.preset("mos1550"),stack:"bulk",propagation:"rays",source:"front",
  width:.43,depth:286,waist:1.23,focus:143,probeZ:143,T0:293.15,tail:20,energy:.1,
  mosModel:"compact",trans:1,fca:0,kerr:0,quality:2};
const chargeRows=[];
for(const beta of [.6,.8,1]){
 const p={...pin,beta};
 const r=L.simulate(p);
 const weak=X.weakTPA(r),target=48.6;
 const energy=p.energy*Math.sqrt(target/(weak.pairs*L.q*1e15));
 for(const quality of [1,2,3]){
   const run=L.simulate({...p,quality,energy});
   const predicted=run.generated*L.q*1e15;
   chargeRows.push({beta_cm_GW:beta,quality,waist_um:p.waist,zR_um:r.b.zr*1e6,target_fC:target,
     depletion_V:L.q*5e17*(286e-6)**2/(2*11.7*L.e0),measured_V:32,
     weakInput_pJ:energy*1000,inside_pJ:energy*1000*r.b.eff,numerical_fC:predicted,
     relative:predicted/target-1,opticalError:run.check.optical});
 }
}
save("tct32",chargeRows);
console.log("Verified",rows.length,"radiation controls,",photo.length,"optical points and",chargeRows.length,"TPA-TCT trials.");
