"use strict";
const fs=require("node:fs"),path=require("node:path"),A=require("../src/research.js"),X=require("../src/experiment.js"),L=Laser;
process.chdir(path.join(__dirname,".."));
const preset=L.preset("power"),save=(k,v)=>fs.writeFileSync(k,JSON.stringify(v,null,2)+"\n");
const csv=(name,rows)=>fs.writeFileSync("data/"+name+".csv",X.csv(rows)+"\r\n");
const {rows,scores,fit}=A.compare(),cross=A.crossCheck();
const rmsJ=[200,300].map(J=>A.rms(cross.filter(r=>r.J_Acm2===J).map(r=>r.delta_V)));
const pits=A.fitPits(),life=A.fitLife(),fluence=A.fitFluence();
// Deterministic stress test of reading marker heights. Not a confidence interval.
const readSensitivity=[];
for(const group of ["A","F"]){
 const raw=group==="A"?A.life:A.fluence.slice(0,-1);
 const pixels=group==="A"?A.yPx:A.fluencePx.map(v=>v[1]);
 for(let mask=0;mask<2**raw.length;mask++){
   const t=raw.map(([x],i)=>{
     const y=pixels[i]+((mask>>i)&1?2:-2);
     return [x,Math.round(10**(group==="A"?1+4*(451.5-y)/422.5:3-(y-38.5)/214.65))];
   });
   const {A:c,b,rmse}=A.fitLife(t);
   readSensitivity.push({group,mask,A:c,b,rmse});
 }
}
csv("digitization-sensitivity",readSensitivity);
const span=["A","F"].map(k=>{
 const a=readSensitivity.filter(v=>v.group===k);
 const b=a.map(v=>v.b);return [Math.min(...b),Math.max(...b)];
});
const setup=(p,after=false)=>{
  const g=L.mesh(L.validate(p),L.beam(p)),b=Plasma.build(p,g,L.vec(g.nz),after),r=b.test,t=b.turnOff();
  const V=Device.voltage(p,{T:p.T0,Vt:Device.gate(p).Vt,mu:p.mu,bulk:b},p.vg,p.jTest);
  return {profile:b.profileAt,summary:{level:p.quality,n:g.nz,tau_ns:p.tau,U_V:V,Q_uCcm2:r.Q*1e6,Jrec:r.loss,Jfront:r.front,
    t10_us:t.t10/1e3,residual:r.err,err:b.check,errOff:t.err,recFrac:t.rec,maxGrad_Vcm:r.maxField}};
};
const grid=[1,2,3].flatMap(quality=>[300,1000,10000].map(tau=>setup({...preset,tau,quality}).summary));
const cases=[["reference",{}],["shared",{fsTau:0}],["5us",{fsTau:5000}],["weak",{inj:.32}],["strong",{inj:.40}],["slow",{extract:1500}],["gm",{gmArea:10.4}],["abc",{recombBase:"abc"}],["noFS",{depth:316,photoDepth:310,fsWidth:0}]];
const sensitivity=cases.map(([name,s])=>{
 const p={...preset,...s},v=A.maTau.map(t=>A.runAt(p,t).V);
 let fit2=null;
 try {fit2=A.fitMa(p)}catch(e){if(!/корень/.test(e.message))throw e}
 const q=fit2?{...p,srhRatio:fit2.srhRatio,vJ:fit2.vJ}:null;
 const err=q?A.rms(A.maTau.slice(1,4).map((t,i)=>A.runAt(q,t).V-A.maV[i+1])):null;
 return {name,U300:v[0],U500:v[1],U1000:v[2],U3000:v[3],U10000:v[4],refit_k:fit2?.srhRatio??null,refit_j:fit2?.vJ??null,refit_check:err};
});
const films=[1,5,20,50,100,150,200,250,300,315].map(x=>{
 const p=A.layer(preset,"direct",x,.18,1e9);
 const before=setup(p).summary,after=setup(p,true).summary;
 return {x_um:x,width_um:p.layerThickness,delta_rate:p.layerRate,baseline_V:before.U_V,dU_V:after.U_V-before.U_V,...after};
});
const transfer=[["fluence",1.5],["life",4],["direct",1e9]].map(([mode,u])=>{
 const p=A.layer(preset,mode,200,.18,u);
 return {mode,input:u,rate:p.layerRate,...setup(p,true).summary};
});
const profiles=[300,1000,10000].map(tau=>setup({...preset,tau}).profile);
const profile=profiles[0].map((a,i)=>({x:a.x,don:a.ND_cm3,region:a.region,p03:a.holes_cm3,p1:profiles[1][i].holes_cm3,p10:profiles[2][i].holes_cm3}));
const checked=A.layer(preset,"direct",200,.18,1e9);
const r=X.run(checked),dark=X.run(preset);
const beam={...preset,damage:"dose",energy:1.5,width:.2,Us:.8,ceiling:5e15,exponent:2,focus:150,probeZ:150,waist:1.4};
const laser=X.run(beam);
const va=Device.iv(r,r.tIndex).out;
csv("ma-100",rows);csv("ma-200-300",cross);csv("sensitivity-3300",sensitivity);csv("layer-3300",films);
csv("transfer-3300",transfer);csv("plasma-3300",profile);csv("mesh-3300",grid);
csv("dang-table1",pits.table);csv("qsspc-A",life.table);csv("qsspc-F",fluence.table);csv("etch-depth",A.etch);
csv("layer-iv",va);csv("layer-profile",r.dev.final.bulk.profileAt);csv("layer-decay",r.electrical.post.tail.data);
csv("digitization-A",A.yPx.map((y,i)=>({N:A.life[i][0],y_px:y,tau_us:A.life[i][1]})));
csv("digitization-F",A.fluencePx.map(([x,y],i)=>({F:x,y_px:y,tau_us:A.fluence[i][1]})));
const exp=[["power",preset],["power-layer",checked],["power-laser",beam],["power-F",A.layer(preset,"fluence",200,.18,1.5)]];
for(let [n,p] of exp)save("examples/"+n+".json",{format:"MOS-Studio/2",version:"2.1",params:p});
const results={span,fit,rows,scores,cross,rmsJ,pits,life,fluence,depth:A.etch,sensitivity,grid,films,transfer,profile,base:X.summary(dark),layer:X.summary(r),laser:X.summary(laser)};
save("data/rev21.json",results);
console.log("RMSE",scores,rmsJ);console.table(films.map(({x_um,dU_V,Q_uCcm2,t10_us,maxGrad_Vcm})=>({x_um,dU_V,Q_uCcm2,t10_us,maxGrad_Vcm})));
console.table(transfer.map(({mode,rate,U_V,Q_uCcm2})=>({mode,rate,U_V,Q_uCcm2})));
console.log(results.laser.flags,results.laser.VCE1_V,results.laser.zNt_um);
