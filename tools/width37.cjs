"use strict";
// Dimensionality check. Independent, mirror-symmetric slices in y represent
// the limit of zero inter-slice exchange. This is not a full 3D solve.
const J=require("../src/junction.js"),I=require("../src/illumination.js"),T=require("../src/transient.js");
const D=require("../src/drift.js"),M=require("../src/mos2d.js");
const {rf,spot}=require("./cases37.cjs");
const {save}=require("./collect37.cjs");
const cases={
 soi:{},bulk:{device:{stack:"bulk"}},tie:{device:{body:"tied"}},
 intense:{light:{energy_pJ:250}},narrow:{light:{energy_pJ:100,waist_um:.85}},
 off:{device:{gate_V:0},light:{energy_pJ:250}},
 rfOff:{device:{...rf,gate_V:0,drain_V:.6},light:spot},
 rfOn:{device:{...rf,gate_V:1,drain_V:.6},light:spot}
};
function solve(config,ns=8){
 const p=J.settings(config.device),l=I.settings({...config.light,quadrature:12}),g=J.makeGrid(p);
 const t=T.settings({detail:"trace"});
 if(!Number.isInteger(ns)||ns<1||(ns&(ns-1)))throw Error("Expected power of two");
 const cumulative=[null];
 for(let i=1;i<=ns;i++)cumulative.push(I.illuminate({...p,width_um:p.width_um*i/ns},g,l));
 const full=cumulative.at(-1),rows=[];
 for(let slices=1;slices<=ns;slices*=2){
   const cfg={...p,width_um:p.width_um/slices},d=D.make(cfg,g),dc=d.dc(),samples=[];
   let pairs=0,kcl=0,hTail=0,maxLocal=0,peakDose=0;
   for(let j=0;j<slices;j++){
     const a=cumulative[ns*j/slices],b=cumulative[ns*(j+1)/slices];
     const density=b.density.map((arr,w)=>arr.map((v,k)=>{
       const sub=a?j*a.density[w][k]:0;
       const net=(j+1)*v-sub;
       if(net<-1e-8)throw Error("Slice quadrature");
       return Math.max(0,net);
     }));
     let born=0;
     for(let k=0;k<g.k;k++){
       let value=0,dose=0;
       for(let w=0;w<5;w++){
         value+=density[w][k];dose+=density[w][k]*(w<2?1:2);
       }
       maxLocal=Math.max(value*1e18,maxLocal);peakDose=Math.max(peakDose,dose*1e18*full.report.photon);
       born+=value*g.area[k]*cfg.width_um;
     }
     const opt={density,clock:full.clock,report:{born}},r=T.trace(cfg,g,l,t,opt,d,dc);
     pairs+=born;kcl=Math.max(kcl,r.report.balance.kcl_mA);hTail+=r.report.finalH;
     for(const [i,s] of r.rows.entries()){
       if(!j)samples.push({t:s.t_ps,I:0,read:0,Q:0,S:0});
       if(samples[i].t!==s.t_ps)throw Error("Time grid mismatch");
       samples[i].I+=s.dID_mA;samples[i].read+=s.readD_mA;samples[i].Q+=s.QD_fC;samples[i].S+=s.readS_mA;
     }
   }
   if(Math.abs(pairs-full.report.born)>Math.max(.0001,1e-5*pairs)||kcl>1e-8)throw Error("Charge conservation");
   const peak=k=>samples.reduce((a,b)=>Math.abs(a[k])>Math.abs(b[k])?a:b)[k];
   rows.push({slices,pairs,peak_mA:peak("I"),read_mA:peak("read"),source_mA:peak("S"),
     QD_fC:samples.at(-1).Q,finalH:hTail,maxLocal,peakDose,kcl_mA:kcl,
     strong:+M.diagnose({device:p,light:l},full.report).includes("CHECK_STRONG_FIELD")});
 }
 return rows;
}
function main(){
 const all=[];
 for(const [name,config] of Object.entries(cases)){
   const result=solve(config);
   for(const v of result)all.push({name,...v});
   console.log(name,result.map(r=>r.QD_fC).join(" "));
 }
 save("width",all);
}
if(require.main===module)main();
module.exports={solve};
