"use strict";
const {test}=require("node:test"),A=require("node:assert/strict");
const {identify,spectrum,observations}=require("../src/identify.js");
const M=require("../src/mos2d.js");
const near=(a,b,tol=1e-9)=>A.ok(Math.abs(a-b)<tol,a+" vs "+b);
test("three-column SVD reconstructs the matrix and reports zero singular directions",()=>{
 const cols=[[2,4,0,1],[3,4,4,5],[2,1,-1,1]];
 const modes=spectrum(cols);
 for(const [j,c] of cols.entries())for(const [k,v] of c.entries())
   near(modes.reduce((s,m)=>s+m.v[j]*m.u[k],0),v,1e-13);
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)
   near(modes[i].u.reduce((s,v,k)=>s+v*modes[j].u[k],0),0,1e-12);
 const d=spectrum([[1,1,1],[2,2,2],[3,3,3]]);
 near(d[0].sigma,Math.sqrt(42));near(d[1].sigma,0);near(d[2].sigma,0);
});
function fixture(channel="n"){
 const device={channel,stack:"soi",nx:6,nz:6,access:2},light={quadrature:4};
 const aging={pulses:1e6,volumeFraction:1e-4,interfaceFraction:.001,oxideSheet_cm2:1e10,points:13,outputPoints:2};
 const model=M.simulate({device,light,aging,mode:"sweep"});
 const points=model.transfer.slice(3).map(({gate_V,drain_V,before_mA,after_mA},i)=>
     ({gate_V,drain_V,before_mA,after_mA,sigmaLog:.01,holdout:i%4===2}));
 return {device,light,aging,points};
}
test("synthetic transfer ratios recover independent damage and oxide parameters",()=>{
 const input=fixture();
 input.aging={...input.aging,volumeFraction:9e-5,interfaceFraction:.0009,oxideSheet_cm2:0};
 const {summary:s,history}=identify(input);
 A.equal(s.rank,3);A.equal(s.training,8);A.equal(s.holdout,2);
 A.ok(s.validation<.0005&&s.rms<.0005);
 near(s.parameters.volumeFraction,.0001,1e-8);near(s.parameters.interfaceFraction,.001,1e-7);
 near(s.parameters.oxideSheet_cm2,1e10,1e7);
 A.ok(s.std.volumeFraction>0&&s.condition>=1);
 A.ok(history.every((r,i)=>!i||r.chi2<history[i-1].chi2));
});
test("signed pMOS data, validation points are never fitted",()=>{
 const cfg=fixture("p");
 const clean=identify(cfg);
 A.ok(clean.summary.validation<1e-4);A.ok(clean.rows.every(b=>b.pre_mA<0&&b.post_mA<0));
 for(const r of cfg.points)if(r.holdout)r.after_mA*=2;
 const perturbed=identify(cfg);
 A.deepEqual(perturbed.history,clean.history);
 A.ok(perturbed.summary.validation>69);
});
test("repeated bias cannot separate three mechanisms",()=>{
 const cfg=fixture();
 cfg.points=Array(4).fill(cfg.points[0]);
 const {summary:s}=identify(cfg);
 A.equal(s.std,null);A.ok(s.rank<3);A.ok(s.flags.includes("RANK_DEFICIENT"));
});
test("invalid observations and missing uncertainty are rejected",()=>{
 const r={gate_V:.1,drain_V:.1,before_mA:1,after_mA:1,sigmaLog:.01};
 for(const x of [{sigmaLog:0},{before_mA:0},{gate_V:Infinity},{after_mA:-1},{holdout:true},{amperes:1}]){
   A.throws(()=>identify({points:[r,r,{...r,...x}]}));
 }
 A.throws(()=>identify({points:[r,r,r],maxIterations:0}));
 A.throws(()=>identify({points:[r,r,r],foo:1}));
});
test("laboratory CSV supports decimal commas with semicolon or tab and rejects ambiguous rows",()=>{
 const fs=require("node:fs"),path=require("node:path");
 const example=name=>fs.readFileSync(path.join(__dirname,"..","examples",name),"utf8");
 const plain=example("calibration37.csv"),expected=JSON.parse(example("identify37.json")).points;
 A.deepEqual(observations(plain),expected);
 const local=plain.replaceAll(",",";").replaceAll(".",",");
 A.deepEqual(observations("\ufeff"+local),expected);
 A.deepEqual(observations(local.replaceAll(";","\t")),expected);
 for(const bad of [plain.replace("0.01,0","0.01,2"),plain.replace("0.01,0","0.01,"),
    plain.replace("sigmaLog","before_mA"),plain.replace("0.01,0","=1+1,0"),plain+"1,2,3\n",null])
   A.throws(()=>observations(bad));
});
