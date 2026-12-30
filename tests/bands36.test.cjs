"use strict";
const test=require("node:test"),A=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const B=require("../src/bands.js"),L=require("../src/physics.js"),M=require("../src/march.js");
const model=B.make();
const close=(v,x,t=1e-8)=>A.ok(Math.abs(v-x)<=t*Math.max(1e-40,Math.abs(x)),v+" differs from "+x);
test("Band input validates units, switching laws and mutually exclusive ionization models",()=>{
 for(const bad of [false,null,[],{unknown:1},{narrow:1},{ionize:"no"},{pauli:0},
  {epsilon:0},{recombination:"drude"},{width_eV:NaN},{crossover_cm3:0},{auger_cm6:-1}])
   A.throws(()=>M.options({bands:bad}));
 A.throws(()=>M.options({bands:{},impact:.1}));
 A.throws(()=>B.make({},-1));A.throws(()=>model.point(-1));A.throws(()=>model.beta(NaN));
 A.equal(M.options({}).bands,undefined);
 A.deepEqual(M.options({bands:{}}).bands,B.defaults);
});
test("Fermi integral normalization, classical limit and inverse in the degenerate regime",()=>{
 close(B.fermi(0),.765147024625408,1e-10);
 close(B.fermi(-22),Math.exp(-22),2e-9);
 for(const ratio of [1e-20,1e-6,.01,.5,1,7,30,100,1000])close(B.fermi(B.inverse(ratio)),ratio,1e-9);
 close(model.nc/model.nv,(1.08/.56)**1.5);
});
test("Filling integral is symmetric, suppresses inverted absorption and has normalized dilute limit",()=>{
 close(B.blocking(.48,.16,-Infinity,-Infinity),1);
 A.equal(B.blocking(.48,.16,4,4),0);
 close(B.blocking(.34,.1,.51,1.08),B.blocking(.34,.1,1.08,.51));
 close(B.blocking(0,.1,-1,-1),1-2/(1+Math.E));
});
test("Local pair potential differentiates to the optical gap on both sides of the extension",()=>{
 for(const n of [1e17,1e22,1e25,1e26,1e27,2e28,1e29]){
    const h=n*1e-5,deriv=(model.energy(n+h)-model.energy(n-h))/(2*h*L.q);
    close(deriv,model.point(n).gap_eV);
    A.ok(model.energy(n)>=n*deriv*L.q*.99999);
 }
 A.equal(model.energy(0),0);
 const fixed=B.make({narrow:false});
 close(fixed.energy(1e27),1.12*1e27*L.q);
});
test("Absorption table follows independent direct quadrature between log knots",()=>{
 const plain=B.make({narrow:false,pauli:false}),noGap=B.make({narrow:false}),noPauli=B.make({pauli:false});
 for(let i=0;i<240;i++){
   const n=10**(22+(i+.39)/40);
   close(plain.beta(n),1);
   A.ok(noGap.beta(n)<=1&&noGap.beta(n)>=0&&noPauli.beta(n)>=1);
   A.ok(Math.abs(model.beta(n)-model.point(n).betaRatio)<.01);
 }
 A.ok(model.beta(1e26)>1&&model.beta(1e26)<noPauli.beta(1e26));
 A.equal(model.beta(1e28),0);
});
test("Homogeneous recombination converges to analytic quadratic and cubic solutions",()=>{
 const w=B.make({recombination:"wang"}),a=B.make({recombination:"auger"});
 for(const n0 of [1e22,1e24,1e26,2.85e26]){
   const t=20e-12;
   close(w.decay(n0,0,t),n0/(1+t*w.w*n0));
   let n=n0;
   for(let i=0;i<1024;i++)n=a.decay(n,0,t/1024);
   close(n,n0/Math.sqrt(1+2*t*a.C*n0*n0),2e-8);
   for(const law of [w,model,a]){
     const v=law.decay(n0,0,50e-9);
     A.ok(v>0&&v<n0);
     const z=law.decay(n0,.7*n0,1e-13);
     A.ok(z>n0&&z<=1.7*n0);
   }
 }
});
test("Arrhenius gain vanishes at zero hot energy and is limited by the actual energy available",()=>{
 const n=1e26,E=3*n*L.q;
 A.equal(model.impact(0,E,0,1e-13,1e-12),0);
 A.equal(model.impact(n,0,0,1e-13,1e-12),0);
 A.equal(B.make({ionize:false}).impact(n,E,E,1e-13,1e-12),0);
 const dt=1e-15,theta=-Math.expm1(-.001)/.001;
 close(model.impact(n,E,0,dt,1e-12),n*3.6e10*dt*Math.exp(-1.5*model.point(n).gap_eV/theta));
 const added=model.impact(n,E,E,1e-9,1e-9);
 A.ok(added>0&&model.energy(n+added)-model.energy(n)<2*E);
});
test("Diffusive correlation work cools the mixture while preserving pair plus lattice energy",()=>{
 const g={k:2,nr:2,nz:1,R:[0,1,2],radius:[.5,1.5],area:[Math.PI,3*Math.PI],
  dz:[1],diff:[1],volume:[Math.PI,3*Math.PI]};
 const v=L.vec(2),n=Float64Array.of(1e26,0),r=B.reservoir(model,g),H=L.vec(2);
 const total=()=>g.volume.reduce((sum,w,i)=>sum+w*(H[i]+r.pair[i]),0);
 r.pair[0]=model.energy(n[0]);
 const before=total(),op=L.operator(g,false,{});
 L.transport(n,g,op,.5,v);r.mix(n,H,op,.5,v);
 close(total(),before);
 A.ok(r.totals().mixing_nJ<0&&H[0]<0&&H[1]<0);
});
test("Auger recycling, impact cost and empirical heating share a single positive energy budget",()=>{
 const n=Float64Array.of(1e26),H=L.vec(1),hot=Float64Array.of(1e8),source=L.vec(1);
 const r=B.reservoir(model,{k:1,volume:[1e-18]});
 r.pair[0]=model.energy(n[0]);
 const initial=hot[0]+r.pair[0];
 r.react(n,hot,H,source,[1e25],[2e7],1e-12,5e-13);
 const v=r.totals();
 close(r.pair[0]+H[0]+hot[0]+source[0],initial+2e7);
 A.ok(v.auger_nJ>0&&v.impact_nJ>0&&v.augerPairs<v.lostPairs&&H[0]>0&&hot[0]>=0&&source[0]>=0);
});
test("Forward and coupled solvers retain the control branch and react to all terms",()=>{
 const p={A:30,B:50,fs:200,ps:10,end:310,nt:6,tail:1,dr:.4,dz:2,outer:85,vector:false};
 for(const both of [false,true]){
   const o={...p,bidirectional:both,selfConsistent:both};
   const old=M.solve(o).summary;
   const control=M.solve({...o,bands:{narrow:false,pauli:false,ionize:false,recombination:"wang"}}).summary;
   const full=M.solve({...o,bands:{}}).summary;
   close(control.absorbed_nJ,old.absorbed_nJ,2e-5);close(control.Tmax_K,old.Tmax_K,1e-5);
   A.equal(control.impactPairs,0);A.equal(control.augerPairs,0);
   A.ok(full.balance<1e-6&&full.residual<1e-6&&full.impactShare>0&&full.augerPairs>0);
   A.ok(Math.abs(full.TPA_nJ-old.TPA_nJ)>1e-4);
   close(full.bornPairs,full.remainingPairs+full.lostPairs);
 }
});
test("Detached CLI exports a band table, validates inputs and never overwrites an existing directory",t=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"MOS 2.16 кремний "));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const file=path.join(dir,"MOS-Solve.cjs");
 fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),file);
 const call=(json,name)=>spawnSync(process.execPath,[file,"bands",json,name],{cwd:dir,encoding:"utf8",timeout:60000});
 const src=path.resolve(__dirname,"../examples/bands36.json");
 const run=call(src,"опыт");
 A.equal(run.status,0,run.stderr);
 const val=JSON.parse(run.stdout);
 close(val.betaRatio,model.point(1e26).betaRatio);
 A.equal(fs.readFileSync(path.join(dir,"опыт","bands.csv"),"utf8").trim().split(/\r?\n/).length,302);
 A.notEqual(call(src,"опыт").status,0);
 fs.writeFileSync(path.join(dir,"bad.json"),'{"density_cm3":1e19,"gap":1}');
 A.notEqual(call("bad.json","bad").status,0);
 A.equal(fs.existsSync(path.join(dir,"bad")),false);
});
