"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const fs=require("node:fs"),path=require("node:path"),os=require("node:os");
const {spawnSync}=require("node:child_process");
const S=require("../src/screening.js"),M=require("../src/march.js");
const P=require("../src/microscope.js");
const read=require("../tools/study-table.cjs");
const {lowerBound}=require("../tools/collect35.cjs");
function near(a,b,tol=1e-10){
 assert.ok(Math.abs(a-b)<=tol*Math.max(Math.abs(b),1e-20),a+" != "+b);
}
test("Retarded longitudinal response has the static limit, conjugation symmetry and Dawson benchmark",()=>{
 const z=S.response(0);assert.equal(z.re,1);assert.equal(z.im,0);
 const d=S.response(1);
 near(d.re,1-2*.5380795069127684);near(d.im,Math.sqrt(Math.PI)/Math.E);
 for(const x of [.1,.5,1,2,4,6]){
   const u=S.response(x),v=S.response(-x);near(u.re,v.re);near(u.im,-v.im);assert.ok(u.im>0);
 }
});
test("Quadrature is exact for low powers; finite-frequency integral agrees with direct integration",()=>{
 const nodes=S.rule(12,1);
 for(let i=0;i<24;i++)near(nodes.reduce((s,v)=>s+v.weight*v.x**i,0),1/(i+1),1e-12);
 for(const [a,b] of [[1,0],[.4,.7],[-.2,.1],[-.1,.45]]){
   for(const y of [1e-6,.5,5]){
     const count=40000;
     let sum=0;
     for(let j=0;j<count;j++){
       const q=y*(j+.5)/count;
       sum+=q/((q+a)**2+b*b);
     }
     near(S.coulomb(y,a,b),.5*y*sum/count,3e-8);
   }
 }
});
test("Low density returns the Wang mass and background; higher density changes drag and opacity",()=>{
 const law=S.calculator(),vac=S.state(law,0);
 near(vac.mass,.18);near(vac.nu_fs,.3);
 assert.equal(vac.transmission,1);assert.equal(vac.drag_fs,0);
 const v=S.state(law,1e20);
 assert.ok(v.mass>.18&&v.nu_fs>.3&&v.epsIm>0&&v.reflectance>0);
 const st=S.state(S.calculator({mode:"static"}),1e20);
 assert.ok(v.nu_fs>st.nu_fs);near(st.mass,v.mass);
 const fixed=S.state(S.calculator({mode:"wang"}),1e20);
 const onlyMass=S.state(S.calculator({mode:"mass"}),1e20);
 assert.ok(onlyMass.alpha_cm<v.alpha_cm&&fixed.alpha_cm>v.alpha_cm);
 near(S.state(law,1e20,2).transmission,v.transmission**2);
 near(S.state(law,1e20,0).transmission,1);
});
test("Table interpolation and quadrature errors are bounded against a direct finer evaluation",()=>{
 const law=S.make(),ref=S.calculator({},56);
 for(let i=0;i<140;i++){
   const n=10**(22+i*.043),v=ref.at(n),a=S.dielectric(n,v.mass,v.nu);
   const pair=law.lookup(n);
   near(pair[0],a.shift,3e-5);near(pair[1],a.im,3e-5);
   near(law.at(n).nu,v.nu,1e-6);
 }
 assert.throws(()=>law.lookup(1.1e32));assert.throws(()=>law.lookup(-1));
 assert.equal(law.lookup(0)[0],0);
});
test("Transmission bound holds at any collision rate and for any mass above the Wang baseline",()=>{
 for(const n of [1e23,1e24,1e26,1e27,1.3e27,1e28]){
   const upper=S.upperAlpha(n);
   let largest=0;
   for(const m of [.18,.21,.4])for(let i=-500;i<=500;i++){
     const a=S.dielectric(n,m,1e15*10**(i/100)).alpha_cm;
     largest=Math.max(largest,a);
     assert.ok(a<=upper*(1+1e-10));
   }
   assert.ok(largest>=.999*upper);
 }
 assert.equal(lowerBound({nPeak_cm3:0,column_cm2:0}),1);
 assert.throws(()=>lowerBound({nPeak_cm3:1e22,column_cm2:1e18}));
});
test("Analytical probe inversion and positive material dissipation across the whole released grid",()=>{
 const curves=read("optics35",1505);
 for(const row of curves){
   assert.ok(row.epsIm>0&&row.mass>=.18&&row.nu_fs>=.3&&row.transmission>=0&&row.transmission<=1);
   near(row.nr*row.nr-row.ni*row.ni,row.epsRe,1e-8);near(2*row.nr*row.ni,row.epsIm);
 }
 for(const v of read("inverse35",30)){
   const model=S.calculator({mode:v.mode});
   near(S.state(model,v.density_cm3,v.length_um).transmission,.03,1e-7);
   assert.ok(Math.abs(S.state(model,v.zero_cm3).epsRe)<1e-8);
   if(v.mode==="wang"&&v.fromWang)near(v.density_cm3,2.85e20);
 }
});
test("Unknown, non-physical and ambiguous plasma settings are rejected",()=>{
 for(const p of [{mode:"wrong"},{epsilon:0},{theta_eV:0},{kane_eV:-1},{background_fs:NaN},
                 {background_fs:0},{nu_fs:1},null,[],true,"dynamic"])assert.throws(()=>M.options({plasma:p}));
 for(const d of [NaN,-1,Infinity,1e27])assert.throws(()=>S.state(S.calculator(),d));
 assert.throws(()=>S.state(S.calculator(),1e18,-2));
});
test("Projected chord length integrates an annulus and FFT round trips a complex field",()=>{
 const R=[0,1,2,3],z=P.chord(R,0);
 assert.deepEqual(Array.from(z),[2,2,2]);
 near(P.chord(R,1.5).reduce((a,b)=>a+b),2*Math.sqrt(9-2.25));
 const re=Float64Array.from({length:256},(_,i)=>Math.sin(i*.62)),im=re.map((_,i)=>Math.cos(i*.83));
 const a=re.slice(),b=im.slice();
 P.fft2(a,b,16);P.fft2(a,b,16,true);
 for(let i=0;i<a.length;i++)assert.ok(Math.hypot(re[i]-a[i],im[i]-b[i])<1e-12);
 assert.throws(()=>P.fft2(a,b,15));
});
test("A finite pupil passes the unscattered reference, removes a high transverse frequency and preserves DC",()=>{
 const size=128,pitch=1;
 const re=Float64Array.from({length:size*size},(_,i)=>.1+.2*(-1)**i),im=re.map(()=>.2);
 P.fft2(re,im,size);
 for(const f of [-5,0,10]){
   const r=P.camera({re,im,size,pitch},.4,f);
   near(r.summary.minimum,1.25);near(r.summary.maximum,1.25);
 }
 assert.throws(()=>P.camera({re,im,size,pitch},.9,0));
});
test("Explicit Wang mode reproduces the legacy solver and both propagation branches respond to screening",()=>{
 const p={A:3,B:2,fs:200,ps:10,end:310,nt:6,tail:0,dr:.4,dz:2,outer:85,vector:false};
 for(const both of [false,true]){
   const options={...p,bidirectional:both,selfConsistent:both};
   const fixed=M.solve(options).summary;
   const wang=M.solve({...options,plasma:{mode:"wang"}}).summary;
   const dense=M.solve({...options,plasma:{mode:"dynamic"}}).summary;
   near(wang.absorbed_nJ,fixed.absorbed_nJ,1e-5);near(wang.Tmax_K,fixed.Tmax_K,1e-6);
   assert.ok(dense.balance<1e-6&&dense.residual<1e-6);
   assert.ok(Math.abs(dense.absorbed_nJ-fixed.absorbed_nJ)>1e-6);
   if(both)assert.ok(dense.defect<1e-6&&dense.reflected_pJ>0);
 }
});
test("Detached CLI exports a plasma curve with no repository dependencies and rejects misspelled input",t=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),"MOS 2.15 зонд "));
 t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
 const file=path.join(dir,"MOS-Solve.cjs");
 fs.copyFileSync(path.resolve(__dirname,"../MOS-Solve.cjs"),file);
 const call=(json,name)=>spawnSync(process.execPath,[file,"plasma",json,name],{cwd:dir,encoding:"utf8",timeout:30000});
 const src=path.resolve(__dirname,"../examples/plasma35.json");
 const run=call(src,"слой");
 assert.equal(run.status,0,run.stderr);
 const val=JSON.parse(run.stdout);
 near(val.mass,S.state(S.calculator(),2.85e20).mass);
 assert.equal(fs.readFileSync(path.join(dir,"слой","optics.csv"),"utf8").trim().split(/\r?\n/).length,302);
 assert.notEqual(call(src,"слой").status,0);
 fs.writeFileSync(path.join(dir,"bad.json"),'{"density_cm3":1e19,"epsilon":0}');
 assert.notEqual(call("bad.json","bad").status,0);
 assert.equal(fs.existsSync(path.join(dir,"bad")),false);
});
