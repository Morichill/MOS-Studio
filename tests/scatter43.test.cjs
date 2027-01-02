"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const S=require("../src/scatter43.js"),C=require("../src/centres42.js");
const tools=require("../tools/scatter43.cjs"),read=require("../tools/study-table.cjs");
const D=S.defaults;
const device=read("oxygen43-metrics"),initial=device.find(t=>t.state==="before").VO;
const {VO:vo,VO2:vo2}=device.find(t=>t.state==="both");
const context={initial,vo,vo2},pi=Math.PI;
function near(x,y,eps=1e-8,scale=1){
 assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=eps*Math.max(scale,Math.abs(y)),x+" vs "+y);
}
test("scatter43: the zero-energy limit is the selected s-wave length without a bound state",()=>{
 for(const a of [0,1e-10,.02,.2,.3,.5,1.3,2]){
   const b=S.crossSection(0,a);
   near(b.partial_nm2,4*pi*a*a,1e-14);
   assert.ok(b.u>=0&&b.u<pi/2);
   if(a>.001)near(Math.tan(b.u)/b.u,1+a/D.radius_nm,1e-13);
   near(S.crossSection(1e-6,a).partial_nm2,b.partial_nm2,1e-10);
 }
});
test("scatter43: independent analytic s-wave phases and angular Born quadrature",()=>{
 const R=D.radius_nm;
 for(const k of [.1,.5,1,2.4,4]){
   const row=S.crossSection(k,.456,R,0);
   const x=k*R,y=Math.hypot(x,row.u);
   const delta=Math.atan2(x*Math.sin(y),y*Math.cos(y))-x;
   near(row.partial_nm2,4*pi*Math.sin(delta)**2/(k*k),1e-12);
   let area=0;
   for(let j=0;j<8000;j++){
     const t=(j+.5)/8000,z=2*x*Math.sqrt(t);
     const f=R*row.u**2*(Math.sin(z)-z*Math.cos(z))/z**3;
     area+=8*pi*t*f*f/8000;
   }
   near(area,row.born_nm2,2e-8,.001);
 }
});
test("scatter43: l=0..4 transport agrees with direct scattering-amplitude integration",()=>{
 // Independent upward Bessel recurrence, only used for x >= 1.0.
 function spherical(t){
   const f=[Math.sin(t)/t,Math.sin(t)/(t*t)-Math.cos(t)/t];
   const g=[-Math.cos(t)/t,-Math.cos(t)/(t*t)-Math.sin(t)/t];
   for(let l=1;l<5;l++)for(const a of [f,g])a.push((2*l+1)*a[l]/t-a[l-1]);
   return {f,g};
 }
 for(const k of [3.4,4]){
   const R=.32,x=k*R,row=S.crossSection(k,.535,R,4),y=Math.hypot(x,row.u);
   const {f,g}=spherical(x),j=spherical(y).f;
   const d=[];
   for(let l=0;l<=4;l++){
     const a=y*j[l+1]/j[l];
     d.push(Math.atan2(a*f[l]-x*f[l+1],a*g[l]-x*g[l+1]));
   }
   let total=0;
   for(let i=0;i<6000;i++){
     const z=2*(i+.5)/6000-1;
     const P=[1,z];
     for(let l=1;l<4;l++)P.push(((2*l+1)*z*P[l]-l*P[l-1])/(l+1));
     let re=0,im=0;
     for(let l=0;l<5;l++){
       const w=(2*l+1)*P[l]*Math.sin(d[l])/k;
       re+=w*Math.cos(d[l]);im+=w*Math.sin(d[l]);
     }
     total+=4*pi*(1-z)*(re*re+im*im)/6000;
   }
   near(total,row.partial_nm2,1e-8);
 }
});
test("scatter43: weak wells approach the Born result, strong wells do not",()=>{
 for(const k of [.05,.4,1.3]){
   const weak=S.crossSection(k,1e-5),strong=S.crossSection(k,D.lengthP_nm);
   near(weak.partial_nm2/weak.born_nm2,1,.00011);
   assert.ok(strong.partial_nm2>5*strong.born_nm2);
 }
});
test("scatter43: same-composition control and zero neutral strength recover prior transport",()=>{
 const s=S.create();
 const no=s({initial,vo:initial});
 for(const key of Object.keys(no).filter(k=>k.includes("Ppm")))near(no[key],0,1e-15);
 assert.equal(no.criticalN_nm,-1);
 const dark=s({initial,vo:initial,vo2:.00174});
 assert.equal(dark.criticalScaleN,-1);
 assert.equal(dark.criticalScaleP,-1);
 const neutralFree=S.create({lengthN_nm:0,lengthP_nm:0})(context);
 for(const c of ["N","P"])near(neutralFree["corePpm"+c],neutralFree["wavePpm"+c],1e-14);
 const op=C.create({n_cm3:D.n_cm3,p_cm3:D.p_cm3}),a=op({vo:initial}),b=op({vo,vo2});
 const current=s(context);
 near(current.chargedFinal_cm3,b.charged_cm3);
 near(current.bornPpmN,1e6*(b.muN/a.muN-1));
 near(current.wavePpmP,1e6*(b.waveP/a.waveP-1));
});
test("scatter43: partially occupied VO2* returns charge and reduces the margin",()=>{
 const partial=S.create({vo2StarFraction:.25})(context);
 const all=S.create({vo2StarFraction:1})(context),clean=S.create()(context);
 near(partial.vo2StarIons_cm3,vo2*.25*all.vo2StarMinus);
 near(partial.chargedFinal_cm3,clean.chargedFinal_cm3+partial.vo2StarIons_cm3);
 assert.ok(all.corePpmN<partial.corePpmN&&partial.corePpmN<clean.corePpmN);
 const equivalent=S.create({vo2StarFraction:1,vo2Star_eV:.17})({initial,vo2:initial});
 near(equivalent.corePpmN,0,1e-10);
 near(equivalent.corePpmP,0,1e-10);
});
test("scatter43: loss of gain is bracketed separately for holes and electrons",()=>{
 const a=S.create()(context);
 for(const s of ["N","P"]){
   const threshold=a["criticalScale"+s],key="corePpm"+s;
   near(a["critical"+s+"_nm"],D["length"+s+"_nm"]*threshold);
   assert.ok(S.create({vo2Scale:threshold-.001})(context)[key]>0);
   assert.ok(S.create({vo2Scale:threshold+.001})(context)[key]<0);
 }
 const b=S.create({vo2Scale:2})(context);
 assert.ok(b.corePpmN>0&&b.corePpmP<0);
 const loss=S.create()({...context,extraNegative:1e14});
 assert.equal(loss.criticalScaleN,-1);
 assert.ok(loss.corePpmN<0);
});
test("scatter43: sensitivity to the sign of additional defects, all thresholds close",()=>{
 const calc=S.create();
 for(const r of read("scatterLimits43",6)){
   const key=r.hole?"corePpmP":"corePpmN";
   near(calc({...context,[r.species]:r.threshold_cm3})[key],0,1e-6);
 }
 const pos=calc({...context,extraPositive:1e12}),neg=calc({...context,extraNegative:1e12});
 near(pos.bornPpmN,neg.bornPpmN);
 assert.ok(pos.corePpmN<neg.corePpmN&&pos.corePpmP>neg.corePpmP);
});
test("scatter43: independent Coulomb and well rates checked before energy averaging",()=>{
 const archive=read("scatterDirect43",(4+device.length)*14);
 for(const [i,t] of tools.direct().entries()){
   near(t.directPpm,archive[i].directPpm,5e-8);
   near(t.directCritical,archive[i].directCritical,5e-8);
   assert.ok(Math.abs(t.directCritical-t.coreCritical)<.0013);
   const state=device.find(r=>r.state===t.name);
   if(t.scale===1&&state){
     near(t.corePpm,state[t.hole?"corePpmP":"corePpmN"],1e-8);
     assert.ok(Math.abs(t.errorPpm)<.013);
     if(t.name==="before")assert.equal(t.before,t.after);
   }
   assert.ok(Math.abs(t.errorPpm)<.41);
   if(t.scale===1&&t.name.startsWith("dry"))assert.ok(Math.abs(t.errorPpm)<.014);
 }
});
test("scatter43: angular and energy refinement preserve the nominal solution",()=>{
 const base=S.create()(context),fine=S.create({lmax:8,order:24})(context);
 for(const key of ["criticalScaleN","criticalScaleP","corePpmN","corePpmP"])near(base[key],fine[key],2e-6);
});
test("scatter43: archived composition replay preserves 2.22, including a sign reversal on grid 3",()=>{
 const archive=read("scatterReplay43",21);
 for(const [j,t] of tools.replay().entries()){
   for(const c of ["corePpmN","corePpmP","wavePpmN","criticalScaleN"])near(t[c],archive[j][c],1e-7);
 }
 const loss=archive.find(t=>t.name==="yield54-3-1e-11");
 assert.ok(loss.wavePpmN>0&&loss.corePpmN<0);
});
test("scatter43: isolated-vacancy temperature holdouts and concentration scaling",()=>{
 const rows=tools.lu();
 for(const r of rows){
   assert.ok(Math.abs(r.fitErrorN_pct)<3.06&&Math.abs(r.fitErrorP_pct)<5.26);
   if(r.temperature===100)near(r.fitN,r.luN,1e-9);
   const double=S.freeVacancy(r.temperature,r.neutral_cm3*2);
   near(2*double.partialP,r.partialP,1e-12);
 }
});
test("scatter43: invalid cross sections, energy, mesh and concentrations are rejected",()=>{
 for(const o of [null,5,"",[],{lengthN_nm:Infinity},{lmax:3.1},{vo2Scale:4.01},{order:2},
  {vo2Star_eV:0},{vo2StarP_cm2:-2},{vo2StarFraction:1.1},{bad:0}])assert.throws(()=>S.create(o));
 const f=S.create();
 for(const p of [{vo:-1},{vo2:"1"},{extraNegative:NaN},{initial:Infinity},{extra:1}])assert.throws(()=>f(p));
 assert.throws(()=>S.crossSection(-1,2));
 assert.throws(()=>S.freeVacancy(40,1e15));
});
