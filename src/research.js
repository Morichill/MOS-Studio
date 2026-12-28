/* MOS Studio 2.1 | Benchmarks and empirical calibrations.
   Published observables keep their original dimensions and provenance.
   No electrical trap density is inferred directly from an etch-pit count. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js"),P=root.Plasma||require("./plasma.js"),D=root.Device||require("./device.js");
// Ma et al. IEICE ELEX 21 (2024) 20240296, Sec. 4.1. Middle points withheld.
// Additional points digitized from Fig. 2(a), 300..10000 ns by columns.
const maTau=[300,500,1000,3000,10000],maV=[8.25,5.80,4.15,2.83,2.50];
const maExtra=[{J:200,x:[569,492,432,390,376]},{J:300,x:[626,540,468,419,401]}];
// Dang et al. Energy Procedia 55 (2014) Table 1, all means on three wafers.
// Fluence J/cm², dislocation density and reported +/- in 1e6 cm^-2.
const dang=[[.48,4,1],[.63,7,2],[.72,7,1],[.96,10,2],[1.43,13,1]];
// Ametowobla (2010), series A, Fig 6.5 p.78. Marker heights from the 2250px rendering, crop y=435.
const cycles=[0,1,2,4,8,16,20],yPx=[269,307,304,329,335,335,370];
const life=cycles.map((N,i)=>[N,Math.round(10**(1+4*(451.5-yPx[i])/(451.5-29)))]);
// Ametowobla (2010), Fig. 6.1, p.75, fixed excess near 5e15 / cm3.
// 3400px rendering, crop (330,625), x=633. Omit the nearly overlapping 0.3* control.
// The 2.8 point is destructive and never used to fit/interpolate.
const fluencePx=[[0,101],[.9,114],[1.5,124],[1.9,141],[2.4,171],[2.8,275]];
const fluence=fluencePx.map(([x,y])=>[x,Math.round(10**(3-(y-38.5)/214.65))]);
function fitFluence(){
 const fit=fitLife(fluence.slice(0,-1)),ref=fit.ref,last=fluence.at(-1),rate=F=>{
   if(!(F>=.9&&F<=2.4))throw Error("Флюенс для серии F должен быть от 0,9 до 2,4 Дж/см². Испарение исключено.");
   return fit.A*F**fit.b;
 };
 const table=fit.table.map(({N,...r})=>({F_J_cm2:N,...r,role:N?"fit":"reference"}));
 table.push({F_J_cm2:last[0],tau_us:last[1],excess_s:1e6*(1/last[1]-1/ref),fit_us:null,fit_s:null,LOO_us:null,role:"evaporation"});
 return {...fit,table,rate};
}
// Thorstensen & Foss, Energy Procedia 38 (2013), section 4.1. Censored depths.
const etch=[{lambda_nm:343,width_ps:3,F_J_cm2:2.1,lower_nm:70,upper_nm:130,kind:"bracket"},
 {lambda_nm:515,width_ps:3,F_J_cm2:1.2,lower_nm:120,upper_nm:240,kind:"bracket"},
 {lambda_nm:1030,width_ps:3,F_J_cm2:.86,lower_nm:null,upper_nm:210,kind:"upper"},
 {lambda_nm:532,width_ps:100000,F_J_cm2:20,lower_nm:1800,upper_nm:2700,kind:"external"}];
const rms=a=>Math.sqrt(a.reduce((s,v)=>s+v*v,0)/a.length);
function fitPits(rows=dang){
 if(rows.length<3||rows.some(([F,D,s])=>!(F>0&&D>0&&s>0))||new Set(rows.map(v=>v[0])).size<3)throw Error("Нужны три или более различных положительных флюенса, плотности и веса.");
 const solve=a=>{
   function at(b){
     let S=0,T=0;
     for(const [x,y,s] of a){let f=x**b;S+=f*y/s**2;T+=f*f/s**2}
     const A=S/T,chi=a.reduce((s,[x,y,e])=>s+((y-A*x**b)/e)**2,0);
     return {A,b,chi};
   }
   let l=0,h=8;
   for(let i=0;i<80;i++){
     let s=l+(h-l)/3,t=h-(h-l)/3;
     if(at(s).chi>at(t).chi)l=s;else h=t;
   }
   const fit=at((l+h)*.5);
   if(fit.b<1e-6||fit.b>7.999999||!Number.isFinite(fit.A))throw Error("Модель роста вне допустимой области.");
   return fit;
 };
 const fit=solve(rows),{A,b}=fit;
 const table=rows.map(([F,y,s],i)=>{
    const alt=solve(rows.filter((_,j)=>i!==j));
    return {F_J_cm2:F,measured_Mcm2:y,plusminus_Mcm2:s,fit_Mcm2:A*F**b,residual_Mcm2:A*F**b-y,withoutPoint:alt.A*F**alt.b};
 });
 const lo=Math.min(...rows.map(v=>v[0])),hi=Math.max(...rows.map(v=>v[0]));
 const predict=F=>{if(!(F>=lo&&F<=hi))throw Error("Флюенс вне экспериментального интервала.");return A*F**b*1e6};
 return {...fit,lo,hi,table,predict,rmse:rms(table.map(v=>v.residual_Mcm2)),cv:rms(table.map(v=>v.withoutPoint-v.measured_Mcm2))};
}
function fitLife(rows=life){
 const ref=rows[0][1],a=rows.slice(1).map(([N,t])=>[N,1e6*(1/t-1/ref)]);
 if(rows[0][0]!==0||!(ref>0)||a.length<3||a.some(([x,y])=>!(x>0&&y>0)))throw Error("Требуются контроль N=0 и три времени меньше контрольного.");
 function law(r){
   let X=0,Y=0,XX=0,XY=0;
   for(const [x,y] of r){let u=Math.log(x),v=Math.log(y);X+=u;Y+=v;XX+=u*u;XY+=u*v}
   const b=(r.length*XY-X*Y)/(r.length*XX-X*X);
   if(!Number.isFinite(b)||b<=0)throw Error("Невозможно определить положительный показатель накопления.");
   return {b,A:Math.exp((Y-b*X)/r.length)};
 }
 const {A,b}=law(a);
 const max=Math.max(...a.map(v=>v[0]));
 const rate=N=>{if(!(N>=1&&N<=max))throw Error("Число циклов вне экспериментального диапазона.");return A*N**b};
 const table=rows.map(([N,t],i)=>{
  const alt=i?law(a.filter((_,j)=>j!==i-1)):null;
  return {N,tau_us:t,fit_us:1e6/(1e6/ref+A*N**b),excess_s:1e6*(1/t-1/ref),fit_s:A*N**b,LOO_us:i?1e6/(1e6/ref+alt.A*N**alt.b):null};
 });
 return {A,b,rate,ref,table,rmse:rms(table.slice(1).map(v=>v.fit_us-v.tau_us)),cv:rms(table.slice(1).map(v=>v.LOO_us-v.tau_us))};
}
function geometry(p){L.validate(p);return L.mesh(p,L.beam(p))}
function runAt(p,tau=p.tau,J=p.jTest){
 const v={...p,tau,jTest:J},g=geometry(v),zero=L.vec(g.nz);
 const bulk=v.solver==="fv"?P.base(v,g,zero):D.makeBase(v,g,zero);
 const r=v.solver==="fv"?bulk.at(J):null;
 const U=r?r.v:bulk.drop(J);
 const s={T:v.T0,mu:v.mu,Vt:D.gate(v).Vt,bulk:{drop:()=>U}};
 const V=D.voltage(v,s,v.vg,J);
 if(!Number.isFinite(V))throw Error("Тестовая плотность тока превышает предел канала.");
 return {U,V,drift:r?r.vd:U,buffer:r?r.vf:0,other:V-U,low:r?r.lowFraction:bulk.lowFraction,
  iter:r?.iter,err:r?.err??bulk.check,Q:r?r.Q*1e6:bulk.stored*J*1e6,n:g.nz,
  minP:r?Math.min(...r.x)*1e15:Math.min(...bulk.y)*J*1e-6};
}
// Two-endpoint inverse problem. No data for interior lifetimes enter fitMa.
function fitMa(v=L.preset("power")){
 const p={...v,solver:"fv",jTest:100,vJ:.72},evalAt=k=>{
  const q={...p,srhRatio:k};
  const a=runAt(q,300).V,b=runAt(q,10000).V;
  return {diff:a-b-(8.25-2.50),vJ:p.vJ+2.50-b};
 };
 let l=0,h=40;
 if(evalAt(l).diff*evalAt(h).diff>0)throw Error("Контрольные точки не ограничивают корень по τₙ/τₚ.");
 for(let i=0;i<39;i++){const m=(l+h)*.5;if(evalAt(m).diff>0)l=m;else h=m}
 const k=(l+h)/2,j=evalAt(k).vJ;
 const slope=(8.25-2.50)/(1/.3-1/10),offset=2.50-slope/10;
 return {srhRatio:k,vJ:j,slope,offset};
}
function compare(p=L.preset("power")){
 const old={...L.preset("igbt"),energy:0,depth:316,jTest:100};
 const fit=fitMa(),q={...L.preset("power"),...{srhRatio:fit.srhRatio,vJ:fit.vJ}};
 const rows=maTau.map((t,i)=>{
   const v=runAt(p,t,100),c=runAt(q,t,100),m=maV[i];
   const reduced=fit.offset+fit.slope*1e3/t;
   return {tau_ns:t,role:i===0||i===4?"anchor":"check",tcad_V:m,v20_V:runAt(old,t).V,oldGeometry_V:runAt({...old,ND:1.2e13,tox:120},t).V,
    balanced_V:runAt({...q,srhRatio:1,vJ:.72},t).V,
    calibrated_V:c.V,reduced_V:reduced,current_V:v.V,error_V:v.V-m,delta_pct:100*(v.V/m-1),
    drift_V:v.drift,FS_V:v.buffer,other_V:v.other,low_pct:v.low*100,q_uCcm2:v.Q,flux_error:v.err};
 });
 const subset=rows.slice(1,4);
 const scores=Object.fromEntries(["v20_V","oldGeometry_V","balanced_V","calibrated_V","reduced_V","current_V"].map(k=>[k,rms(subset.map(a=>a[k]-a.tcad_V))]));
 return {fit,rows,scores};
}
function crossCheck(p=L.preset("power")){
 return maExtra.flatMap(({J,x})=>maTau.map((t,i)=>{
   const U=(x[i]-283)*30/(1107-283),v=runAt(p,t,J).V;
   return {tau_ns:t,J_Acm2:J,marker_px:x[i],TCAD_approx_V:U,calc_V:v,delta_V:v-U};
 }));
}
function ownSeries(raw){
 if(!Array.isArray(raw)||raw.length<4||raw.length>200)throw Error("Нужны контроль и не менее трёх точек, всего до 200 строк.");
 const rows=raw.map(v=>v.slice()).sort((a,b)=>a[0]-b[0]);
 if(rows[0][0]!==0||rows.some(([f,t],i)=>!(f>=0&&f<=1e6&&t>0&&t<=1e10)||i&&(f===rows[i-1][0]||t>=rows[0][1])))throw Error("Укажите F = 0 и разные F > 0 с положительными τ меньше контрольного. Повторы усредните заранее.");
 const fit=fitLife(rows),lo=rows[1][0],hi=rows.at(-1)[0];
 const table=fit.table.map(({N,...r})=>({F_J_cm2:N,...r}));
 if(!Number.isFinite(fit.A)||fit.A<=0||table.some(v=>!Number.isFinite(v.fit_s)))throw Error("Диапазон данных не позволяет получить конечную оценку.");
 const rate=F=>{
   if(!(F>=lo&&F<=hi))throw Error("Флюенс вне вашей серии "+lo+"…"+hi+" Дж/см².");
   return fit.A*F**fit.b;
 };
 return {...fit,rows,table,lo,hi,rate};
}
// Explicit, optional transfer from a surface observable to a uniform local rate.
// The material parameters and the depth are user assumptions, not fitted here.
function layer(p,mode,x,d,input,kappa){
 if(!(p.type==="igbt"&&p.solver==="fv"))throw Error("Сначала откройте нелинейный IGBT.");
 let rate;
 if(mode==="pits"){
   if(!Number.isFinite(kappa)||kappa<=0)throw Error("Задайте κ > 0 из независимой оценки электрической активности.");
   rate=p.sigma*p.thvel*kappa*fitPits().predict(input)/(d*1e-4);
 }else if(mode==="custom"){
   const fit=ownSeries(p.calibData);
   rate=p.calibW*fit.rate(input)/(p.calibSides*d);
   p={...p,calibData:fit.rows,calibF:input};
 }else if(mode==="fluence"){
   rate=.03*fitFluence().rate(input)/(d*1e-4);
 }else if(mode==="life"){
   if(!Number.isInteger(input))throw Error("Введите целое число циклов 1…20.");
   rate=.015*fitLife().rate(input)/(d*1e-4);
 }else if(mode==="direct")rate=input;
 else throw Error("Нет такого режима слоя.");
 return L.validate({...p,damage:"addedRate",layerStart:x,layerThickness:d,layerRate:rate});
}
root.Research={ownSeries,fluencePx,fluence,fitFluence,layer,maTau,maV,maExtra,dang,life,etch,yPx,rms,fitPits,fitLife,runAt,fitMa,compare,crossCheck};
if(typeof module!=="undefined")module.exports=root.Research;
})(globalThis);

