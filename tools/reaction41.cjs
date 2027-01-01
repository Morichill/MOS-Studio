"use strict";
// Reproducible, approximate graph reads. Fig. 2a of PRB 72, 195207 at 2 px/pt,
// Fig. 4 at 2.2 px/pt (crop in PDF points: 25,45,20,370 L,B,R,T).
// Use the measured markers only, never the dotted exponential fit.
const K=require("../src/anneal41.js"),P=require("../src/passivate.js"),{write}=require("./study41.cjs");
const mean=x=>x.reduce((s,v)=>s+v,0)/x.length;
const rms=x=>Math.sqrt(mean(x.map(v=>v*v)));
const V2time=[
 [205,[[240,346],[690,358],[1140,376],[1590,396],[2040,419],[2490,427],[2940,449],[3540,478],[4200,500]]],
 [225,[[150,359],[300,390],[450,405],[600,437],[750,466],[900,484],[1050,535],[1200,576]]],
 [245,[[60,372],[120,402],[180,431],[240,476],[300,533],[360,586]]],
 [265,[[20,373],[40,396],[60,439],[80,476],[100,534],[120,561]]]
];
function mikelsen(){
 const minutes=[0,7,14,21,28,35,42,49,56,112];
 const v=[164,229.3,282.7,299.6,333.4,341.8,362.9,382.1,405.3,430.2];
 const x=[430.3,364.4,313.3,293.2,264.5,254.5,235,219.1,199.8,180.5];
 const n=y=>Math.max(0,(430.4-y)*5e11/(430.4-120.8)),N0=n(v[0]);
 const O=2.5e17;
 const trace=minutes.map((t,i)=>{
   const lost=K.reacted(N0,O,K.rates(558.15,"V2").k2*t*60);
   return {minutes:t,yV2_px:v[i],yX_px:x[i],V2_DLTS_cm3:n(v[i]),X_DLTS_cm3:n(x[i]),
     V2_model_cm3:N0-lost,X_model_cm3:lost,observed_sum_ratio:(n(v[i])+n(x[i]))/N0};
 });
 const decay=[],fits=[];
 for(const [C,samples] of [...V2time,[285,minutes.slice(1,-1).map((t,i)=>[t,v[i+1]])]]){
   const series=samples.map(([min,y])=>{
     const measured=C===285?n(y)/N0:10**((337.4-y)/(568-337.4));
     const rate=O*K.rates(C+273.15,"V2").k2;
     const pred=Math.exp(-rate*60*min);
     const row={T_C:C,minutes:min,figure:C===285?"2a":"4",y_px:y,measured,pred,error:pred-measured};
     decay.push(row);return row;
   });
   // The final few percent are not used in the log-linear regression because
   // of the finite DLTS background. They remain in the linear-scale residuals.
   const used=series.filter(a=>a.measured>.1);
   const fit=-mean(used.map(a=>a.minutes*Math.log(a.measured)))/(60*mean(used.map(a=>a.minutes**2)));
   fits.push({T_C:C,points:series.length,used:used.length,fit_s:fit,rate_s:O*K.rates(C+273.15,"V2").k2,
     rmse:rms(series.map(a=>a.error))});
 }
 for(const row of fits){
   const other=fits.filter(v=>v!==row),inv=v=>1/(K.kB*(v.T_C+273.15));
   const u=mean(other.map(inv)),b=mean(other.map(a=>Math.log(a.fit_s)));
   const Ea=-mean(other.map(v=>(inv(v)-u)*Math.log(v.fit_s)))/mean(other.map(v=>(inv(v)-u)**2));
   row.Ea_loo_eV=Ea;row.holdout_s=Math.exp(b-Ea*(inv(row)-u));row.loo_pct=100*(row.holdout_s/row.fit_s-1);
 }
 return {trace,decay,fits};
}
// PRB 64,195211, Fig. 10 (crop 78,590,305,55 at 4.5 px/pt); 0 and
// 6e-2 correspond to y=628 and 27. Ignore unresolved early overlapping markers.
const VOtime=[
 [220,[[100,338,460],[150,356,459],[300,395,436],[800,435,419],[1200,444,417],[1500,448,420]],77],
 [250,[[100,459,426],[200,471,430],[400,492,446],[700,518,455],[2000,550,459]],101]
];
// Fig. 11: graphical envelope of the authors' VO(x) after 200 °C,
// rescaled by 1/0.4. This is a proxy for the unreported initial shape.
// Reconstruct lost parent up to the observed 200°C VOH population.
const profile=[
 [0,.12],[.5,.14],[1,.16],[1.5,.22],[1.8,.26],[2,.4],[2.2,.56],[2.5,.68],
 [2.7,.95],[2.9,1.18],[3.1,1.59],[3.2,1.78],[3.3,2.02],[3.4,2.02],[3.5,1.68],
 [3.6,1.2],[3.7,.65],[3.8,.15],[3.9,.01],[4,0],[351,0]
];
// Dashed 200°C and open circles 250°C, NOT the square simulation markers.
// Crop (327,592,55,55) at 4.5 px/pt. x ticks 248,471,694,917; y 524,322,120.
const depthRead=[[1.45,.07,.04],[1.7,.17,.04],[1.87,.20,.06],[2.2,.265,.11],
 [2.4,.30,.20],[2.55,.33,.37],[2.7,.36,.60],[2.85,.40,.88],[3,.43,1.20],
 [3.1,.45,1.34],[3.2,.46,1.46],[3.3,.48,1.56],[3.4,.46,1.42],[3.5,.37,1.08],
 [3.6,.26,.67],[3.7,.18,.43],[3.75,.13,.32],[3.85,.04,.13]];
function lookup(x,points,column){
 if(x<=points[0][0])return points[0][column];
 const j=points.findIndex(a=>a[0]>=x);
 if(j<0)return points.at(-1)[column];
 const a=points[j-1],b=points[j];
 return a[column]+(b[column]-a[column])*(x-a[0])/(b[0]-a[0]);
}
function pellegrino({H=4.5e14,mult=1,quality=2,growth=.02}={}){
 const c=P.parse({oxygen_cm3:5e17,hydrogen_cm3:H,quality,center_um:3.3,sigma_um:.5});
 const g=K.grid(c);
 const hShape=[[0,0],...depthRead,[4,0],[351,0]];
 const density=x=>1e13*(lookup(x,profile,1)/.4+lookup(x,hShape,1))*mult;
 g.initial=g.x.map(x=>density(x));
 const integral=(a,w=0)=>a.reduce((s,y,i)=>s+y*g.dx[i]*(w?g.x[i]:1),0);
 const total=integral(g.initial),weighted=integral(g.initial,1);
 const traces=[];
 for(const [temp,markers,y0] of VOtime){
   const times=markers.map(m=>m[0]*60);
   const data={...c,bath_K:temp+273.15,seconds:times.at(-1)};
   K.bath(data,g,{outputs:times,growth,observe:(t,s)=>{
     const [minutes,yP,yH]=markers[times.indexOf(t)];
     const observed=y=>(628-y)/(628-y0);
     traces.push({T_C:temp,minutes,yP_px:yP,yH_px:yH,VO_DLTS:observed(yP),VOH_DLTS:observed(yH),
       VO:integral(s.parent)/total,VOH:integral(s.hydrogenated)/total,
       weightedVO:integral(s.parent,1)/weighted,weightedVOH:integral(s.hydrogenated,1)/weighted,
       VOsilent:integral(s.product)/total,VOH2:integral(s.dihydride)/total});
   }});
 }
 const depth=[];
 let s=null;
 for(const temp of [150,200,250]){
   s=K.bath({...c,bath_K:273.15+temp,seconds:1800},g,{growth,initial:s}).s;
   if(temp===150)continue;
   const pts=Array.from(g.x,(x,i)=>[x,s.hydrogenated[i]]);
   for(const a of depthRead)depth.push({T_C:temp,x_um:a[0],VOH_DLTS_cm3:a[temp===200?1:2]*1e13,
     VOH_model_cm3:lookup(a[0],pts,1),initial_cm3:density(a[0])});
 }
 const errors=[220,250].map(T_C=>{
   const t=traces.filter(a=>a.T_C===T_C);
   return {T_C,H_cm3:H,mult,quality,growth,initial_cm2:total*1e-4,rmseVO:rms(t.map(a=>a.VO-a.VO_DLTS)),
     rmseVOH:rms(t.map(a=>a.VOH-a.VOH_DLTS)),rmseWeightedVO:rms(t.map(a=>a.weightedVO-a.VO_DLTS)),
     rmseWeightedVOH:rms(t.map(a=>a.weightedVOH-a.VOH_DLTS))};
 });
 return {traces,depth,errors};
}
function run(){
 const x=mikelsen(),y=pellegrino();
 write("v2Growth41",x.trace);write("v2Decay41",x.decay);write("v2Rates41",x.fits);
 write("voKinetics41",y.traces);write("voProfiles41",y.depth);
 const controls=[{}, {H:0},{H:2.25e14},{H:9e14},{mult:.8},{mult:1.2},{quality:1,growth:.04},{quality:3,growth:.01}];
 write("voResiduals41",controls.flatMap(u=>pellegrino(u).errors));
 console.table(x.fits);console.table(y.errors);
}
if(require.main===module)run();
module.exports={mikelsen,pellegrino};
