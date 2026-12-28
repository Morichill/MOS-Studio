/* Observables are not interchangeable. No optical observation is used to
   estimate electrically active Nt. See data/README.md for provenance. */
(function(root){
"use strict";
const sites=[
 {width_ps:.8,probability:.4,hits:4,sites:10},
 {width_ps:5,probability:.5,hits:null,sites:null},
 {width_ps:8,probability:.6,hits:null,sites:null},
 {width_ps:10,probability:.95,hits:null,sites:null}
];
// Wang et al. PRResearch 2, 033023 (2020), Fig. 7, approximate marker centres.
// Where no mark was detected, the limiting test energy IS NOT a threshold.
const contrast=[
 [.0013,.96,null,null,2.91],[.0033,.378,null,null,2.91],
 [.0075,.209,.143,.156,null],[.017,.118,.053,.063,null],
 [.050,.083,.078,.075,null],[.110,.071,.090,.083,null]
].map(([ratio,pre_uJ,post_uJ,coincident_uJ,no_mark_up_to_uJ])=>({
 ratio,pre_uJ,post_uJ,coincident_uJ,no_mark_up_to_uJ,
 limit_ratio:no_mark_up_to_uJ?(ratio<.002?.00127:.00285):null
}));
// Wang et al. Nature Communications (2025), Figs. 2–4.
// The threshold energy is that of the writing (ps) component alone.
const seeds=[0,5].map((shift_um,i)=>({
 seed_fs:200,write_ps:10,delay_ps:20,shift_um,threshold_ps_nJ:i?67:220,NA:.85,lambda_nm:1550
}));
function wilson(k,n){
 if(!Number.isInteger(k)||!Number.isInteger(n)||n<=0||k<0||k>n)throw RangeError("Некорректное число событий.");
 const z=1.95996398454,p=k/n,d=1+z*z/n,mid=(p+z*z/(2*n))/d,w=z/d*Math.sqrt((p*(1-p)+z*z/(4*n))/n);
 return [Math.max(0,mid-w),Math.min(1,mid+w)];
}
function fraction(c,t,ts){return c*ts/(t+c*ts)}
// Fit single shot data, or cumulative G without recovery. Equal weights
// in transformed density, fixed Ns. Invalid fits are never clipped.
function fit(data,ns){
 if(!Number.isFinite(ns)||ns<=0||ns>1e22||data.length<2)throw Error("Нужны Nₛ > 0 и минимум две пары.");
 let xy=0,xx=0;
 for(const [g,n] of data){
   if(!Number.isFinite(g)||g<=0||g>1e30||!Number.isFinite(n)||n<0||n>=ns)throw Error("Требуется 0 < G ≤ 10³⁰ и 0 ≤ ΔNₜ < Nₛ.");
   xy-=g*ns*Math.log1p(-n/ns);xx+=g*g;
 }
 const y=xy/xx;
 if(!Number.isFinite(y)||y<0||y>1)throw Error("Оценка Y вне [0, 1]. Проверьте единицы, насыщение и фон.");
 const points=data.map(([G_cm3,Nt_cm3])=>{
   const fit_cm3=-ns*Math.expm1(-y*G_cm3/ns);
   return {G_cm3,Nt_cm3,fit_cm3,error_cm3:fit_cm3-Nt_cm3,ceiling_cm3:ns,Y:y};
 }).sort((a,b)=>a.G_cm3-b.G_cm3);
 return {y,points,rms:Math.sqrt(points.reduce((s,t)=>s+t.error_cm3**2,0)/points.length)};
}
// Fig. 3b marker centres (PMC image, 792 x 414 px). The text separately
// states 220 nJ for overlap. Preserve both observations without mixing them.
const focusSeries=[[384.5,68.5],[425.5,87.8],[454.5,109.3],[476.5,138.5],[493,143.5],[507.5,145],[520,138],[529,131],[538.8,111.7]]
 .map(([px,py])=>({px,py,shift_um:+((px-384.5)/24.15).toFixed(2),threshold_nJ:Math.round(50+(155-py)*150/85.6)}));
root.SiData={sites,contrast,seeds,focusSeries,wilson,fraction,fit};
if(typeof module!=="undefined")module.exports=root.SiData;
})(globalThis);
