"use strict";
// Occupation, neutrality and SRH recombination. Densities in 10^15 cm^-3.
// Adjacent transitions share the SAME populations in the charge, Born and
// recombination calculations. Thermal emission obeys detailed balance.
const scale=1e15,ni=1e-5,theta=8.617333262145e-5*300;
const levels=Object.freeze({
 VO:[0,-.17],VOH:[0,-.32],V2:[1,.20,-.42,-.23],V2O:[1,.23,-.46,-.20]
});
function species(c){
 function build(name){
   // Optional amphoteric VOH branch. Preserve the earlier, single-level
   // 2.21 reference for input files without independent VOH cross sections.
   const both=name==="VOH"&&c.vohN_cm2!==undefined;
   const cn=(both?c.vohN_cm2:c.sigmaN_cm2)*1e7*scale;
   const cp=(both?c.vohP_cm2:c.sigmaP_cm2)*1e7*scale;
   const [start,...energies]=name==="VO2star"?[0,-.05]:both?[1,.28,-.32]:levels[name];
   const transitions=energies.map(E=>{
     const n1=E<0?2.8e4*Math.exp(E/theta):ni*ni/(1.04e4*Math.exp(-E/theta));
     return {n1,p1:ni*ni/n1};
   });
   // P_{j+1}/P_j = (c_n n + c_p p1)/(c_n n1 + c_p p).
   // The common normalization cancels in all three moments.
   function moments(n,p){
     let a=1,m=start,w=m*m,r=0,b=1,z=start;
     if(cn===0&&cp===0)return {charge:0,z2:0,loss:0};
     for(const {n1,p1} of transitions){
       const den=cn*n1+cp*p;
       r+=b*cn*cp/den;
       b*=(cn*n+cp*p1)/den;
       z--;a+=b;m+=z*b;w+=z*z*b;
     }
     return {charge:m/a,z2:w/a,loss:r/a};
   }
   return {name,moments,transitions};
 }
 const second=c.vo2StarFraction!==undefined?"VO2star":c.species==="VO"?"VOH":"V2O";
 return [build(c.species),build(second)];
}
function site(defs,parent,product,ND){
 const A=parent/scale,B=product/scale;
 const [a,b]=defs;
 function evaluate(n,p){
   const x=a.moments(n,p),y=b.moments(n,p);
   return {charge:A*x.charge+B*y.charge,z2:A*x.z2+B*y.z2,loss:A*x.loss+B*y.loss};
 }
 function root(p){
   // Charge is nonincreasing with n at fixed p and along np=ni².
   let lo=0,hi=ND+(p??ni)+2*(A+B);
   for(let j=0;j<56;j++){
     const n=(lo+hi)*.5,h=p??ni*ni/n;
     if(n>=ND+h+evaluate(n,h).charge)hi=n;else lo=n;
   }
   return .5*(lo+hi);
 }
 const n0=root(null),p0=ni*ni/n0;
 return {evaluate,root,n0,p0};
}
const floor=1e-8;
// Local monotone Hermite interpolation in log(1+Δp/p*). Only the corrections
// to the neutral host are tabulated, so net recombination vanishes at Δp=0.
function slopes(y){
 const s=new Float64Array(y.length);
 for(let i=1;i<y.length-1;i++){
   const a=y[i]-y[i-1],b=y[i+1]-y[i];
   s[i]=a*b>0?2*a*b/(a+b):0;
 }
 s[0]=y[1]-y[0];s[s.length-1]=y.at(-1)-y.at(-2);
 return s;
}
function make(c,s,tab,{indices,dx,don,rate,mn,mp,lambda},options={}){
 const defs=species(c),n=dx.length,vec=()=>new Float64Array(n);
 const divisions=options.divisions??[10,20,40][c.quality-1];
 const factor=divisions/Math.LN10,size=14*divisions+1;
 const latticeN=mn.slice(),latticeP=mp.slice();
 const ne=vec(),ph=vec(),np=vec(),dnp=vec(),halfDen=vec(),dHalfDen=vec(),
       fraction=vec(),dFraction=vec(),reco=vec(),dReco=vec(),eqN=vec(),eqP=vec();
 function inspect(i,n,p){
   const {D,defects}=sites[i];
   const {charge,z2,loss}=defects?defects.evaluate(n,p):{charge:0,z2:0,loss:0};
   const {invN,invP}=z2&&!options.noScatter?tab.excessInverse(n*scale,p*scale,D*scale,z2*scale):{invN:0,invP:0};
   return {charge,z2,loss:options.noCapture?0:loss,muN:1/(1/latticeN[i]+invN),muP:1/(1/latticeP[i]+invP)};
 }
 const sites=indices.map((k,i)=>{
   const A=s.parent[k],B=c.vo2StarFraction!==undefined?s.product[k]*c.vo2StarFraction:
     c.species==="VO"?s.hydrogenated[k]:s.product[k];
   const D=don[i],defects=A+B>1?site(defs,A,B,D):null;
   eqN[i]=defects?.n0??(D+Math.sqrt(D*D+4*ni*ni))/2;
   eqP[i]=ni*ni/eqN[i];
   return {D,defects};
 });
 for(const [i,t] of sites.entries()){
   if(!t.defects)continue;
   const values=Array.from({length:4},()=>new Float64Array(size));
   for(let j=0;j<size;j++){
     const x=floor*Math.expm1(j/factor),p=eqP[i]+x,n=j?t.defects.root(p):eqN[i];
     const r=inspect(i,n,p);
     values[0][j]=j?r.charge-(eqN[i]-t.D-eqP[i]):0;
     values[1][j]=r.muN;values[2][j]=r.muP;values[3][j]=r.loss;
   }
   t.values=values;t.slopes=values.map(slopes);
 }
 const v=new Float64Array(4),d=new Float64Array(4);
 function fill(x){
   for(let i=0;i<n;i++){
     const a=x[i],t=sites[i],p=ph[i]=eqP[i]+a;
     if(!t.defects){
       v[0]=v[3]=0;v[1]=latticeN[i];v[2]=latticeP[i];d.fill(0);
     }else{
       const u=factor*Math.log1p(a/floor),j=Math.floor(u);
       if(j<0||j>=size-1)throw Error("Концентрация вне диапазона таблицы ловушек.");
       const f=u-j,g=1-f,h=f*f*(3-2*f),dh=6*f*g,du=factor/(a+floor);
       for(let k=0;k<4;k++){
         const y=t.values[k],m=t.slopes[k],b=y[j+1]-y[j];
         v[k]=y[j]+b*h+f*g*(g*m[j]-f*m[j+1]);
         d[k]=(b*dh+g*(1-3*f)*m[j]+f*(3*f-2)*m[j+1])*du;
       }
     }
     const e=ne[i]=eqN[i]+a+v[0],de=1+d[0],N=mn[i]=v[1],P=mp[i]=v[2];
     const product=np[i]=a*e+eqP[i]*(a+v[0]);
     const dp=dnp[i]=e+p*de,A=rate[i]/(e+lambda*p);
     reco[i]=product*(A+v[3]);
     dReco[i]=dp*(A+v[3])+product*(d[3]-A*(de+lambda)/(e+lambda*p));
     halfDen[i]=.5*dx[i]*(e/P+p/N);
     dHalfDen[i]=.5*dx[i]*((de-e*d[2]/P)/P+(1-p*d[1]/N)/N);
     const sum=N*e+P*p;
     fraction[i]=P*p/sum;
     dFraction[i]=((P+p*d[2])*N*e-P*p*(N*de+e*d[1]))/(sum*sum);
   }
 }
 return {fill,inspect,ne,ph,np,dnp,halfDen,dHalfDen,fraction,dFraction,reco,dReco,eqN,eqP};
}
module.exports={levels,species,site,make,scale,ni};
