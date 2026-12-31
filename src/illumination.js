"use strict";
// Weak-field illumination of the active Si cross-section. Lengths in the
// transfer calculation are nm, fluence in J/cm², energy at entrance in pJ.
const L=require("./physics.js"),J=require("./junction.js");
const {rule}=require("./screening.js");
const {pi,vec}=L,K=4*Math.LN2;
const pulse={energy_pJ:35,fwhm_ps:.43,waist_um:1.63,focus_um:.06,offset_um:0,shape:"gauss",order:3};
const bounds={energy_pJ:[0,1e5],fwhm_ps:[.1,10000],waist_um:[.15,500],focus_um:[-1500,1500],
  offset_um:[-500,500],order:[2,12]};
const shapes=["gauss","ring","super","flat","inverse"];
const defaults={...pulse,side:"back",lambda_nm:1550,transmission:.88,handle_um:40,cap_n:1,
  cap_k:0,oxide_n:1.45,alpha_cm:-1,beta_cm_GW:-1,delay_ps:20,quadrature:8,objective:"paraxial",pupilNA:.85,
  polarization:"circular",sphericalWaves:0,spectralNodes:1,angleOrder:24,radialSamples:32,interference:"wave"};
function settings(raw={}){
 if(!raw||typeof raw!=="object"||Array.isArray(raw))throw Error("Invalid light");
 const {second,...a}=raw;
 const p=J.checked(a,defaults,{...bounds,lambda_nm:[400,2100],transmission:[0,1],handle_um:[0,1500],
   cap_n:[.1,8],cap_k:[0,12],oxide_n:[1.2,3],alpha_cm:[-1,2e5],beta_cm_GW:[-1,50],
   delay_ps:[-1e6,1e6],quadrature:[4,32],pupilNA:[.05,.99],
   sphericalWaves:[-5,5],angleOrder:[12,128],radialSamples:[12,128]},
   {objective:["paraxial","vector"],polarization:["x","y","circular"],spectralNodes:[1,9,15,25],
    interference:["wave","rays"],shape:[...shapes,"gate"],side:["front","back"]},"light");
 if(!Number.isInteger(p.angleOrder)||!Number.isInteger(p.radialSamples)||!Number.isInteger(p.quadrature)||[p.alpha_cm,p.beta_cm_GW].some(x=>x<0&&x!==-1))throw Error("Invalid quadrature or absorption coefficient");
 if(p.side==="front"&&(p.cap_n!==1||p.cap_k!==0))throw Error("Use transmission for the front aperture");
 if(p.interference==="rays"&&p.objective==="vector")throw Error("The pupil requires a coherent layer solution");
 if(p.shape==="gate"&&(p.side!=="front"||p.objective==="vector"||second!==undefined||p.offset_um))
   throw Error("Uniform gate requires a single centred front exposure without a vector pupil");
 if(second!==undefined)p.second=J.checked(second,pulse,bounds,{shape:shapes},"second");
 return p;
}
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const power=a=>a[0]**2+a[1]**2;
const div=(a,b)=>mul(a,[b[0]/power(b),-b[1]/power(b)]);
function normal(n,u){
 if(u===0)return n;
 const a=n[0]**2-n[1]**2-u*u,b=2*n[0]*n[1];
 const r=Math.hypot(a,b),x=Math.sqrt(Math.max(0,(r+a)*.5));
 return [x,x?b/(2*x):Math.sqrt(Math.max(0,-a))];
}
// Tangential E. s and p admittances refer to the normal energy flux.
// u is transverse wavenumber in units of the vacuum wavenumber.
function transfer(p,g,l,o,u=0,tm=false){
 const front=l.side==="front",k=2*pi/l.lambda_nm,one=[1,0];
 const silicon=[o.n,o.alpha*1e-7/(2*k)],oxide=[l.oxide_n,0];
 function medium(n,d){
   const z=normal(n,u),y=tm&&u?div(mul(n,n),z):z;
   return {z,y,d};
 }
 const film=medium(silicon,g.thickness);
 const layers=[medium(oxide,p.oxide_nm),film];
 if(p.stack==="soi")layers.push(medium(oxide,p.box_nm));
 if(!front)layers.reverse();
 const n0=front?1:o.n,input=medium([n0,0],0),load=medium(front?silicon:[l.cap_n,l.cap_k],0);
 function phase(n,d){
   const b=Math.exp(-k*n[1]*d),x=k*n[0]*d;
   return [b*Math.cos(x),b*Math.sin(x)];
 }
 let r=[0,0],t=one;
 for(let j=layers.length;j>=0;j--){
   const a=j?layers[j-1].y:input.y,b=layers[j]?.y??load.y;
   const f=div(sub(a,b),add(a,b));
   let child=r;
   if(j<layers.length){
     const layer=layers[j];
     layer.right=r;
     child=mul(r,phase(layer.z,2*layer.d));
   }
   const den=add(one,mul(f,child)),tr=div(add(one,f),den);
   r=div(add(f,child),den);
   if(j<layers.length)layers[j].left=tr;
   else t=tr;
 }
 let amp=one;
 for(const layer of layers){
   amp=mul(amp,layer.left);
   if(layer===film)film.amp=amp;
   amp=mul(amp,phase(layer.z,layer.d));
 }
 const R=power(r),T=power(mul(amp,t))*load.y[0]/input.y[0];
 function components(z){
   const d=front?z:g.thickness-z;
   const a=phase(film.z,d),b=mul(film.right,phase(film.z,2*g.thickness-d));
   return {horizontal:mul(film.amp,add(a,b)),
     vertical:tm?mul(film.amp,mul(div([u,0],film.z),sub(b,a))):[0,0]};
 }
 function field(z){
   const v=components(z);
   return (power(v.horizontal)+power(v.vertical))*o.n/input.y[0];
 }
 const before=front?p.oxide_nm:p.stack==="soi"?p.box_nm:0;
 const pre=before*normal(oxide,u)[0];
 return {field,components,R,T,kz:film.z[0],pre,n0};
}
// Phase-randomized comparison. Lossless Fresnel interfaces (real Si index)
// and Beer attenuation between them. The exit medium may be absorbing.
function rays(p,g,l,o){
 const oxide=l.oxide_n,n=o.n,front=l.side==="front";
 const reflect=(a,b,k=0)=>((a-b)**2+k*k)/((a+b)**2+k*k);
 const pair=(a,b)=>a+(1-a)**2*b/(1-a*b);
 const top=pair(reflect(n,oxide),reflect(oxide,front?1:l.cap_n,front?0:l.cap_k));
 const lower=p.stack==="soi"?pair(reflect(n,oxide),reflect(oxide,n)):0;
 const a=front?top:lower,b=front?lower:top;
 const tau=o.alpha*1e-7,u=Math.exp(-tau*g.thickness);
 const F=(1-a)/(1-a*b*u*u);
 const R=a+(1-a)*F*b*u*u,T=F*u*(1-b);
 function field(z){
   const d=front?z:g.thickness-z;
   return F*(Math.exp(-tau*d)+b*Math.exp(-tau*(2*g.thickness-d)));
 }
 return {field,R,T};
}
function layer(p,g,l){
 const o=L.optical({...L.preset("mos1550"),lambda:l.lambda_nm,alpha:l.alpha_cm,beta:l.beta_cm_GW});
 const front=l.side==="front",loss=front?1:(1-o.R)*Math.exp(-o.alpha*l.handle_um*1e-6);
 const alpha=o.alpha/100,beta=o.beta*100,eff=loss*l.transmission;
 const incoherent=l.interference==="rays";
 if(incoherent&&beta!==0)throw Error("Ray comparison requires linear absorption. Set beta_cm_GW to zero");
 const {field,R,T}=(incoherent?rays:transfer)(p,g,l,{n:o.n,alpha});
 const abs=integral(g.thickness,Math.min(50,l.lambda_nm/(5*o.n)),field)*1e-7*alpha;
 return {R,T,abs,closure:1-R-T-abs,eff,alpha,beta,n:o.n,photon:o.photon,field};
}
const fine=rule(12,1);
function integral(end,maxStep,f){
 const n=Math.max(1,Math.ceil(end/maxStep)),step=end/n;
 let sum=0;
 for(let i=0;i<n;i++)for(const u of fine)sum+=u.weight*f((i+u.x)*step);
 return sum*step;
}
function beam(l,o){
 const disk=l.shape==="flat"||l.shape==="inverse";
 const limit=disk?1:l.shape==="super"?2:5;
 const area=2*pi*integral(limit,.05,u=>u*L.spatial(l,u));
 const total=l.energy_pJ*1e-12*o.eff;
 const fluence=total*1e8/area;
 const zr=pi*o.n*l.waist_um**2/(o.wavelength*.001);
 function slice(z){
   const w=l.waist_um*Math.hypot(1,(z*.001-l.focus_um)/zr);
   return {w,f:fluence/w**2,extent:w*limit};
 }
 return {slice,fluence,area,limit,disk,zr,na:o.wavelength*.001/(pi*l.waist_um)};
}
// Normalized times for terms A, B, AA, BB, AB. Cross term corresponds to
// a sum of intensities, without optical beat or phase-locking.
function clocks(l){
 if(l.shape==="gate")return [1,0,1e12/l.fwhm_ps,0,0].map(c=>({t:0,w:l.fwhm_ps,c,rect:true}));
 const a=l.fwhm_ps,b=l.second?.fwhm_ps??a,d=l.delay_ps,s=a*a+b*b;
 const ab=2e12*Math.sqrt(K/(pi*s))*Math.exp(-K*d*d/s);
 const rate=1e12*Math.sqrt(K/(2*pi));
 return [{t:0,w:a,c:1},{t:d,w:b,c:l.second?1:0},
         {t:0,w:a/Math.SQRT2,c:rate/a},{t:d,w:b/Math.SQRT2,c:l.second?rate/b:0},
         {t:d*a*a/s,w:a*b/Math.sqrt(s),c:l.second?ab:0}];
}
function illuminate(p,g,l,recordFluence=false){
 const o=layer(p,g,l),{field,...stack}=o;
 o.wavelength=l.lambda_nm;
 const square=l.shape==="gate";
 const b=l.second??{...l,energy_pJ:0,shape:"gauss"};
 const vector=l.objective==="vector";
 const source=v=>vector?require("./objective.js").pupil(p,g,l,v,o,transfer):beam(v,o);
 const gateF=l.energy_pJ*1e-12*o.eff/(p.gate_nm*p.width_um*1e-11);
 const A=square?{fluence:gateF,na:0,zr:null,slice:()=>({w:1,extent:0,f:gateF})}:source(l);
 const B=l.second?source(b):beam(b,o),clock=clocks(l),nodes=rule(l.quadrature,1);
 const density=clock.map(()=>vec(g.k)),pairs=vec(g.k),dose=vec(g.k),counts=vec(5);
 const fluence=recordFluence?[vec(g.k),vec(g.k)]:null;
 const scale1=o.alpha*1e-18/o.photon,scale2=o.beta*1e-18/(2*o.photon);
 const half=.5*p.width_um,span=Math.min(60,l.lambda_nm/(5*o.n));
 let peakI=0,peakDose=0,peakN=0,peakZ=0,peakX=0,maxLocal=0,peakF=0;
 let opticalPath=0,upperTPA=0;
 // Slice the integration at both beam rims, including dark intervals.
 // y symmetry and width averaging are applied before electrical transport.
 function split(lo,hi,values){
   const v=[lo,...values.filter(x=>x>lo&&x<hi),hi].sort((a,b)=>a-b);
   return v;
 }
 function cuts(beam,w,center){
   if(!beam.fluence)return [];
   const radii=beam.disk?[0,1]:[0,.5,1,1.5,beam.limit];
   return radii.flatMap(v=>[center-w*v,center+w*v]);
 }
 for(let j=0;j<g.nz;j++){
   const ns=Math.ceil(g.dz[j]/span),thick=g.dz[j]/ns;
   for(let h=0;h<ns;h++)for(const u of nodes){
     const z=g.Z[j]+thick*(h+u.x),F=vector?1:field(z),a=A.slice(z),bb=B.slice(z);
     const Ia=F*a.f,Ib=F*bb.f,invA=1/a.w,invB=1/bb.w;
     const xCuts=[...cuts(A,a.w,l.offset_um),...cuts(B,bb.w,b.offset_um)];
     const ra=A.fluence?a.extent:0,rb=B.fluence?bb.extent:0;
     const incident=(square?1:Math.sqrt(K/pi))*1e12*(a.f/l.fwhm_ps+bb.f/b.fwhm_ps);
     peakF=Math.max(peakF,F);peakI=Math.max(peakI,incident*F);
     opticalPath+=u.weight*thick*1e-7*incident*F;
     upperTPA+=u.weight*thick*1e-7*incident*F**2*o.beta;
     for(let i=0;i<g.nx;i++){
       const id=i*g.nz+j,lo=g.X[i]*.001,hi=g.X[i+1]*.001;
       if(square){
         // The transparent gate is a prescribed aperture. Its two edges
         // coincide with cell faces. There is no illumination of contacts.
         if(i<p.access||i>=p.access+p.nx)continue;
         const weight=u.weight/ns,one=scale1*Ia,two=scale2*Ia*Ia*clock[2].c;
         density[0][id]+=weight*one;density[2][id]+=weight*two;
         if(fluence)fluence[0][id]+=weight*Ia;
         maxLocal=Math.max(maxLocal,one+two);continue;
       }
       const xx=split(lo,hi,xCuts);
       for(let r=1;r<xx.length;r++){
         const wx=xx[r]-xx[r-1];
         if(!wx)continue;
         for(const v of nodes){
           const x=xx[r-1]+v.x*wx,xa=x-l.offset_um,xb=x-b.offset_um;
           const ya=Math.sqrt(Math.max(0,ra**2-xa**2)),yb=Math.sqrt(Math.max(0,rb**2-xb**2));
           const top=Math.min(half,Math.max(ya,yb));
           if(!top)continue;
           const yy=split(0,top,[ya,yb,a.w,bb.w,2*a.w,2*bb.w]);
           const wt=u.weight/ns*v.weight*wx/(hi-lo)/half;
           for(let s=1;s<yy.length;s++){
             const wy=yy[s]-yy[s-1];
             if(!wy)continue;
             for(const t of nodes){
               const y=yy[s-1]+wy*t.x,W=wt*t.weight*wy;
               const fa=a.at?a.at(xa,y):y<ya?Ia*L.spatial(l,Math.sqrt(xa*xa+y*y)*invA):0;
               const fb=bb.at?bb.at(xb,y):y<yb?Ib*L.spatial(b,Math.sqrt(xb*xb+y*y)*invB):0;
               const aa=fa*fa*clock[2].c,cc=fb*fb*clock[3].c,cross=fa*fb*clock[4].c;
               if(fluence){fluence[0][id]+=W*fa;fluence[1][id]+=W*fb}
               density[0][id]+=W*scale1*fa;density[1][id]+=W*scale1*fb;
               density[2][id]+=W*scale2*aa;density[3][id]+=W*scale2*cc;
               density[4][id]+=W*scale2*cross;
               maxLocal=Math.max(maxLocal,scale1*(fa+fb)+scale2*(aa+cc+cross));
             }
           }
         }
       }
     }
   }
 }
 for(let k=0;k<g.k;k++){
   let n=0,e=0;
   for(let i=0;i<5;i++){
     const a=density[i][k];n+=a;e+=(i<2?1:2)*a;
     counts[i]+=a*g.area[k]*p.width_um;
   }
   pairs[k]=n;dose[k]=e*o.photon*1e18;
   if(n>peakN){peakN=n;peakX=g.x[(k/g.nz)|0];peakZ=g.z[k%g.nz]}
   peakDose=Math.max(peakDose,dose[k]);
 }
 const opa=counts[0]+counts[1],tpa=counts[2]+counts[3]+counts[4];
 const deposited_pJ=(opa+2*tpa)*o.photon*1e12;
 const available=(l.energy_pJ+b.energy_pJ)*o.eff;
 const born=opa+tpa;
 const report={...stack,opa,tpa,mixed:counts[4],born,deposited_pJ,available_pJ:available,
   charge_fC:born*L.q*1e15,peak_cm3:peakN*1e18,local_cm3:maxLocal*1e18,peakX_nm:peakX,
   peakZ_nm:peakZ,peakDose_J_cm3:peakDose,adiabatic_K:peakDose/1.63,
   NA:Math.max(A.na,l.second?B.na:0),zr_um:A.zr,peakFieldFactor:vector?null:peakF,
   boundI_GW_cm2:peakI/1e9,boundTPA:upperTPA,phaseEstimate:2*pi*4.5e-14*opticalPath/(l.lambda_nm*1e-7)};
 if(vector)report.objective={A:A.optics,B:B.optics??null};
 if(square)report.gateIntensity_W_m2=l.energy_pJ/(p.gate_nm*p.width_um*1e-15*l.fwhm_ps);
 if(Math.abs(o.closure)>1e-8||!Number.isFinite(born))throw Error("Optical quadrature failed");
 return {density,dose,pairs,clock,report,fluence};
}
module.exports={settings,transfer,layer,clocks,illuminate,defaults};
