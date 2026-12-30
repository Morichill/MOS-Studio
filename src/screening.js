"use strict";
// Electron-hole friction at finite transfer frequency. All internal densities
// are PAIR densities in m^-3. The optical susceptibility is not screened twice.
const {q,h,c,e0,pi}=require("./physics.js");
const m0=9.1093837e-31,hbar=h/(2*pi);
const base=.18,me=.26,mh=1/(1/base-1/me);
const band=1.12;
const defaults={mode:"dynamic",background_fs:.3,kane_eV:1/band,
  theta_eV:(2*h*c/(1550e-9*q)-band)/3,epsilon:11.7};
const modes=["wang","mass","static","dynamic","drag"];
function settings(input={}){
 if(typeof input!=="object"||!input||Array.isArray(input))throw Error("Invalid plasma settings");
 const p={...defaults,...input};
 if(!modes.includes(p.mode)||Object.keys(p).some(k=>!Object.hasOwn(defaults,k)||
    (k!=="mode"&&!Number.isFinite(p[k])))||p.background_fs<.01||p.background_fs>2||
    p.theta_eV<.02||p.theta_eV>3||p.kane_eV<0||p.kane_eV>3||p.epsilon<2||p.epsilon>25)
   throw Error("Invalid plasma settings");
 return p;
}
// Gauss-Legendre on [0,end]. Nodes never sample a zero transfer speed.
function rule(n,end){
 if(!Number.isInteger(n)||n<4||n>128||!(end>0))throw Error("Invalid quadrature");
 return Array.from({length:n},(_,i)=>{
   let x=Math.cos(pi*(i+.75)/(n+.5)),s;
   for(let j=0;j<20;j++){
     let a=1,b=x;
     for(let k=2;k<=n;k++){const next=((2*k-1)*x*b-(k-1)*a)/k;a=b;b=next}
     s=n*(x*b-a)/(x*x-1);
     const dx=b/s;x-=dx;
     if(Math.abs(dx)<1e-15)break;
   }
   return {x:.5*end*(x+1),weight:end/((1-x*x)*s*s)};
 });
}
const dawsonNodes=rule(32,1);
function response(x){
 // 1 + x Z(x) on the real axis with retarded boundary conditions.
 let integral=0;
 for(const {x:u,weight} of dawsonNodes)integral+=weight*Math.exp(-x*x*(1-u*u));
 return {re:1-2*x*x*integral,im:Math.sqrt(pi)*x*Math.exp(-x*x)};
}
// Logarithm of the screened momentum-transfer cross section.
// Integrate y/((y+a)^2+b^2) dy /2 from y=0 to X=(qmax/kappa)^2.
function coulomb(X,a=1,b=0){
 if(X===0)return 0;
 const r=a*a+b*b;
 if(X<1e-4*Math.sqrt(r))return X*X/(4*r)*(1-4*a*X/(3*r));
 if(b===0)return .5*(Math.log1p(X/a)-X/(a+X));
 return .25*Math.log1p(X*(X+2*a)/r)-.5*a/b*Math.atan2(b*X,r+a*X);
}
function inertia(n,m,g,alpha){
 const par=hbar*hbar*(3*pi*pi*n/g)**(2/3)/(2*m0*m*q);
 const scale=Math.sqrt(1+4*alpha*par);
 return {m:m*scale,ef:2*par/(scale+1)};
}
function calculator(input,order=20){
 const p=settings(input);
 const speeds=rule(order,5).map(({x,weight})=>({u:x*x,w:2*x*weight*Math.exp(-x*x)}));
 const common=rule(order,5).map(({x,weight})=>({x,w:2*weight*Math.exp(-x*x)/Math.sqrt(pi)}));
 const alpha=p.mode==="wang"||p.mode==="drag"?0:p.kane_eV;
 const potential=q*q/(4*pi*e0*p.epsilon);
 const active=p.mode!=="wang"&&p.mode!=="mass";
 const dynamic=p.mode!=="static";
 function at(n){
   if(!(n>=0&&Number.isFinite(n)))throw Error("Invalid SI density");
   const e=inertia(n,me,6,alpha),hp=inertia(n,mh,1,alpha);
   const mass=alpha===0?base:1/(1/e.m+1/hp.m),mu=mass*m0;
   // Compressibility interpolation. Equal effective width for both fluids.
   const theta=q*Math.hypot(p.theta_eV,(e.ef+hp.ef)/3);
   const kap2=8*pi*potential*n/theta;
   let log=0,nu=0;
   if(active&&n){
     const x0=8*mu*theta/(hbar*hbar*kap2);
     if(dynamic){
       const ratio=e.m/(e.m+hp.m);
       for(const v of common){
         const re=response(v.x*Math.sqrt(ratio)),rh=response(v.x*Math.sqrt(1-ratio));
         const a=(re.re+rh.re)/2,b=(re.im+rh.im)/2;
         for(const s of speeds)log+=v.w*s.w*coulomb(s.u*x0,a,b);
       }
     }else for(const s of speeds)log+=s.w*coulomb(s.u*x0);
     nu=4*pi*n*potential**2/(3*mu*theta)*Math.sqrt(2*mu/(pi*theta))*log;
   }
   return {mass,nu:nu+p.background_fs*1e15,drag:nu,log,theta_eV:theta/q,kappa:Math.sqrt(kap2)};
 }
 return {at,p};
}
function dielectric(n,mass,nu,lambda=1550e-9,host=3.4757){
 const w=2*pi*c/lambda;
 const shift=q*q*n/(e0*m0*mass*(w*w+nu*nu)),im=shift*nu/w,re=host*host-shift;
 const root=Math.hypot(re,im);
 const nr=re>=0?Math.sqrt((root+re)/2):im/Math.sqrt(2*(root-re));
 const ni=re>=0?im/Math.sqrt(2*(root+re)):Math.sqrt((root-re)/2);
 return {shift,re,im,nr,ni,alpha_cm:4*pi*ni/lambda*.01};
}
// Precompute per-pair susceptibility. The local midpoint loop does not
// evaluate quadrature or allocate an object. Below 10^12 cm^-3 interpolate
// from the exact zero-density coefficients. Density itself is never clipped.
function make(input,lambda=1550e-9,order=20,perDecade=48){
 if(!(lambda>0&&Number.isInteger(perDecade)&&perDecade>=1&&perDecade<=256))throw Error("Invalid optical table");
 const {at,p}=calculator(input,order);
 const n0=1e18,scale=perDecade/Math.LN10,last=14*perDecade+1;
 const r=new Float64Array(last+1),d=new Float64Array(last+1);
 for(let i=0;i<=last;i++){
   const n=i?n0*Math.exp((i-1)/scale):0,{mass,nu}=at(n);
   const {shift,im}=dielectric(1,mass,nu,lambda);
   r[i]=shift;d[i]=im;
 }
 const output=new Float64Array(2);
 function lookup(n){
   if(!(n>=0&&n<=1e32))throw Error("Density outside plasma table");
   const x=n<n0?n/n0:1+scale*Math.log(n/n0);
   const i=Math.min(last-1,x|0),u=x-i;
   output[0]=n*(r[i]+u*(r[i+1]-r[i]));output[1]=n*(d[i]+u*(d[i+1]-d[i]));
   return output;
 }
 return {lookup,at,p};
}
// For fixed N, any collision rate traces a circle in the epsilon plane.
// The maximum Im(sqrt(epsilon)) is attained at a tangent to that circle.
function upperAlpha(n,lambda=1550e-9,host=3.4757){
 const radius=dielectric(n,base,0,lambda,host).shift/2;
 const center=host*host-radius;
 const ni=radius<2*center?radius/(2*Math.sqrt(center)):Math.sqrt(radius-center);
 return 4*pi*ni/lambda*.01;
}
function state(model,density_cm3,length_um=1){
 if(!(Number.isFinite(density_cm3)&&density_cm3>=0&&density_cm3<=1e25&&
      Number.isFinite(length_um)&&length_um>=0&&length_um<=1e4))throw Error("Invalid plasma sample");
 const n=density_cm3*1e6;
 const {mass,nu,drag,log,kappa,theta_eV}=model.at(n);
 const opt=dielectric(n,mass,nu);
 const reflectance=((opt.nr-3.4757)**2+opt.ni**2)/((opt.nr+3.4757)**2+opt.ni**2);
 return {mode:model.p.mode,density_cm3,length_um,mass,nu_fs:nu*1e-15,drag_fs:drag*1e-15,
   tau_fs:1e15/nu,log,kappa_nm:kappa*1e-9,theta_eV,epsRe:opt.re,epsIm:opt.im,nr:opt.nr,
   ni:opt.ni,alpha_cm:opt.alpha_cm,transmission:Math.exp(-opt.alpha_cm*length_um*1e-4),
   phase_rad:2*pi*(opt.nr-3.4757)*length_um/1.55,reflectance};
}
function curve(model,length_um=1){
 return Array.from({length:301},(_,i)=>state(model,10**(16+i/50),length_um));
}
module.exports={defaults,modes,settings,rule,response,coulomb,calculator,dielectric,make,upperAlpha,state,curve};
