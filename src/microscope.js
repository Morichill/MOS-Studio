"use strict";
// Scalar, coherent probe. The complex object is projected along y in Si,
// then propagated by a circular pupil in the (x,z) spatial frequency plane.
const S=require("./screening.js");
const host=3.4757,lambda=1.55,k=2*Math.PI/lambda;
function fft2(re,im,size,inverse=false){
 if(size<2||size>2048||(size&(size-1))||size*size!==re.length||im.length!==re.length)
   throw Error("Invalid FFT grid");
 const sign=inverse?1:-1;
 for(const stride of [1,size]){
   for(let p=0;p<size;p++){
     const start=stride===1?p*size:p;
     for(let i=1,j=0;i<size;i++){
       let bit=size>>1;
       while(j&bit){j^=bit;bit>>=1}
       j|=bit;
       if(j>i){
         const a=start+i*stride,b=start+j*stride;
         const x=re[a],y=im[a];
         re[a]=re[b];im[a]=im[b];re[b]=x;im[b]=y;
       }
     }
   }
   for(let m=2;m<=size;m*=2)for(let h=0;h<m/2;h++){
     const angle=sign*2*Math.PI*h/m,c=Math.cos(angle),s=Math.sin(angle);
     for(let p=0;p<size;p++){
       const start=stride===1?p*size:p;
       for(let j=h;j<size;j+=m){
         const a=start+j*stride,b=a+m*stride/2;
         const x=c*re[b]-s*im[b],y=c*im[b]+s*re[b];
         re[b]=re[a]-x;im[b]=im[a]-y;re[a]+=x;im[a]+=y;
       }
     }
   }
 }
 if(inverse)for(let j=0;j<re.length;j++){re[j]/=re.length;im[j]/=re.length}
}
// Exact chord length through each annular shell. R, x and z in microns.
function chord(R,x){
 const factors=new Float64Array(R.length-1);
 let prev=0;
 for(let j=0;j<factors.length;j++){
   const next=2*Math.sqrt(Math.max(0,R[j+1]**2-x*x));
   factors[j]=next-prev;prev=next;
 }
 return factors;
}
function object({z,n,R},size,pitch,mode="dynamic"){
 const law=S.make({mode}),nr=R.length-1;
 if(n.length!==z.length*nr||!(pitch>0&&size*pitch>=120))throw Error("Invalid projection");
 const a=new Float64Array(n.length),b=new Float64Array(n.length);
 for(let i=0;i<n.length;i++){
   const [shift,loss]=law.lookup(n[i]*1e6);
   const p=host*host-shift,root=Math.hypot(p,loss);
   const nr=p>=0?Math.sqrt((root+p)/2):loss/Math.sqrt(2*(root-p));
   a[i]=k*(nr-host);b[i]=k*(p>=0?loss/(2*nr):Math.sqrt((root-p)/2));
 }
 const re=new Float64Array(size*size),im=re.slice();
 // Smoothly return the perturbation to zero beyond the analysed region.
 function taper(x){return x<40?1:x>=55?0:.5+.5*Math.cos(Math.PI*(x-40)/15)}
 for(let j=0;j<size;j++){
   const x=(j-size/2)*pitch;
   if(Math.abs(x)>=55)continue;
   const d=chord(R,x),phase=new Float64Array(z.length),atten=phase.slice();
   for(let i=0;i<z.length;i++){
     if(Math.abs(z[i]-300)>58)continue;
     for(let l=0;l<nr;l++){phase[i]+=d[l]*a[i*nr+l];atten[i]+=d[l]*b[i*nr+l]}
   }
   let i=0;
   for(let l=0;l<size;l++){
     const dz=(l-size/2)*pitch;
     if(Math.abs(dz)>=55)continue;
     const depth=300+dz;
     while(i+2<z.length&&z[i+1]<depth)i++;
     const u=(depth-z[i])/(z[i+1]-z[i]),t=l*size+j;
     const phi=phase[i]+u*(phase[i+1]-phase[i]);
     const amp=Math.exp(-atten[i]-u*(atten[i+1]-atten[i]));
     const f=taper(Math.abs(x))*taper(Math.abs(dz));
     re[t]=(amp*Math.cos(phi)-1)*f;im[t]=amp*Math.sin(phi)*f;
   }
 }
 fft2(re,im,size);
 return {re,im,size,pitch};
}
function camera(obj,NA,focus_um){
 const {size,pitch}=obj,re=obj.re.slice(),im=obj.im.slice();
 if(!(NA>0&&NA<host&&NA<lambda/(2*pitch)&&Number.isFinite(focus_um)))throw Error("Invalid pupil");
 const axis=Float64Array.from({length:size},(_,i)=>((i>size/2?i-size:i)*lambda/(size*pitch))**2);
 for(let l=0;l<size;l++)for(let j=0;j<size;j++){
   const a=l*size+j,d=axis[l]+axis[j];
   if(d>NA*NA){re[a]=0;im[a]=0;continue}
   const phi=k*focus_um*(Math.sqrt(host*host-d)-host);
   const c=Math.cos(phi),s=Math.sin(phi),x=re[a],y=im[a];
   re[a]=c*x-s*y;im[a]=c*y+s*x;
 }
 fft2(re,im,size,true);
 let minimum=Infinity,maximum=0,xMin=0,zMin=0;
 const axial=[];
 for(let l=0;l<size;l++){
   const z=300+(l-size/2)*pitch;
   if(Math.abs(z-300)>35)continue;
   for(let j=0;j<size;j++){
     const x=(j-size/2)*pitch;
     if(Math.abs(x)>8)continue;
     const a=l*size+j,v=(1+re[a])**2+im[a]**2;
     if(v<minimum){minimum=v;xMin=x;zMin=z}
     maximum=Math.max(maximum,v);
     if(!x)axial.push({z_um:z,transmission:v});
   }
 }
 return {summary:{size,pitch,NA,focus_um,minimum,maximum,xMin,zMin},axial};
}
module.exports={fft2,chord,object,camera};
