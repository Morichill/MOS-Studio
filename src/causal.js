/* Causal narrowband bidirectional pump. Each spatial face is crossed by
   power-normalized complex envelopes. Losses are accounted for in the axial layers,
   radial sponge and ports. Material variables are stepped by the main solver. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js");
const {pi,c,q,e0,vec}=L;

function layout(p,b,original,marks=[]){
 const quantum=(p.fullPump ? .40e-6 : .20e-6)/p.gridZ, focus=p.focus*1e-6, second=p.focusB*1e-6;
 const left=p.fullPump?0:Math.max(0,Math.min(focus,second)-p.pumpSpan*1e-6);
 const right=Math.min(p.depth*1e-6,Math.max(focus,second)+p.pumpSpan*1e-6);
 const ratio=(right-left)/quantum;
 // Decimal micrometre inputs can land one ulp below an integer cell count.
 const cells=Math.floor(ratio+8*Number.EPSILON*ratio);
 if(cells<4||cells>(p.fullPump?12000:2400))throw Error("Измените длину или разрешение оптической области.");
 const sizes=[],faces=[left];
 for(let i=0;i<cells;){
   const z=left+(i+.5)*quantum;
   const distance=Math.min(Math.abs(z-focus)/b.zr,Math.abs(z-second)/b.pair.B.zr);
   const legacyRefined=!p.fullPump&&marks.some(([lo,hi])=>z+3*quantum>=lo&&z<=hi);
   const target=p.fullPump&&i===0?1:legacyRefined||distance<1.6?1:distance<3.2?2:
     !p.fullPump||distance<6?4:distance<12?8:16;
   let size=Math.min(target,cells-i);
   if(p.fullPump){
     const layerLeft=left+i*quantum;
     for(const [lo,hi,maximum=1] of marks){
       if(layerLeft<hi-1e-12&&layerLeft+size*quantum>lo+1e-12)size=Math.min(size,maximum);
     }
   }
   sizes.push(size);i+=size;faces.push(left+i*quantum);
 }
 const before=[...original].filter(z=>z<left-1e-12);
 const after=[...original].filter(z=>z>faces.at(-1)+1e-12);
 return {Z:Float64Array.from([...before,...faces,...after]),start:before.length,sizes,
   ticksPerLink:p.opticalTicks,tick:quantum*b.n/(2*c*p.opticalTicks),left,right:faces.at(-1),quantum,marked:marks.length};
}

// The outer rings resolve the incident cone as well as the focal waist.
function fullRings(p,b){
 const cone=p.pupilNA/Math.sqrt(b.n*b.n-p.pupilNA*p.pupilNA);
 const outer=(p.pumpRadius+1.18*cone*Math.max(p.focus,p.focusB))*1e-6;
 const inner=Math.min(outer,Math.max(4e-6,9*Math.min(b.waist,b.pair.B.waist)));
 const ni=Math.ceil(inner/(.24e-6/p.gridR));
 const no=Math.ceil((outer-inner)/(.85e-6/(p.gridR*p.outerGridR)));
 const edges=Float64Array.from({length:ni+no+1},(_,j)=>
   j<=ni?inner*j/ni:inner+(outer-inner)*(j-ni)/no);
 return {edges,innerRings:ni,outerRings:no,innerPitch_um:1e6*inner/ni,
   outerPitch_um:no?1e6*(outer-inner)/no:null};
}

const queueLimit=28e6;

function guardQueue(pump,nr,vector){
 const sizes=pump.sizes;
 const total=sizes.reduce((sum,size)=>sum+size,0);
 const ticks=(2*total-sizes[0]-sizes.at(-1))*(pump.ticksPerLink??1)+sizes.length;
 if(ticks*nr*(vector?6:2)>queueLimit)
   throw Error("Память оптических задержек превышает предел. Уменьшите сгущение.");
}

function queues(delays,width){
 const slots=delays.map(x=>(x||0)+1), offsets=new Uint32Array(slots.length);
 let length=0;
 for(let i=0;i<slots.length;i++){offsets[i]=length;length+=slots[i]*width}
 if(length>queueLimit)throw Error("Память оптических задержек превышает предел. Уменьшите сгущение.");
 return {re:vec(length),im:vec(length),active:new Uint8Array(length/width),
   at:(i,t)=>offsets[i]+(t%slots[i])*width};
}

function bessel(x){
 if(Math.abs(x)<.01)return [1-x*x/4,x*(.5-x*x/16),x*x/8];
 // Integral for integer-order cylindrical harmonics. Used only at launch.
 let a=0,b=0,d=0;
 const samples=Math.max(64,Math.ceil(1.4*Math.abs(x)));
 for(let j=0;j<samples;j++){
   const t=pi*(j+.5)/samples,y=x*Math.sin(t);
   a+=Math.cos(y);b+=Math.cos(t-y);d+=Math.cos(2*t-y);
 }
 return [a/samples,b/samples,d/samples];
}
// Residual at focus after removal of piston and paraxial defocus at a flat interface.
function pupilPhase(p,b,focus,rho,arm){
 const collar=arm===0?p.collarA:p.collarB,spherical=arm===0?p.sphericalA:p.sphericalB;
 const transverse=p.pupilNA*rho,k0=2*pi/(p.lambda*1e-9);
 let residual=2*pi*spherical*rho**4;
 if(collar!==1){
   const silicon=Math.sqrt(1-(transverse/b.n)**2),air=Math.sqrt(1-transverse**2);
   residual+=(1-collar)*k0*focus*(b.n*(silicon-1)-(air-1)/b.n);
 }
 return residual;
}

function pulseBandwidth(width,chirp){
 const width0=width/Math.hypot(1,chirp);
 return {width0,gdd:chirp*width0**2/(4*Math.LN2)};
}

function chirpPhase(offset,width,chirp){
 return -2*Math.LN2*chirp*(offset/width)**2;
}

// Cache the geometry-dependent quadrature for repeated launches on the same
// immutable mesh. A weak key and a hard size cap keep large scans bounded.
const quadratures=new WeakMap();
function pupilBasis(g,k,angle,pupil){
 const cached=quadratures.get(g);
 if(cached&&cached.k===k&&cached.angle===angle&&cached.samples===pupil.length)return cached.values;
 if(g.nr*pupil.length>1e6)return null;
 const values=vec(3*g.nr*pupil.length);
 let i=0;
 for(let j=0;j<g.nr;j++)for(const {s} of pupil){
   const triplet=bessel(k*g.radius[j]*s);
   values[i++]=triplet[0];values[i++]=triplet[1];values[i++]=triplet[2];
 }
 quadratures.set(g,{k,angle,samples:pupil.length,values});
 return values;
}
function launch(p,b,g,focus,waist,vector,zLaunch=g.z[g.pump.start],paraxial=false,arm=0){
 const n=g.nr,k=2*pi*b.n/(p.lambda*1e-9);
 const z=zLaunch-focus;
 const modes=vector?3:1,re=vec(modes*n),im=vec(modes*n);
 const angle=Math.asin(p.pupilNA/b.n),samples=Math.max(64,Math.ceil(1.4*k*g.rmax*Math.sin(angle)));
 const pupil=Array.from({length:samples},(_,h)=>{
   const theta=angle*(h+.5)/samples,s=Math.sin(theta),u=Math.cos(theta);
   const phase=k*z*(paraxial?-.5*s*s:u-1)+(p.fullPump?pupilPhase(p,b,focus,b.n*s/p.pupilNA,arm):0);
   return {s,u,wr:s*Math.sqrt(u)*Math.exp(-((k*waist*s/2)**2)),cos:Math.cos(phase),sin:Math.sin(phase)};
 });
 const basis=pupilBasis(g,k,angle,pupil);
 let index=0;
 for(let j=0;j<n;j++){
   const r=g.radius[j],area=Math.sqrt(g.area[j]);
   for(const {s,u,wr,cos,sin} of pupil){
     const [a,b1,d]=basis?[basis[index++],basis[index++],basis[index++]]:bessel(k*r*s);
     const co=[a*(1+u)/2,b1*s/Math.SQRT2,d*(1-u)/2];
     for(let m=0;m<modes;m++){
       const i=m*n+j,amp=area*wr*(vector?co[m]:a);
       re[i]+=amp*cos;im[i]+=amp*sin;
     }
   }
 }
 let power=0;
 for(let i=0;i<re.length;i++)power+=re[i]**2+im[i]**2;
 const norm=1/Math.sqrt(power),parts=[0,0,0];
 for(let i=0;i<re.length;i++){
   re[i]*=norm;im[i]*=norm;parts[Math.floor(i/n)]+=re[i]**2+im[i]**2;
 }
 return {re,im,parts};
}

// CN for (d²/dr² + (1/r)d/dr - m²/r²)/(2k), in annular power coordinates.
function radialStencil(g,order,step,similarity=false){
 const {nr:n,radius,area,R}=g,lo=vec(n),diag=vec(n);
 for(let j=0;j<n;j++){
   const low=j?2*pi*R[j]/(radius[j]-radius[j-1]):0;
   const high=j+1<n?2*pi*R[j+1]/(radius[j+1]-radius[j]):0;
   lo[j]=j?step*low/Math.sqrt(area[j]*area[j-1]):0;
   diag[j]=-step*((low+high)/area[j]+(order/radius[j])**2+(similarity?4*radius[j]**2:0));
 }
 return {lo,diag};
}

function diffraction(g,order,distance,k,similarity=false){
 const n=g.nr,{lo,diag}=radialStencil(g,order,distance/(4*k),similarity);
 const dr=vec(n),di=vec(n),cr=vec(n),ci=vec(n),wr=vec(n),wi=vec(n);
 for(let j=0;j<n;j++){
   const a=lo[j],b=lo[j+1]||0,x=1-(j?a*ci[j-1]:0),y=-diag[j]+(j?a*cr[j-1]:0);
   const d=x*x+y*y;
   dr[j]=x/d;di[j]=-y/d;cr[j]=b*di[j];ci[j]=-b*dr[j];
 }
 const carrier=similarity?0:k*distance,cos=Math.cos(carrier),sin=Math.sin(carrier);
 return function propagate(re,im,offset){
   for(let j=0;j<n;j++){
     const a=lo[j],x=re[offset+j]-(j?a*wi[j-1]:0),y=im[offset+j]+(j?a*wr[j-1]:0);
     wr[j]=x*dr[j]-y*di[j];wi[j]=y*dr[j]+x*di[j];
   }
   for(let j=n-1;j>=0;j--){
     if(j<n-1){wr[j]-=cr[j]*wr[j+1]-ci[j]*wi[j+1];wi[j]-=ci[j]*wr[j+1]+cr[j]*wi[j+1]}
     const x=2*wr[j]-re[offset+j],y=2*wi[j]-im[offset+j];
     re[offset+j]=x*cos-y*sin;im[offset+j]=x*sin+y*cos;
   }
 };
}

// Exact harmonic two-port of one uniform slab, de-embedded to its centre.
function slab(background,k0,d,re,im,out=[]){
 const magnitude=Math.hypot(re,im);
 const nr0=Math.sqrt((magnitude+re)/2),ni0=Math.sqrt((magnitude-re)/2);
 const nr=re>=0?nr0:im/(2*ni0),ni=re<0?ni0:nr0?im/(2*nr0):0;
 const a0=k0*background*d,c0=Math.cos(a0),s0=-Math.sin(a0);
 if(!magnitude){
   const norm=4+a0*a0,x=(4-a0*a0)/norm,y=4*a0/norm;
   out[0]=c0;out[1]=s0;out[2]=x*c0-y*s0;out[3]=x*s0+y*c0;
   return out;
 }
 // Inline the complex products so the material step can reuse two
 // four-element buffers across all cells without temporary arrays.
 const p=background+nr,m=background-nr,rNorm=p*p+ni*ni;
 const rr=(m*p-ni*ni)/rNorm,ri=(-ni*p-m*ni)/rNorm;
 const phase=k0*d*nr,atten=Math.exp(-k0*d*ni);
 const pr=atten*Math.cos(phase),pi=atten*Math.sin(phase);
 const r2r=rr*rr-ri*ri,r2i=2*rr*ri,p2r=pr*pr-pi*pi,p2i=2*pr*pi;
 const dr=1-(r2r*p2r-r2i*p2i),di=-(r2r*p2i+r2i*p2r),norm=dr*dr+di*di;
 const ar=(1-r2r)*pr+r2i*pi,ai=(1-r2r)*pi-r2i*pr;
 const br=rr*(1-p2r)+ri*p2i,bi=-rr*p2i+ri*(1-p2r);
 const tr=(ar*dr+ai*di)/norm,ti=(ai*dr-ar*di)/norm;
 const xr=(br*dr+bi*di)/norm,xi=(bi*dr-br*di)/norm;
 out[0]=(tr+xr)*c0-(ti+xi)*s0;out[1]=(tr+xr)*s0+(ti+xi)*c0;
 out[2]=(tr-xr)*c0-(ti-xi)*s0;out[3]=(tr-xr)*s0+(ti-xi)*c0;
 return out;
}

function clock(p,b,g,time){
 const dt=g.pump.tick, start=time.ts[0]*1e-12;
 const end=Math.max(p.energy?2*p.width:time.ts[0],p.energyB?p.delayB+2*p.widthB:time.ts[0])*1e-12;
 const count=Math.ceil((end-start)/dt)+1;
 if(count>260000)throw Error("Сократите длительность или разнос импульсов для двунаправленного расчёта.");
 const maxChirp=p.fullPump?Math.max(p.energy?Math.abs(p.chirpA)/p.width:0,p.energyB?Math.abs(p.chirpB)/p.widthB:0):0;
 if(8*Math.LN2*maxChirp*dt*1e12>=pi)
   throw Error("Фаза чирпа недоразрешена. Увеличьте временное разрешение оптической сетки по z или уменьшите |C|.");
 const power=[vec(count),vec(count)],phases=[p.chirpA,p.chirpB].map(chirp=>p.fullPump&&chirp?{re:vec(count),im:vec(count)}:null);
 for(const [a,width,delay,energy] of [[0,p.width,0,p.energy],[1,p.widthB,p.delayB,p.energyB]]){
   let total=0;
   for(let i=0;i<count;i++){
     const x=((start+(i+.5)*dt)*1e12-delay)/width;
     if(Math.abs(x)<2){
       power[a][i]=Math.exp(-4*Math.LN2*x*x);total+=power[a][i]*dt;
       if(phases[a]){
         const angle=chirpPhase(x,1,a?p.chirpB:p.chirpA);
         phases[a].re[i]=Math.cos(angle);phases[a].im[i]=Math.sin(angle);
       }
     }
   }
   if(total)for(let i=0;i<count;i++)power[a][i]*=energy*1e-9*b.eff/total;
 }
 return {dt,start,count,power,phases};
}

// The compact outer-ring operator (I + L W)^-1 L cancels the leading
// radial difference error. W vanishes in the central rings.
function correctedDiffraction(g,order,distance,k,imaginary=0,compact=true,wideAngle=false){
 const n=g.nr,{lo,diag}=radialStencil(g,order,1),step=distance/(4*k),weight=vec(n);
 const {innerRings,outerPitch_um}=g.fullRadial;
 if(compact)weight.fill((outerPitch_um*1e-6)**2/12,innerRings);
 // sqrt(1+s)-1 ≈ (s/2)/(1+s/4), s = L/k². Only used on the
 // uniform diagnostic grid. Keep the historical propagation unchanged.
 if(wideAngle)for(let j=0;j<n;j++)weight[j]+=1/(4*k*k);
 // A complex substep adds the real part of -i (1 + i b) step L to the left side.
 const realShift=step*imaginary;
 if(realShift)for(let j=0;j<n;j++)weight[j]+=realShift;
 const invR=vec(n),invI=vec(n),lowerR=vec(n),lowerI=vec(n),
   upperR=vec(n),upperI=vec(n),wr=vec(n),wi=vec(n);
 // Factor I + L W - i step L without forming the dense compact operator.
 for(let j=0;j<n;j++){
   const ar=j?lo[j]*weight[j-1]:0,ai=-step*lo[j];
   lowerR[j]=ar;lowerI[j]=ai;
   let dr=1+diag[j]*weight[j],di=-step*diag[j];
   if(j){
     dr-=ar*upperR[j-1]-ai*upperI[j-1];
     di-=ar*upperI[j-1]+ai*upperR[j-1];
   }
   const norm=dr*dr+di*di;
   invR[j]=dr/norm;invI[j]=-di/norm;
   if(j+1<n){
     const br=lo[j+1]*weight[j+1],bi=-step*lo[j+1];
     upperR[j]=br*invR[j]-bi*invI[j];upperI[j]=br*invI[j]+bi*invR[j];
   }
 }
 const cos=Math.cos(k*distance),sin=Math.sin(k*distance);
 return function propagate(re,im,offset){
   for(let j=0;j<n;j++){
     const a=offset+j;
     let rx=diag[j]*re[a],ry=diag[j]*im[a];
     if(j){rx+=lo[j]*re[a-1];ry+=lo[j]*im[a-1]}
     if(j+1<n){rx+=lo[j+1]*re[a+1];ry+=lo[j+1]*im[a+1]}
     let x=-2*step*ry-2*realShift*rx,y=2*step*rx-2*realShift*ry;
     if(j){
       x-=lowerR[j]*wr[j-1]-lowerI[j]*wi[j-1];
       y-=lowerR[j]*wi[j-1]+lowerI[j]*wr[j-1];
     }
     wr[j]=x*invR[j]-y*invI[j];wi[j]=y*invR[j]+x*invI[j];
   }
   for(let j=n-1;j>=0;j--){
     if(j<n-1){
       wr[j]-=upperR[j]*wr[j+1]-upperI[j]*wi[j+1];
       wi[j]-=upperR[j]*wi[j+1]+upperI[j]*wr[j+1];
     }
     const x=re[offset+j]+wr[j],y=im[offset+j]+wi[j];
     re[offset+j]=x*cos-y*sin;im[offset+j]=x*sin+y*cos;
   }
 };
}

// exp(iH) ≈ (1+iH/2-H²/12)/(1-iH/2-H²/12). The two Cayley
// factors are complex conjugate steps; only their product is unitary.
function padeDiffraction(g,order,distance,k,compact,wideAngle=false){
 const phase=Math.sign(distance)/Math.sqrt(3);
 const shrink=correctedDiffraction(g,order,distance/2,k,-phase,compact,wideAngle);
 const expand=correctedDiffraction(g,order,distance/2,k,phase,compact,wideAngle);
 return (re,im,offset)=>{
   shrink(re,im,offset);
   expand(re,im,offset);
 };
}

// Subdivide the propagator on long links while retaining the same time of flight.
function radialLink(p,g,order,distance,k,longest){
 const count=p.fullPump?Math.max(1,Math.min(p.pumpDiffraction,
   Math.ceil(p.pumpDiffraction*Math.abs(distance)/longest))):1;
 const step=p.fullPump&&p.pumpPade?padeDiffraction(g,order,distance/count,k,p.pumpRadial4):
   p.fullPump&&p.pumpRadial4?correctedDiffraction(g,order,distance/count,k):
   diffraction(g,order,distance/count,k);
 if(count===1)return step;
 return (re,im,offset)=>{
   for(let i=0;i<count;i++)step(re,im,offset);
 };
}

// Back-propagate the discrete pupil with the same radial operator used by the pump.
function surfaceLaunch(p,b,g,focus,waist,arm=0){
 const {start:first,sizes,quantum}=g.pump;
 const modes=p.vectorPump?3:1,k=2*pi*b.n/(p.lambda*1e-9);
 const forward=sizes.slice(1).map((size,i)=>sizes[i]+size),longest=Math.max(...forward)*quantum/2;
 let ref=0;
 for(let i=1;i<sizes.length;i++)if(Math.abs(g.z[first+i]-focus)<Math.abs(g.z[first+ref]-focus))ref=i;
 const field=launch(p,b,g,focus,waist,p.vectorPump,g.z[first+ref],false,arm);
 const inverse=new Map([...new Set(forward)].map(d=>
   [d,Array.from({length:modes},(_,m)=>radialLink(p,g,m,-d*quantum/2,k,longest))]));
 for(let i=ref-1;i>=0;i--)for(let m=0;m<modes;m++)inverse.get(forward[i])[m](field.re,field.im,m*g.nr);
 return field;
}

function make(p,b,g,time){
 const {nr:n,pump}=g, {start:first,sizes,tick:dt,quantum}=pump, nz=sizes.length;
 const modes=p.vectorPump?3:1, span=2*modes*n, cells=n*nz;
 const forward=Array.from({length:nz-1},(_,i)=>sizes[i]+sizes[i+1]);
 const delays=forward.map(d=>d*pump.ticksPerLink);
 const plus=queues([0,...delays],span),minus=queues([...delays,0],span);
 const {re:fr,im:fi}=plus,{re:br,im:bi}=minus;
 const x=vec(span),y=vec(span),u=vec(span),v=vec(span);
 const plusR=vec(cells),plusI=vec(cells),minusR=vec(cells),minusI=vec(cells);
 const lostPlus=vec(cells),lostMinus=vec(cells),evenGain=vec(cells),oddGain=vec(cells);
 const alpha=vec(cells),liquidLoss=vec(cells),drudeLoss=vec(cells),twoLoss=vec(cells),phase=vec(cells),fluence=vec(cells);
 let oldBatch=0;
 const modelError=vec(cells);
 const k0=2*pi/(p.lambda*1e-9),k=k0*b.n,w=k0*c,collision=3e14;
 const de=q*q/(e0*.18*9.1093837e-31*(w*w+collision*collision));
 const distances=[...new Set(forward)];
 const longest=Math.max(...forward)*quantum/2;
 const links=new Map(distances.map(d=>[d,Array.from({length:modes},(_,m)=>radialLink(p,g,m,d*quantum/2,k,longest))]));
 const analytic=p.fullPump&&p.pumpLaunch==="surface";
 function incident(focus,waist,arm){
   return p.fullPump&&!analytic?surfaceLaunch(p,b,g,focus,waist,arm):
     launch(p,b,g,focus,waist,p.vectorPump,g.z[first],analytic,arm);
 }
 const fieldA=incident(p.focus*1e-6,b.waist,0);
 const fieldB=p.focusB===p.focus&&b.pair.B.waist===b.waist&&p.collarA===p.collarB&&p.sphericalA===p.sphericalB?fieldA:
   incident(p.focusB*1e-6,b.pair.B.waist,1);
 const fields=[fieldA,fieldB];
 const upstream=p.surfacePump&&!p.fullPump?root.Prefocus.make(p,b,g):null;
 const sponge=vec(n);
 for(let j=0;j<n;j++)sponge[j]=3e5*Math.max(0,(g.radius[j]/g.rmax-.78)/.22)**3;
 const damping=new Map(distances.map(d=>[d,Float64Array.from(sponge,x=>Math.exp(-x*d*quantum/4))]));
 const timing=clock(p,b,g,time), empty=Math.max(1e-12,b.peak*1e-12), tags=vec(g.k),birthA=vec(g.k),energyA=vec(g.k),energyB=vec(g.k),
   fromA=vec(g.k),fromB=vec(g.k),backWave=vec(g.k);
 const ports=Array.from({length:2},()=>({entered:0,absorbed:0,transmitted:0,reflected:0,radial:0}));
 const wave={edgeFraction:0,maxPhaseStep:0,peakTransmission:0}, info={ticks:0,iteration:0,radial:0};
 let index=0,live=0,returnA=0,returnB=0,plasmaAbs=0,liquidAbs=0,crossTPA=0,impactPairs=0;

 const transfer=vec(4),probeTransfer=vec(4);
 function medium(density,liquid){
   for(let i=0;i<nz;i++){
     const z=first+i,d=g.dz[z],weight=k0*d/b.n;
     for(let j=0;j<n;j++){
       const local=i*n+j,cell=z*n+j,f=p.meltOptics==="liquid"?liquid[cell]:0;
       const s=de*density[cell]*(1-f);
       const I=oldBatch?fluence[local]/oldBatch:0;
       const dn=2*b.n*p.kerr*1e-4*I;
       const real=b.n*b.n-s+f*(7.1**2-7.2**2-b.n**2)+dn;
       drudeLoss[local]=s*collision/w;
       liquidLoss[local]=f*2*7.1*7.2;
       alpha[local]=b.n*b.alpha/k0;
       twoLoss[local]=b.n*b.beta*(1-f)*I/k0;
       const im=drudeLoss[local]+liquidLoss[local]+alpha[local]+twoLoss[local]+b.n*p.parasitic*100/k0;
       const actual=slab(b.n,k0,d,real,im,transfer);
       const delta=Math.max(im,1e-5);
       const probe=delta===im?actual:slab(b.n,k0,d,real,delta,probeTransfer);
       plusR[local]=actual[0];plusI[local]=actual[1];minusR[local]=actual[2];minusI[local]=actual[3];
       lostPlus[local]=Math.max(0,1-actual[0]**2-actual[1]**2);
       lostMinus[local]=Math.max(0,1-actual[2]**2-actual[3]**2);
       evenGain[local]=Math.max(0,1-probe[0]**2-probe[1]**2)/(weight*delta);
       oddGain[local]=Math.max(0,1-probe[2]**2-probe[3]**2)/(weight*delta);
       alpha[local]=im?alpha[local]/im:0;
       twoLoss[local]=im?twoLoss[local]/im:0;
       drudeLoss[local]=im?drudeLoss[local]/im:0;
       liquidLoss[local]=im?liquidLoss[local]/im:0;
       phase[local]=.5*weight*Math.abs(real-b.n*b.n);
       modelError[local]=I;
       fluence[local]=0;
     }
   }
 }

 function move(re,im,queue,i,direction,target,arms){
   const d=direction>0?forward[i]:forward[i-1];
   const port=d==null;
   const offset=port?0:queue.at(i+direction,index+d*pump.ticksPerLink);
   const attenuation=port?null:damping.get(d),propagate=port?null:links.get(d);
   let remaining=0,outgoing=0;
   for(let a=0;a<2;a++){
     const bit=1<<a;
     if(!(arms&bit))continue;
     const base=a*modes*n,log=ports[a];
     for(let m=0;m<modes;m++){
       const start=base+m*n;
       if(!port)propagate[m](re,im,start);
       for(let j=0;j<n;j++){
         const k=start+j,power=re[k]**2+im[k]**2;
         if(port){
           const energy=power*dt;
           if(direction>0){log.transmitted+=energy;target.transmitted+=energy}
           else {log.reflected+=energy;if(a===0)returnA+=energy;else returnB+=energy}
         }else{
           const factor=attenuation[j],dest=offset+k;
           queue.re[dest]=re[k]*factor;queue.im[dest]=im[k]*factor;
           if(queue.re[dest]||queue.im[dest])outgoing|=bit;
           const radial=power*(1-factor*factor)*dt;
           log.radial+=radial;remaining+=power*factor*factor;
         }
       }
     }
   }
   if(!port)queue.active[offset/span]=outgoing;
   return remaining;
 }

 function step(s,dtMaterial,density,dN,dU,F,liquid){
   const target={one:0,two:0,passive:0,generated:0,transmitted:0};
   returnA=returnB=0;birthA.fill(0);
   const limit=Math.floor((time.ts[s]*1e-12-timing.start)/dt+.5);
   if(index>=timing.count&&live<empty)return target;
   if(index>=limit)return target;
   medium(density,liquid);
   const start=index;
   let input=fields,powerScale=[1,1];
   if(upstream){
     const batch=root.Prefocus.batch(timing,start,limit);
     if(batch){
       input=upstream.advance(batch.averages[0],batch.averages[1],batch.count*dt);
       powerScale=input.map(({re,im})=>re.reduce((sum,v,j)=>sum+v*v+im[j]*im[j],0));
     }
     if(limit>Math.max(start,timing.count))upstream.relax((limit-Math.max(start,timing.count))*dt);
   }
   while(index<limit&&(index<timing.count||live>=empty)){
     const pa=timing.power[0][index]||0,pb=timing.power[1][index]||0;
     const leftSlot=plus.at(0,index);
     const injected=(pa?1:0)|(pb?2:0);
     plus.active[leftSlot/span]=injected;
     for(let arm=0;arm<2;arm++){
       if(!(injected&(1<<arm)))continue;
       const amplitude=Math.sqrt(arm?pb:pa),phase=timing.phases[arm];
       const real=amplitude*(phase?.re[index]??1),imag=amplitude*(phase?.im[index]??0);
       for(let h=0;h<modes*n;h++){
         const a=leftSlot+arm*modes*n+h,{re,im}=input[arm];
         fr[a]=re[h]*real-im[h]*imag;
         fi[a]=im[h]*real+re[h]*imag;
       }
     }
     ports[0].entered+=pa*dt*powerScale[0];ports[1].entered+=pb*dt*powerScale[1];
     for(let i=0;i<nz;i++){
       const front=plus.at(i,index),rear=minus.at(i,index),z=first+i,d=g.dz[z],peak=pa+pb;
       const forwardSlot=front/span,backSlot=rear/span;
       const arms=plus.active[forwardSlot]|minus.active[backSlot];
       if(!arms)continue;
       plus.active[forwardSlot]=0;minus.active[backSlot]=0;
       const firstMode=arms&1?0:modes,lastMode=arms&2?2*modes:modes;
       let incident=0,edge=0,taken=0;
       for(let j=0;j<n;j++){
         const cell=z*n+j,local=i*n+j,area=g.area[j];
         let total=0,back=0,absorbedA=0,absorbedB=0,I=0;
         const ep=plusR[local],ei=plusI[local],op=minusR[local],oi=minusI[local];
         for(let m=firstMode;m<lastMode;m++){
           const h=m*n+j,k=front+h,lane=rear+h;
           const a=fr[k],b=fi[k];
           const l=br[lane],o=bi[lane],evenR=a+l,evenI=b+o,oddR=a-l,oddI=b-o;
           const symmetric=(evenR**2+evenI**2)/2,antisymmetric=(oddR**2+oddI**2)/2;
           const incoming=a*a+b*b+l*l+o*o,backward=l*l+o*o;
           const eR=ep*evenR-ei*evenI,eI=ep*evenI+ei*evenR;
           const oR=op*oddR-oi*oddI,oI=op*oddI+oi*oddR;
           x[h]=(eR+oR)/2;y[h]=(eI+oI)/2;u[h]=(eR-oR)/2;v[h]=(eI-oI)/2;
           fr[k]=0;fi[k]=0;br[lane]=0;bi[lane]=0;
           total+=incoming;back+=backward;
           I+=evenGain[local]*symmetric+oddGain[local]*antisymmetric;
           const absorbed=dt*(lostPlus[local]*symmetric+lostMinus[local]*antisymmetric);
           if(m<modes)absorbedA+=absorbed;else absorbedB+=absorbed;
         }
         if(!total)continue;
         incident+=total;taken+=total;
         if(j>=.88*n)edge+=total;
         I/=area;fluence[local]+=I*dt;
         const du=absorbedA+absorbedB,eg=du*alpha[local],ee=du*twoLoss[local];
         const free=du*drudeLoss[local],liq=du*liquidLoss[local];
         const share=du?absorbedA/du:0,inv=1/g.volume[cell],nc=density[cell];
         const induced=p.ionShare*free*Math.max(0,1-nc/5e28)/(1.5*b.m.gap*q);
         const pairs=(eg+.5*ee)/b.photon+induced,seed=nc?Math.min(1,tags[cell]/nc):0;
         birthA[cell]+=share*pairs*inv;dN[cell]+=pairs*inv;dU[cell]+=du*inv;F[cell]+=I*dt;
         energyA[cell]+=du*share*inv;energyB[cell]+=du*(1-share)*inv;
         fromA[cell]+=free*(1-share)*seed*inv;fromB[cell]+=free*share*(1-seed)*inv;
         backWave[cell]=Math.max(backWave[cell],back/total);
         ports[0].absorbed+=du*share;ports[1].absorbed+=du*(1-share);
         target.one+=eg;target.two+=ee;target.passive+=du-eg-ee;target.generated+=pairs;
         plasmaAbs+=free;liquidAbs+=liq;impactPairs+=induced;crossTPA+=2*share*(1-share)*ee;
         if(total>Math.max(1e-8,peak*1e-6))wave.maxPhaseStep=Math.max(wave.maxPhaseStep,phase[local]);
       }
       live-=taken-(i===0?pa*powerScale[0]+pb*powerScale[1]:0);
       if(incident>Math.max(1e-8,peak*1e-4))wave.edgeFraction=Math.max(wave.edgeFraction,edge/incident);
       if(incident){
         live+=move(x,y,plus,i,1,target,arms);
         live+=move(u,v,minus,i,-1,target,arms);
       }
     }
     if(Math.abs(live)<1e-13)live=0;
     index++;info.ticks++;
     // After switch-off, resynchronize the running sum with the actual queues.
     // This prevents round-off from keeping an empty optical domain active.
     if(index>=timing.count&&(index%64===0)){
       live=0;
       for(let i=0;i<fr.length;i++)live+=fr[i]*fr[i]+fi[i]*fi[i];
       for(let i=0;i<br.length;i++)live+=br[i]*br[i]+bi[i]*bi[i];
     }
   }
   oldBatch=(index-start)*dt;
   for(let i=0;i<nz;i++)for(let j=0;j<n;j++){
     const at=i*n+j;
     const change=Math.abs(fluence[at]/oldBatch-modelError[at]);
     info.iteration=Math.max(info.iteration,g.dz[first+i]*change*Math.max(k0*p.kerr*1e-4,b.beta));
   }
   returnA/=dtMaterial;returnB/=dtMaterial;
   return target;
 }

 function finish(){
   let stored=0;
   for(let a=0;a<2;a++){
     const port=ports[a];
     let sum=0;
     for(let i=0;i<fr.length;i++)if(i%span>=a*modes*n&&i%span<(a+1)*modes*n)
       sum+=fr[i]**2+fi[i]**2;
     for(let i=0;i<br.length;i++)if(i%span>=a*modes*n&&i%span<(a+1)*modes*n)sum+=br[i]**2+bi[i]**2;
     port.stored=sum*dt;stored+=port.stored;
     port.error=Math.abs(port.entered-port.absorbed-port.transmitted-port.reflected-port.radial-port.stored)/Math.max(1e-40,port.entered);
   }
   for(const v of [energyA,energyB,fromA,fromB])for(let i=0;i<v.length;i++)v[i]*=1e-6;
   const peak=v=>L.peakZone(g,v).z;
   info.radial=ports[0].radial+ports[1].radial;
   const rings=g.fullRadial;
   const pupilPhase=rings?.outerPitch_um?k0*p.pupilNA*rings.outerPitch_um*1e-6:null;
   const radialSymbol=pupilPhase?2*Math.sin(pupilPhase/2):0;
   const radialMesh=rings?{innerRings:rings.innerRings,outerRings:rings.outerRings,
     innerPitch_um:rings.innerPitch_um,outerPitch_um:rings.outerPitch_um,pupilPhase,
     pupilLaplacian:pupilPhase?(radialSymbol/pupilPhase)**2/(p.pumpRadial4?1-radialSymbol**2/12:1):null}:null;
   return {causal:{...info,stored,dt_fs:dt*1e15,full:p.fullPump,radialMesh,
      drudeZero_cm3:b.n*b.n/de*1e-6,
      source:p.fullPump?{A:pulseBandwidth(p.width,p.chirpA),B:pulseBandwidth(p.widthB,p.chirpB)}:null,
      inputModel:p.fullPump?p.pumpLaunch:null,radius_um:g.rmax*1e6,left_um:pump.left*1e6,right_um:pump.right*1e6,nz,nr:n,
      marked:pump.marked,minDz_nm:quantum*1e9,maxDz_nm:Math.max(...sizes)*quantum*1e9,A:upstream?.parts[0]??fields[0].parts,B:upstream?.parts[1]??fields[1].parts},
    upstream:upstream?.stats,
    upstreamAbs:upstream?upstream.stats.absorbed[0]+upstream.stats.absorbed[1]:0,
    stored,radial:info.radial,reflected:ports[0].reflected+ports[1].reflected,A:ports[0],B:ports[1],energyA,energyB,fromA,fromB,backWave,
    zA:peak(energyA),zB:peak(energyB),zBA:peak(fromA),writeOnSeed:L.sumVolume(g,fromA)*1e6,
    seedOnWrite:L.sumVolume(g,fromB)*1e6,plasmaAbs,liquidAbs,crossTPA,impactPairs,
    enz:b.n*b.n/de};
 }
 return {step,finish,tags,birthA,phase:{kerr:0,drude:0,wave},returned:()=>({returnA,returnB})};
}
// A uniform plasma slab is solved exactly by the axial two-port.
// Refine where the pilot permittivity varies between adjacent slab centres.
function gradeFull(p,pilot,coupling,k0){
 const {g,b,field}=pilot,{start,sizes}=g.pump,{nr}=g,end=start+sizes.length;
 const quantum=.40e-6/p.gridZ,padding=.60e-6,marks=[];
 const liquid=p.meltOptics==="liquid";
 const gradients=vec(sizes.length);
 for(let i=start;i<end-1;i++){
   let largest=0;
   for(let j=0;j<nr;j++){
     const a=i*nr+j,next=a+nr;
     const plasma=coupling*1e6*Math.abs(field.nMax[next]-field.nMax[a]);
     const phase=liquid?104*Math.abs(field.melt[next]-field.melt[a]):0;
     largest=Math.max(largest,plasma+phase);
   }
   const gradient=largest/(g.z[i+1]-g.z[i]),local=i-start;
   gradients[local]=Math.max(gradients[local],gradient);
   gradients[local+1]=Math.max(gradients[local+1],gradient);
 }
 for(let i=start;i<end;i++){
   const h=Math.sqrt(p.adaptPhase*b.n/(k0*gradients[i-start]));
   let maximum=16;
   while(maximum>1&&maximum*quantum>h)maximum/=2;
   if(maximum===16)continue;
   const left=g.Z[i]-padding,right=g.Z[i+1]+padding,last=marks.at(-1);
   if(last&&last[1]>=left&&last[2]===maximum)last[1]=Math.max(last[1],right);
   else marks.push([left,right,maximum]);
 }
 return marks;
}

function refine(p,pilot){
 const {g,b,field}=pilot,k0=2*pi/(p.lambda*1e-9),w=k0*c;
 const coupling=q*q/(e0*.18*9.1093837e-31*(w*w+9e28));
 if(p.fullPump)return gradeFull(p,pilot,coupling,k0);
 const padding=.60e-6,marks=[];
 const {start,sizes}=g.pump;
 for(let i=start;i<start+sizes.length;i++){
   let largest=0;
   for(let j=0;j<g.nr;j++){
     const a=i*g.nr+j,n=field.nMax[a]*1e6;
     const f=p.meltOptics==="liquid"?field.melt[a]:0;
     largest=Math.max(largest,coupling*n+f*104);
   }
   if(k0*g.dz[i]*largest/b.n>p.adaptPhase){
     const left=g.Z[i]-padding,right=g.Z[i+1]+padding,last=marks.at(-1);
     if(last&&last[1]>=left)last[1]=Math.max(last[1],right);
     else marks.push([left,right]);
   }
 }
 return marks;
}
root.CausalPump={bessel,refine,layout,fullRings,guardQueue,clock,pupilPhase,pulseBandwidth,chirpPhase,launch,surfaceLaunch,diffraction,padeDiffraction,radialLink,slab,make};
if(typeof module!=="undefined")module.exports=root.CausalPump;
})(globalThis);
