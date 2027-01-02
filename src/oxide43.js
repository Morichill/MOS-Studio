"use strict";
// VO + Oi <-> VO2 in a closed cylindrical control volume. All times in s,
// densities in cm^-3, diffusion coefficients in cm^2/s, spatial grid in µm.
const A=require("./hydrogen42.js"),K=require("./anneal41.js"),H=require("./heating41.js");
const F=require("./source43.js");
const vec=n=>new Float64Array(n);
function rates(c,T){
 const kT=T*K.kB;
 const D=6*Math.exp(-c.barrierVO_eV/kT);
 const O=.13*Math.exp(-2.53/kT);
 const capture=K.cap*(D+O);
 // Dilute mass action; reverseScale absorbs entropy and site multiplicity.
 const reverse=c.reverseScale*capture*F.sites_cm3*Math.exp(-c.bind_eV/kT);
 return {D,O,capture,reverse};
}
function observe(c,g,lut,out,T0){
 const generate=F.observer(c,g,lut,out,T0),ambient=rates(c,T0);
 const walks=Array.from(lut.t,d=>rates(c,T0+d));
 const channels=["D","O","reverse"].map(key=>({
    integral:out[key]=vec(g.k),previous:vec(g.k),
    grid:Float64Array.from(walks,v=>v[key]-ambient[key])
 }));
 return function integrate(enthalpy,dt,n,pairs){
   generate(enthalpy,dt,n,pairs);
   for(const {integral,previous,grid} of channels){
     for(let k=0;k<g.k;k++){
       const z=enthalpy[k]/lut.step,i=z|0;
       const next=grid[i]+(z-i)*(grid[i+1]-grid[i]);
       integral[k]+=.5*dt*(next+previous[k]);previous[k]=next;
     }
   }
 };
}
// Nested 1:2:4 finite volumes, uniform sampling across the focus,
// smooth sinh tails to both physical surfaces and fixed radial extent.
function mesh(c,opt={}){
 const L=c.refinement,zScale=L*(opt.axial??1),rScale=L*(opt.radial??1);
 const z=[],f=c.focus_um,span=Math.max(2.4,4.8*c.waist_um);
 const lo=Math.max(0,f-span),hi=Math.min(351,f+span);
 const n=Math.max(12,Math.ceil((hi-lo)/Math.max(.09,c.waist_um/6)));
 const h=(hi-lo)/n;
 function tail(d,reverse){
   if(d<1e-8)return;
   const u=Math.asinh(d/1.5),count=Math.ceil(1.5*u/h)*zScale;
   for(let j=0;j<count;j++){
     const x=1.5*Math.sinh(u*(reverse?count-j:j+1)/count);
     z.push((reverse?lo-x:hi+x)*1e-6);
   }
 }
 tail(lo,true);
 for(let i=0;i<=n*zScale;i++)z.push((lo+(hi-lo)*i/(n*zScale))*1e-6);
 tail(351-hi,false);
 z[0]=0;z[z.length-1]=351e-6;
 return {z:Float64Array.from(z),nr:44*rScale,rays:64*(opt.rays??rScale),stretch:.62};
}
function heat(c,options={}){
 const nested=c.refinement?{solidMesh:mesh(c,options),
   temporal:(options.temporal??1)*c.refinement/[.6,1,1.8][c.quality-1]}:{};
 return !c.energy_nJ?null:H.pulse(c,{wave:c.propagation==="wave",initial_K:c.bath_K,
   observer:(...args)=>observe(c,...args),...options,...nested});
}
// Integrate cell averages over the intersections instead of interpolating
// the peak reaction rates as point values on mismatched grids.
function overlap(low,high){
 const w=[];
 let j=0;
 for(let i=0;i<low.length-1;i++){
   const L=low[i],U=low[i+1],row=[];
   while(j+2<high.length&&high[j+1]<=L)j++;
   for(let a=j;a<high.length-1&&high[a]<U;a++){
     const v=Math.min(U,high[a+1])-Math.max(L,high[a]);
     if(v>0)row.push([a,v/(U-L)]);
   }
   w.push(row);
 }
 return w;
}
function prepare(c,g,h){
 const edges=A.radialEdges(c,h),rings=edges.length-1,n=g.x.length,m=n*rings;
 const area=edges.map(r=>r*r),volume=vec(rings),weight=vec(rings);
 const b=rates(c,c.bath_K),source=F.create(c).rate(c.bath_K);
 const D=vec(m).fill(b.D),O=vec(m).fill(b.O),reverse=vec(m).fill(b.reverse);
 const thermal=vec(m).fill(c.seconds*source),photo=vec(m),Tmax=vec(n).fill(c.bath_K);
 let pulseHazard=0;
 const wz=h?overlap(g.faces,h.g.Z.map(z=>z*1e6)):null,wr=h?overlap(area,h.g.R.map(r=>(r*1e6)**2)):null;
 for(let j=0;j<rings;j++){
   volume[j]=area[j+1]-area[j];weight[j]=edges[j+1]<=c.radius_um?volume[j]/c.radius_um**2:0;
   if(!h)continue;
   for(let i=0;i<n;i++){
     const k=j*n+i;
     for(const [z,az] of wz[i]){
       Tmax[i]=Math.max(Tmax[i],h.maxima[z]);
       for(const [r,ar] of wr[j]){
         const a=z*h.g.nr+r,f=c.pulses*az*ar;
         thermal[k]+=f*h.thermalFP[a];photo[k]+=f*h.photoFP[a];
         D[k]+=f*h.D[a]/c.seconds;O[k]+=f*h.O[a]/c.seconds;
         reverse[k]+=f*h.reverse[a]/c.seconds;
         pulseHazard=Math.max(pulseHazard,h.reverse[a]+K.cap*(h.D[a]+h.O[a])*c.oxygen_cm3);
       }
     }
   }
 }
 const u={n,m,edges,weight,volume,rings,D,O,reverse,thermal,photo,Tmax,pulseHazard};
 u.faces=A.faces(g,u,D);u.oxygenFaces=A.faces(g,u,O);
 return u;
}
// Exact Riccati step. Let a=[VO], b=[Oi], q=[VO2]. On a reaction
// substep both a+q and b+q are constant. d(q-q0)/dt = F - B*y + k*y².
// The contrast in the OLD and NEW populations evolves by a common
// integrating factor, so labels are not erased when q is dissociated.
function exchange(s,i,k,r,dt){
 const a=s.old[i]+s.fresh[i],q=s.bound[i]+s.recent[i],b=s.o[i],total=a+q;
 if(!total||(!k&&!r))return;
 // B² - 4kF includes the oxygen stored in both bound populations.
 const B=k*(a+b)+r,disc=Math.sqrt((k*(a-b))**2+r*(2*k*(a+b+2*q)+r));
 const e=disc*dt,u=e>1e-8?-Math.expm1(-e)/disc:dt*(1-.5*e);
 const den=1+.5*(B-disc)*u;
 const net=(k*a*b-r*q)*u/den;
 const bound=Math.min(total,Math.max(0,q+net));
 const mix=Math.exp(.5*(k*(a-b)-r-disc)*dt)/den;
 // A reversible 2x2 transition matrix acts on each tagged population.
 const toPair=Math.min(1,Math.max(0,(bound-mix*q)/total));
 const toSingle=Math.min(1,Math.max(0,((total-bound)-mix*a)/total));
 const x=toPair*s.old[i]-toSingle*s.bound[i],y=toPair*s.fresh[i]-toSingle*s.recent[i];
 s.old[i]-=x;s.bound[i]+=x;s.fresh[i]-=y;s.recent[i]+=y;
 s.o[i]=Math.max(0,b-x-y);
}
// Prompt loss precedes capture. In the oxygen-rich limit each surviving
// vacancy is captured by one Oi. A specified fraction of the escaping Si
// interstitials instead returns to VO or VO2, weighted by population.
function supply(s,i,d,returns){
 if(!d)return;
 const a=s.old[i]+s.fresh[i],q=s.bound[i]+s.recent[i];
 const f=a+q?Math.min(1,returns*d/(a+q)):0;
 if(f){
   s.removed[i]+=f*(a+q);s.dimer[i]+=f*q;s.o[i]+=f*a;
   s.old[i]*=1-f;s.bound[i]*=1-f;s.fresh[i]*=1-f;s.recent[i]*=1-f;
 }
 if(d>s.o[i])throw RangeError("Недостаточно межузельного кислорода для захвата вакансий. Уменьшите дозу.");
 s.o[i]-=d;s.fresh[i]+=d;
}
function integrate(c,g,u,branch="both",options={}){
 const {m,n,volume,edges,weight,rings}=u;
 const therm=branch==="both"||branch==="thermal"||branch==="dark";
 const light=branch==="both"||branch==="photo";
 const s={old:vec(m),bound:vec(m),fresh:vec(m),recent:vec(m),o:vec(m).fill(c.oxygen_cm3),
   removed:vec(m),dimer:vec(m)};
 const added=vec(m),work=vec(m);
 let any=false,maxSupply=0;
 const steps=options.steps??[40,80,160][c.quality-1];
 if(!Number.isInteger(steps)||steps<1)throw RangeError("Нужно целое число шагов.");
 for(let k=0;k<m;k++){
   s.old[k]=g.initial[k%n];
   const z=added[k]=c.survival*((therm?u.thermal[k]:0)+(light?u.photo[k]:0));
   if(!Number.isFinite(z)||s.old[k]+z>1e16)throw RangeError("За пределами модели до 10¹⁶ см⁻³ центров. Уменьшите выход или энергию.");
   if(z>0)any=true;
   maxSupply=Math.max(maxSupply,z/c.oxygen_cm3);
 }
 const dt=c.seconds/steps;
 for(let t=0;t<steps;t++){
   if(any)for(let k=0;k<m;k++)supply(s,k,added[k]/(2*steps),c.iReturn);
   A.diffuse(s.old,u.faces,u,dt,work);
   if(any)A.diffuse(s.fresh,u.faces,u,dt,work);
   A.diffuse(s.o,u.oxygenFaces,u,dt,work);
   for(let k=0;k<m;k++){
     exchange(s,k,K.cap*(u.D[k]+u.O[k]),u.reverse[k],dt);
     if(any)supply(s,k,added[k]/(2*steps),c.iReturn);
   }
 }
 const x=K.inventory(c,g);
 x.parent.fill(0);x.oxygen.fill(0);
 for(const key of ["oldVO","newVO","oldVO2","newVO2","annihilated","O2i"])x[key]=vec(n);
 let V0=0,V1=0,O0=0,O1=0;
 for(let k=0;k<m;k++){
   const i=k%n,j=(k/n)|0,w=weight[j],vol=g.dx[i]*volume[j]/edges.at(-1)**2;
   const a=s.old[k]+s.fresh[k],q=s.bound[k]+s.recent[k];
   V0+=vol*(g.initial[i]+added[k]);V1+=vol*(a+q+s.removed[k]);
   O0+=vol*(c.oxygen_cm3+g.initial[i]);O1+=vol*(s.o[k]+a+2*(q+s.dimer[k]));
   x.parent[i]+=w*a;x.product[i]+=w*q;x.oxygen[i]+=w*s.o[k];x.created[i]+=w*added[k];
   x.oldVO[i]+=w*s.old[k];x.newVO[i]+=w*s.fresh[k];
   x.oldVO2[i]+=w*s.bound[k];x.newVO2[i]+=w*s.recent[k];
   x.annihilated[i]+=w*s.removed[k];x.O2i[i]+=w*s.dimer[k];
 }
 const check={V:Math.abs(V1-V0)/V0,O:Math.abs(O1-O0)/O0,steps,rings,maxSupply};
 if(!(Math.max(check.V,check.O)<1e-6))throw Error("Нарушен интегральный баланс вакансий или кислорода.");
 return {s:x,check};
}
module.exports={rates,observe,mesh,heat,overlap,prepare,exchange,supply,integrate};
