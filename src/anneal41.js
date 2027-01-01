"use strict";
// Diffusion-limited vacancy reactions in crystalline Si. D in cm²/s, concentrations
// in cm⁻³, grid faces in µm, all kinetic times in s. See PRB 64,195211 and 72,195207.
const kB=8.617333262145e-5,cap=4*Math.PI*5e-8;
const barriers=Object.freeze({VO:1.8,V2:1.30});
const amplitude=Object.freeze({VO:6,V2:4.4e8/(cap*2.5e17)});
function rates(T,species){
 const D=amplitude[species]*Math.exp(-barriers[species]/(kB*T));
 const DH=5e-3*Math.exp(-.8/(kB*T));
 return {D,DH,k1:cap*(D+DH),k2:cap*D,k3:cap*DH,release:5e12*Math.exp(-1.9/(kB*T))};
}
// Exact local loss in A+B→AB with finite reservoir. Stable at A=B and tiny doses.
function reacted(A,B,dose){
 if(A<=0||B<=0||dose<=0)return 0;
 const a=Math.min(A,B),b=Math.max(A,B),d=b-a;
 if(!d)return a*(a*dose)/(1+a*dose);
 const u=-Math.expm1(-d*dose);
 return a*(b*u/(d+a*u));
}
function gaussian(x,c){
 return c.density_cm3*Math.exp(-.5*((x-c.center_um)/c.sigma_um)**2);
}
function grid(c){
 const faces=[0,.2,1,316,351],m=[1,2,4][c.quality-1];
 function add(x){
   if(x>0&&x<351)faces.push(x);
 }
 // Cosine spacing at emitter/field stop; resolve both shallow H and the VO layer.
 for(const [a,b,n] of [[0,.2,6],[.2,1,10],[1,316,64],[316,351,16]]){
   for(let j=1;j<m*n;j++)add(a+(b-a)*Math.sin(Math.PI*j/(2*m*n))**2);
 }
 const per=4*m;
 for(let j=-7*per;j<7*per;j++)add(c.center_um+(j+.5)*c.sigma_um/per);
 if(c.hydrogen_cm3>0){
   for(let j=1;j<100*m;j++)add(.2+30*(j/(100*m))**1.25);
 }
 if(c.mode==="pulse"){
   for(let j=1;j<60*m;j++)add((c.side==="back"?351:0)+(c.side==="back"?-1:1)*40*(j/(60*m))**1.4);
 }
 // Place the depth of interest at the centre of one cell irrespective of
 // whether it falls between two cuts or exactly on a background grid face.
 const half=Math.min(.1/m,c.sigma_um/(2*per),(c.center_um-1)*.5);
 let sorted=faces;
 if(half>2e-5){
   sorted=faces.filter(x=>Math.abs(x-c.center_um)>half+1e-5);
   sorted.push(c.center_um-half,c.center_um+half);
 }
 sorted.sort((x,y)=>x-y);
 const keep=[];
 for(const a of sorted){
   if(keep.length&&a-keep.at(-1)<1e-5){
     if([.2,1,316,351].includes(a))keep[keep.length-1]=a;
   }else keep.push(a);
 }
 const dx=Float64Array.from(keep.slice(1),(x,i)=>x-keep[i]);
 const x=dx.map((v,i)=>keep[i]+v/2);
 const initial=x.map((u,i)=>{
   const d=.5*Math.sqrt(.6)*dx[i];
   return (5*gaussian(u-d,c)+8*gaussian(u,c)+5*gaussian(u+d,c))/18;
 });
 const index=x.reduce((s,u,i)=>Math.abs(u-c.center_um)<Math.abs(x[s]-c.center_um)?i:s,0);
 return {x,dx,faces:keep,index,initial};
}
function inventory(c,g){
 const n=g.x.length;
 const zero=()=>new Float64Array(n);
 return {parent:g.initial.slice(),product:zero(),hydrogenated:zero(),dihydride:zero(),
   created:zero(),oxygen:zero().fill(c.oxygen_cm3),hydrogen:g.x.map(x=>x<.2?c.hydrogen_cm3:0)};
}
function active(s,i,c){
 return s.parent[i]+s.hydrogenated[i]+(c.species==="V2"?s.product[i]:0);
}
function sample(c,g,s,time_s,pulse=0){
 const i=g.index,parent_cm3=s.parent[i],created_cm3=s.created[i];
 const total=parent_cm3+s.product[i]+s.hydrogenated[i]+s.dihydride[i];
 return {time_s,pulse,converted_pct:total?100*(s.product[i]+s.hydrogenated[i]+s.dihydride[i])/total:0,
   parent_cm3,product_cm3:s.product[i]+s.dihydride[i],hydrogenated_cm3:s.hydrogenated[i],
   created_cm3,active_cm3:active(s,i,c),hydrogen_cm3:s.hydrogen[i],oxygen_cm3:s.oxygen[i]};
}
function budget(c,g,s){
 const sheet=t=>t.reduce((v,r,i)=>v+r*g.dx[i]*1e-4,0);
 const start=sheet(g.initial)+sheet(s.created);
 const err=(a,b)=>Math.abs(a-b)/Math.max(1,a,b);
 const V=sheet(s.parent)+sheet(s.product)+sheet(s.hydrogenated)+sheet(s.dihydride);
 const H=sheet(s.hydrogen)+sheet(s.hydrogenated)+2*sheet(s.dihydride);
 const O=sheet(s.oxygen)+sheet(s.product);
 return {vacancyError:err(start,V),hydrogenError:err(c.hydrogen_cm3*2e-5,H),
   oxygenError:err(351e-4*c.oxygen_cm3,O),originalSheet_cm2:sheet(g.initial),newSheet_cm2:sheet(s.created),
   activeSheet_cm2:sheet(s.parent)+sheet(s.hydrogenated)+(c.species==="V2"?sheet(s.product):0)};
}
// Nonuniform finite volumes with reflecting boundaries, one implicit time step.
function diffuse(u,g,Dt,work){
 if(Dt===0)return;
 const h=Dt*1e8;
 for(let i=0;i<u.length;i++){
   const L=i?2*h/(g.dx[i]*(g.dx[i]+g.dx[i-1])):0;
   const R=i+1<u.length?2*h/(g.dx[i]*(g.dx[i]+g.dx[i+1])):0;
   const den=1+R+(L?L*(1-work[i-1]):0);
   work[i]=R/den;u[i]=(u[i]+(L?L*u[i-1]:0))/den;
 }
 for(let i=u.length-2;i>=0;i--)u[i]+=work[i]*u[i+1];
}
// Backward Euler for the coupled H/VO network. Eliminate free O, then VO
// by the positive quadratic root and solve the scalar hydrogen inventory.
function chemistry(s,i,r,dt){
 const H=s.hydrogen[i],B=s.hydrogenated[i],A=s.parent[i],O=s.oxygen[i];
 if(!A&&!B)return;
 if(H+B<1e-15){
   const loss=reacted(A,O,r.k2*dt);
   s.parent[i]-=loss;s.product[i]+=loss;s.oxygen[i]-=loss;
   return;
 }
 const source=H+B,d=r.release*dt,k=r.k2*dt;
 let l=0,h=source,an,bn,q,w;
 for(let step=0;step<54;step++){
   const u=(l+h)*.5,a=r.k1*dt*u;
   q=r.k3*dt*u;
   const tmp=1+q+d,f=1+a*(1+q)/tmp,y=A+B*d/tmp;
   const b=f+k*(O-y),disc=Math.hypot(b,2*Math.sqrt(f*k*y));
   an=b>=0?2*y/(b+disc):(disc-b)/(2*f*k);
   bn=(B+a*an)/tmp;
   w=u+(1+2*q)*bn-source;
   if(Math.abs(w)<=2e-14*source)break;
   if(w>0)h=u;else l=u;
 }
 const loss=O*(k*an/(1+k*an));
 s.hydrogen[i]=Math.max(0,source-(1+2*q)*bn);
 s.hydrogenated[i]=bn;s.parent[i]=an;
 s.dihydride[i]+=q*bn;s.product[i]+=loss;s.oxygen[i]-=loss;
}
function bath(c,g,options={}){
 const s=options.initial??inventory(c,g),work=new Float64Array(g.x.length),r=rates(c.bath_K,c.species);
 const kinetics=[sample(c,g,s,0)],thermal=[];
 const h=c.hydrogen_cm3>0;
 const growth=options.growth??[.08,.04,.02][c.quality-1];
 const limits=options.outputs??[c.seconds];
 let t=0,dt=Math.min(.01,c.seconds/1000);
 // Include VO diffusion explicitly for the bath. For pulsed runs this step
 // is replaced by a short-migration local limit with a length diagnostic.
 for(const end of limits){
   if(end<=t)throw Error("Времена отбора должны возрастать.");
   while(t<end){
     const u=Math.min(end-t,dt);
     if(h)diffuse(s.hydrogen,g,r.DH*u,work);
     diffuse(s.parent,g,r.D*u,work);
     for(let i=0;i<g.x.length;i++)chemistry(s,i,r,u);
     t=u===end-t?end:t+u;
     dt*=1+growth;
     kinetics.push(sample(c,g,s,t));
   }
   options.observe?.(end,s,g);
 }
 const peak=c.bath_K;
 for(const a of kinetics)thermal.push({time_ns:a.time_s*1e9,axis_K:peak,mean_K:peak,surface_K:peak});
 return {s,kinetics,thermal,Tmax:g.x.map(()=>peak),peak,axisPeak:peak,
   check:{...budget(c,g,s),D_cm2s:r.D,migration_um:1e4*Math.sqrt(2*r.D*t),
     hydrogenLength_um:h?1e4*Math.sqrt(2*r.DH*t):0}};
}
module.exports={rates,kB,cap,barriers,amplitude,reacted,grid,inventory,active,sample,budget,diffuse,chemistry,bath};
