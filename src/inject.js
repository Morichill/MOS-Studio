"use strict";
// Open contacts and light impulses. The source stream is independent of
// flight/scattering order, allowing a paired dark trajectory at every bias.
const {q}=require("./physics.js");
const V=require("./valleys.js");
const J=require("./junction.js");
const I=require("./illumination.js");
function hash(x){
 x=Math.imul(x^(x>>>16),0x7feb352d);
 x=Math.imul(x^(x>>>15),0x846ca68b);
 return (x^(x>>>16))>>>0;
}
function stream(seed){
 let x=seed|0;
 return ()=>{x=(x+0x9e3779b9)|0;return (hash(x)+.5)/4294967296};
}
function at(g,a,rand){
 const i=(a/g.nz)|0,j=a%g.nz;
 return [g.X[i]+rand()*g.dx[i],g.Z[j]+rand()*g.dz[j]];
}
function carrier(band,x,y,z,norm){
 return {band,px:x*norm,py:y*norm,pz:z*norm};
}
function pair(E,rand){
 const e=Math.floor(rand()*6),h=rand()<1/(1+(.16/.49)**1.5)?6:7;
 // Direct the two opposite reduced momenta isotropically. Use a
 // density-of-states mass partition; momentum can go to the phonon.
 const en=E*V.bands[h].md/(V.bands[h].md+V.bands[e].md);
 const z=2*rand()-1,phi=2*Math.PI*rand(),s=Math.sqrt(1-z*z);
 const x=s*Math.cos(phi),y=s*Math.sin(phi);
 return [carrier(e,x,y,z,Math.sqrt(V.gamma(en,V.bands[e].alpha))),
         carrier(h,x,y,z,-Math.sqrt(E-en))];
}
function pulse(p,g,l,cfg,optical=I.illuminate(p,g,l)){
 const source=[];
 const rand=stream(hash(cfg.seed^0x5f3759df)),report=optical.report;
 const Eg=1.17-4.73e-4*p.temperature_K**2/(p.temperature_K+636);
 const components=[];
 for(let m=0;m<5;m++){
   const clock=optical.clock[m],cdf=new Float64Array(g.k);
   let count=0;
   for(let a=0;a<g.k;a++){
     count+=optical.density[m][a]*g.area[a]*p.width_um;
     cdf[a]=count;
   }
   if(!count)continue;
   const energy=Math.max(0,(m<2?1:2)*report.photon/q-Eg);
   const mac=Math.max(cfg.minPhoto,Math.ceil(count/cfg.weight));
   if(!Number.isSafeInteger(mac)||source.length+mac>cfg.capacity/2)throw Error("Optical ensemble exceeds capacity");
   const equal=cfg.pairs&&cfg.pairs!=="none";
   const weight=equal?cfg.weight:count/mac;
   const component={slot:m,pairs:count,particles:mac,weight,energy_eV:energy};
   if(equal)component.lastWeight=count-(mac-1)*weight;
   components.push(component);
   for(let i=0;i<mac;i++){
     const w=equal&&i===mac-1?component.lastWeight:weight;
     const fraction=equal?(i*weight+rand()*w)/count:(i+rand())/mac;
     const [x,z]=at(g,V.pick(cdf,fraction),rand);
     let t;
     if(clock.rect)t=rand()-.5;
     else do{
       t=Math.sqrt(-Math.log(rand())/(4*Math.LN2))*Math.cos(2*Math.PI*rand());
     }while(Math.abs(t)>3);
     const [electron,hole]=pair(energy,rand);
     source.push({x,z,electron,hole,weight:w,time:clock.t+t*clock.w,
                  tag:hash(source.length^cfg.seed^0xf1ed1e5d)});
   }
 }
 source.sort((a,b)=>a.time-b.time);
 return {source,report,components};
}
function baths(device,cfg){
 const {g,p,n,h}=device;
 const rand=stream(hash(cfg.seed^0xd90a72b3)),contact=stream(hash(cfg.seed^0xe1414a45));
 const bath=[false,true].map(hole=>V.reservoir(p.temperature_K,hole));
 const {ni}=J.material(p);
 function populate(bank){
   let id=0;
   for(let sign=0;sign<2;sign++){
     const values=sign?h:n,expected=values.reduce((sum,z)=>sum+z,0);
     if(!expected)continue;
     const equal=cfg.pairs&&cfg.pairs!=="none";
     const count=Math.ceil(expected/cfg.weight),weight=equal?cfg.weight:expected/count;
     if(count>cfg.capacity)throw Error("Initial ensemble exceeds capacity");
     let a=0,limit=values[0];
     for(let i=0;i<count;i++){
       const w=equal&&i===count-1?expected-i*weight:weight;
       const value=equal?i*weight+rand()*w:(i+rand())*weight;
       while(a<g.k-1&&value>limit)limit+=values[++a];
       const [x,z]=at(g,a,rand);
       bank.add(x,z,V.thermal(bath[sign],rand),w,hash(++id^cfg.seed),0);
     }
   }
 }
 const ports=[];
 for(let t=0;t<2;t++)for(let sign=0;sign<2;sign++){
   const cdf=[],layers=[];
   let flux=0;
   for(let j=0;j<g.j0;j++){
     const d=g.dop[(t?g.nx-1:0)*g.nz+j];
     const density=ni*Math.exp((sign?-1:1)*Math.asinh(d/(2*ni)));
     const incident=cfg.reservoir==="fd"?V.fermiReservoir(p.temperature_K,!!sign,density):bath[sign];
     layers.push(incident);
     flux+=density*g.dz[j]*p.width_um*incident.speed;
     cdf.push(flux);
   }
   ports.push({t,sign,cdf,layers,flux,rate:flux/cfg.weight,phase:contact()});
 }
 let sequence=0;
 function inject(bank,dt,into){
   for(const port of ports){
     const n=port.rate*dt;
     port.phase+=n;
     while(port.phase>=1){
       port.phase--;
       const j=V.pick(port.cdf,contact()),z=g.Z[j]+contact()*g.dz[j];
       const x=port.t?g.r:-g.r,side=port.t?-1:1;
       const momentum=V.thermal(port.layers[j],contact,side);
       const key=hash((++sequence)^cfg.seed^0xa923b421);
       bank.add(x,z,momentum,cfg.weight,key,port.phase/port.rate);
       into[port.t]+=port.sign?cfg.weight:-cfg.weight;
     }
   }
 }
 return {populate,inject,fluxes:ports.map(p=>p.flux)};
}
module.exports={hash,stream,at,pair,pulse,baths};
