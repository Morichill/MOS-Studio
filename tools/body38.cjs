"use strict";
// Geometry check independent of the current targets. A mobile-hole
// inventory in a central column is a diagnostic, not a process cross-section.
const {teng}=require("./cases38.cjs");
const P=require("../src/pic.js"),J=require("../src/junction.js"),D=require("../src/drift.js");
const {groupSources,settings}=require("../src/emc.js");
const {csv}=require("../src/experiment.js"),path=require("node:path"),fs=require("node:fs");
function inventory(g,p,s){
 let filled=0,neutral=0,peak=0,total=0,totalBody=0;
 const i=g.nx>>1;
 for(let a=0;a<g.k;a++){
   if(g.dop[a]>=0)continue;
   const val=s.y[a*3+2],ratio=val/(-g.dop[a]);
   total+=val*g.area[a]*p.width_um;
   totalBody-=g.dop[a]*g.area[a]*p.width_um;
   if(Math.floor(a/g.nz)!==i)continue;
   const dz=g.dz[a%g.nz];
   filled+=ratio*dz;peak=Math.max(peak,ratio);
   if(ratio>=.5)neutral+=dz;
 }
 return {filled,neutral,peak,total,totalBody};
}
function scan(){
 const rows=[];
 for(const thickness of [60,70,80,90,100,110,120,130,140,160,180,200]){
   for(const density of [1e17,3e17,6e17,1e18,1.5e18]){
     for(const junction of [16,24,36]){
       const config=teng(0,.6,0,{device:{junction_nm:junction,film_nm:thickness,acceptors_cm3:density,
         nz:Math.ceil(thickness/5),nx:9,access:8}});
       const cfg=settings(config),p=cfg.device,g=P.grid(p),d=D.make(p,g);
       const equilibrium=d.equilibrium(0,0),initial=inventory(g,p,equilibrium);
       const off=d.ramp(equilibrium,d.target),a=inventory(g,p,off);
       const on=d.dc({...d.target,gate:1}),b=inventory(g,p,on);
       const sources=groupSources(cfg,g);
       const pairs=sources.reduce((s,v)=>s+v.count*v.optical.report.born,0);
       rows.push({thickness_nm:thickness,acceptors_cm3:density,junction_nm:junction,
         atRest_nm:initial.neutral,atRestFrac:initial.peak,off_nm:a.neutral,offFrac:a.peak,
         on_nm:b.neutral,onFrac:b.peak,offH:a.total,onH:b.total,dopantCount:a.totalBody,
         off_mA:off.current[1]*20,on_mA:on.current[1]*20,pairs});
     }
   }
 }
 return rows;
}
if(require.main===module){
 const rows=scan();
 fs.writeFileSync(path.resolve(__dirname,"../data/inventory38.csv"),csv(rows)+"\n");
 console.log(rows.length,"geometries;",rows.filter(r=>r.off_nm>0).length,"with mobile holes at VGS=0");
}
module.exports={inventory,scan};
