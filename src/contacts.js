"use strict";
// Algebraic reference for the two contact baths, before any DC,
// Monte Carlo or continuation calculation. Each row is one face and
// one carrier type. No fitted current, gain or transport parameters.
const E=require("./emc.js"),P=require("./pic.js"),V=require("./valleys.js"),J=require("./junction.js");

function inspect(raw){
 const cfg=E.settings(raw);
 const {device:p,emc:c,fingers}=cfg,g=P.grid(p,c),{ni}=J.material(p);
 const rows=[],profile=[],T=p.temperature_K,area=p.width_um*fingers;
 const totals={};
 for(const [port,i] of [["S",0],["D",g.nx-1]]){
   for(const [carrier,hole] of [["n",false],["p",true]]){
     const classical=V.reservoir(T,hole);
     let mb=0,fd=0,number=0;
     for(let j=0;j<g.j0;j++){
       const net=g.dop[i*g.nz+j];
       const u=Math.asinh(net/(2*ni));
       const density=ni*Math.exp(hole?-u:u);
       const bath=V.fermiReservoir(T,hole,density);
       const scale=P.Q*density*g.dz[j]*area;
       const mb_mA=scale*classical.speed,fd_mA=scale*bath.speed;
       rows.push({port,carrier,z_nm:g.z[j],dz_nm:g.dz[j],area_um2:area*g.dz[j]*.001,
         net_cm3:net*1e18,density_cm3:density*1e18,eta:bath.eta,edgeOccupation:1/(1+Math.exp(-bath.eta)),
         mb_nm_ps:classical.speed,fd_nm_ps:bath.speed,mb_mA,fd_mA,
         incoming_mA:c.reservoir==="fd"?fd_mA:mb_mA});
       mb+=mb_mA;fd+=fd_mA;number+=density*g.dz[j]*area;
     }
     const key=port+carrier;
     totals[key+"_mb_mA"]=mb;totals[key+"_fd_mA"]=fd;
     totals[key+"_deltaPct"]=100*(fd/mb-1);
     totals[key+"_per_nm"]=number;
     totals[key+"_incoming_mA"]=c.reservoir==="fd"?fd:mb;
   }
 }
 for(let i=0;i<g.nx;i++)for(let j=0;j<g.nz;j++){
   const k=i*g.nz+j;
   profile.push({x_nm:g.x[i],z_nm:g.z[j],dx_nm:g.dx[i],dz_nm:g.dz[j],
     donors_cm3:g.dop[k]*1e18+p.acceptors_cm3,net_cm3:g.dop[k]*1e18,
     ions_cm3:g.ions[k]*1e18});
 }
 return {rows,profile,summary:{temperature_K:T,fingers,area_um2:area*p.junction_nm*.001,
    reservoir:c.reservoir,contact_nm:c.contactDonors_cm3?c.contact_nm:0,
    contactDonors_cm3:c.contactDonors_cm3||p.donors_cm3,...totals}};
}
module.exports={inspect};
