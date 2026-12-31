"use strict";
// A dark derivative, independent of the pulse amplitude. Test the resistance
// explanation of the remote bulk contact using charge at the B terminal.
const {save,get}=require("./collect37.cjs"),J=require("../src/junction.js"),D=require("../src/drift.js");
const {q}=require("../src/physics.js"),A=require("node:assert/strict");
const depths=[10,15,20,30,40,60,80,100,120];
const table=[];
for(const depth_um of depths){
 const name="wafer"+depth_um+"z48",run=get(name);
 const p=run.config.device,grid=J.makeGrid(p),d=D.make(p,grid);
 const ports=run.report.transient.ports,s=d.dc(),g=d.target;
 A.ok(Math.abs(s.current[1]-ports.D.dc_mA)<1e-8);
 function slope(delta){
   const b=d.ramp(s,{...g,body:delta}),a=d.ramp(s,{...g,body:-delta});
   return 1000*(b.current[1]-a.current[1])/(2*delta);
 }
 const rho=1/(q*p.acceptors_cm3*p.mobility_p);
 const area_um2=p.width_um*(p.gate_nm+2*p.extension_nm)/1000;
 const resistance=rho*depth_um*1e4/area_um2;
 const gmb_uS=slope(.001),half_uS=slope(.0005);
 const QB_fC=ports.B.Q_fC,QD_fC=ports.D.Q_fC;
 const trans_fC=(QD_fC-ports.S.Q_fC)/2;
 const estimate_fC=-QB_fC*resistance*half_uS*1e-6;
 table.push({name,depth_um,rho,area_um2,resistance,gmb_uS,half_uS,QB_fC,QD_fC,trans_fC,estimate_fC,
    residual_fC:trans_fC-estimate_fC});
 console.log(name,gmb_uS,half_uS,trans_fC,estimate_fC);
}
save("body-gain",table);
