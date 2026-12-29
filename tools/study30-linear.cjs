"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser,C=globalThis.CausalPump;
process.chdir(path.join(__dirname,".."));

const rows=[];
for(const [caseName,gridR,outerGridR,pumpDiffraction=1] of [
 ["base",1,1],["inner2",2,.5],["outer2",1,2],["both2",2,1],["both3",3,1],["both2-d4",2,1,4],["both3-d4",3,1,4],["both3-d8",3,1,8]
]){
 const p={...L.preset("wangFull"),gridR,outerGridR,pumpDiffraction};
 const b=L.beam(p),g=L.mesh(p,b),focus=p.focus*1e-6;
 const discrete=C.surfaceLaunch(p,b,g,focus,b.waist);
 const analytic=C.launch(p,b,g,focus,b.waist,p.vectorPump,g.z[g.pump.start],true);
 let innerReal=0,innerImag=0,shape=0,refR2=0,gridR2=0,refCore=0,gridCore=0,centerIntensityRatio=0;
 for(let j=0;j<g.nr;j++){
   let exact=0,numerical=0;
   for(let m=0;m<discrete.re.length/g.nr;m++){
     const a=m*g.nr+j,x=discrete.re[a],y=discrete.im[a],u=analytic.re[a],v=analytic.im[a];
     innerReal+=x*u+y*v;innerImag+=y*u-x*v;
     exact+=u*u+v*v;numerical+=x*x+y*y;
   }
   if(!j)centerIntensityRatio=numerical/exact;
   const core=Math.max(0,Math.min(1,((1e-6)**2-g.R[j]**2)/(g.R[j+1]**2-g.R[j]**2)));
   refCore+=core*exact;gridCore+=core*numerical;
   shape+=Math.abs(numerical-exact);
   refR2+=exact*g.radius[j]**2;gridR2+=numerical*g.radius[j]**2;
 }
 const row={caseName,gridR,outerGridR,pumpDiffraction,radial:g.nr,innerPitch_um:g.fullRadial.innerPitch_um,
   outerPitch_um:g.fullRadial.outerPitch_um,overlap:innerReal**2+innerImag**2,
   intensityDistance:shape/2,refCore,gridCore,centerIntensityRatio,analyticRms_um:Math.sqrt(refR2)*1e6,discreteRms_um:Math.sqrt(gridR2)*1e6};
 rows.push(row);
 console.log(JSON.stringify(row));
}
fs.writeFileSync("data/radial30-linear.csv",X.csv(rows)+"\r\n");
