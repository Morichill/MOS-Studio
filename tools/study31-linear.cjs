"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),L=globalThis.Laser,C=globalThis.CausalPump;
process.chdir(path.join(__dirname,".."));

const cases=[
 ["z1-r1",{gridZ:1,gridR:1}],["z1-r2",{gridZ:1,gridR:2}],
 ["z2-r1",{gridZ:2,gridR:1}],["z2-r2",{gridZ:2,gridR:2}],
 ["z3-r3",{gridZ:3,gridR:3}],["z4-r4",{gridZ:4,gridR:4}],
 ["z1-r2-c4",{gridZ:1,gridR:2,pumpRadial4:true}],["z2-r2-c4",{gridZ:2,gridR:2,pumpRadial4:true,pumpDiffraction:2}],
 ["z2-r3-c4",{gridZ:2,gridR:3,pumpRadial4:true,pumpDiffraction:2}],
 ["z2-r3-c4-d4",{gridZ:2,gridR:3,pumpRadial4:true,pumpDiffraction:4}],
 ["z1-r3-c4-d8",{gridZ:1,gridR:3,pumpRadial4:true,pumpDiffraction:8}],
 ["collar90",{gridZ:2,gridR:2,collarA:.9}],["collar110",{gridZ:2,gridR:2,collarA:1.1}]
];
const supplement=process.argv[2];
const selected=supplement?cases.filter(([name])=>name===supplement):cases;
if(!selected.length)throw Error("Unknown linear control.");
const rows=[];
for(const [caseName,change] of selected){
 const p={...L.preset("wangPupil"),...change},b=L.beam(p),g=L.mesh(p,b);
 const k=2*Math.PI*b.n/(p.lambda*1e-9),focus=p.focus*1e-6,{sizes,quantum,start:first}=g.pump;
 const field=C.launch(p,b,g,focus,b.waist,p.vectorPump,g.z[first],true);
 const forward=sizes.slice(1).map((size,i)=>sizes[i]+size);
 const longest=Math.max(...forward)*quantum/2;
 const links=new Map([...new Set(forward)].map(d=>[d,[0,1,2].map(m=>C.radialLink(p,g,m,d*quantum/2,k,longest))]));
 function axisPower(v){
   let total=0;
   for(let m=0;m<3;m++)total+=v.re[m*g.nr]**2+v.im[m*g.nr]**2;
   return total/g.area[0];
 }
 let at=0,peak=axisPower(field),ref=0,goal=null,overlap=null;
 for(let i=1;i<sizes.length;i++)if(Math.abs(g.z[i]-focus)<Math.abs(g.z[ref]-focus))ref=i;
 const expected=C.launch(p,b,g,focus,b.waist,p.vectorPump,g.z[ref],true);
 const ideal=C.launch({...p,collarA:1,sphericalA:0},b,g,focus,b.waist,p.vectorPump,g.z[ref],true);
 for(let i=0;i<sizes.length;i++){
   const flux=axisPower(field);
   if(flux>peak){peak=flux;at=i}
   if(i===ref){
     goal=flux;
     let re=0,im=0;
     for(let j=0;j<field.re.length;j++){
       re+=field.re[j]*expected.re[j]+field.im[j]*expected.im[j];
       im+=field.im[j]*expected.re[j]-field.re[j]*expected.im[j];
     }
     overlap=re**2+im**2;
   }
   if(i<forward.length)for(let m=0;m<3;m++)links.get(forward[i])[m](field.re,field.im,m*g.nr);
 }
 const row={caseName,gridZ:p.gridZ,gridR:p.gridR,collarA:p.collarA,radial4:+p.pumpRadial4,pumpDiffraction:p.pumpDiffraction,axial:sizes.length,radial:g.nr,
   focalZ_um:g.z[ref]*1e6,peakZ_um:g.z[at]*1e6,overlap,axisRelative:goal/axisPower(ideal),
   analyticAxisRelative:axisPower(expected)/axisPower(ideal),bestAxisRelative:peak/axisPower(ideal)};
 rows.push(row);
 console.log(JSON.stringify(row));
}
const file="data/pupil31-linear.csv";
if(supplement){
 const prior=fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
 const [header,row]=X.csv(rows).split("\r\n");
 if(prior[0]!==header)throw Error("Несовместимая таблица линейного контроля.");
 const order=Object.fromEntries(cases.map(([name],i)=>[name,i]));
 const nameOf=line=>JSON.parse(line.split(",")[0]);
 const rowsForFile=prior.slice(1).filter(line=>nameOf(line)!==supplement);
 rowsForFile.push(row);
 rowsForFile.sort((a,b)=>order[nameOf(a)]-order[nameOf(b)]);
 fs.writeFileSync(file,[header,...rowsForFile].join("\r\n")+"\r\n");
}else fs.writeFileSync(file,X.csv(rows)+"\r\n");
