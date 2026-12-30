"use strict";
const path=require("node:path"),fs=require("node:fs");
const X=require("../src/experiment.js"),linearPupil=require("./pupil-control.cjs");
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
 const row=linearPupil(caseName,change);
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
