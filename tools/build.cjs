"use strict";
const fs=require("node:fs"),path=require("node:path");
process.chdir(path.join(__dirname,".."));
const read=f=>fs.readFileSync(f,"utf8").replace(/\r\n/g,"\n");
const sources={green:"Green-2008",li:"Si-Li-293K",jellison:"GaAs-Jellison",adachi:"GaAs-Adachi",kawa:"GaN-Kawashima"};
const table={};
for(const [k,file] of Object.entries(sources)){
 const data=read("source/"+file+".yml").split(/\r?\n/).filter(s=>/^\s+[0-9]/.test(s))
  .map(s=>s.trim().split(/\s+/).map(Number)).map(([l,n,d])=>[+(l*1000).toFixed(5),n,d||0]).filter(([l])=>l>=240&&l<=1800);
 if(data.length<10||data.some((a,i)=>i&&a[0]<=data[i-1][0]))throw Error("Bad optical data: "+file);
 table[k]=data;
}
fs.writeFileSync("src/constants.js","// Optical constants from refractiveindex.info (CC0), wavelengths nm. See source/.\nglobalThis.OpticalData="+JSON.stringify(table)+";\n");
if(!fs.existsSync("src/main.html"))process.exit(0);
const radiation="globalThis.SiliconRadiationData="+JSON.stringify(JSON.parse(read("source/si-radiation.json")))+";\n";
const core=radiation+["constants","silicon","solver","physics","mos","wave","front","kinetic","causal","prefocus","pair","plasma","device","localization","radiation","charge-scan","experiment","research","evidence"].map(f=>read("src/"+f+".js")).join("\n");
const studyTable=require("./study-table.cjs");
const study={strong:studyTable("strong32"),linear:studyTable("linear32",28),status:require("../data/strong32-status.json")};
const ui="const study32="+JSON.stringify(study).replaceAll("<","\\u003c")+";\n"+
  ["plots","panels","lab","silab","dual","radiation-panel","strong-panel","ui"].map(f=>read("src/"+f+".js")).join("\n");
const html=read("src/main.html").replace("/*STYLES*/",()=>read("src/style.css")+"\n"+read("src/design.css"))
 .replace("/*ENGINE*/",()=>core).replace("/*APPLICATION*/",()=>ui);
fs.writeFileSync("MOS-Studio-2.html",html);
