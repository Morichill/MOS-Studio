"use strict";
// Rebuild the four native desktop datasets, or a requested subset.
const fs=require("node:fs"),path=require("node:path");
const study=require("../src/passivate.js"),X=require("../src/experiment.js");
const names=Object.keys(require("../tests/examples41.cjs")).map(s=>s.slice(0,-5));
function write(name,rows){
 fs.writeFileSync(path.join(__dirname,"..","data",name+".csv"),X.csv(rows)+"\r\n");
}
function run(name){
 if(!names.includes(name))throw Error("Unknown study: "+name);
 const {tables,summary}=study.simulate(require("../examples/"+name+".json"));
 for(const [key,rows] of Object.entries(tables))write(name+"-"+key,rows);
 console.log(name,summary.diagnostics);
 return summary;
}
if(require.main===module){
 for(const name of process.argv.length>2?process.argv.slice(2):names)run(name);
}
module.exports={run,write};
