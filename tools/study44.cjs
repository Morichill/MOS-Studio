"use strict";
// Rebuild the desktop example and the standalone comparison data from source.
const X=require("../src/oxygen.js"),{write}=require("./study41.cjs");
function run(input=require("../examples/oxygen44.json"),prefix="oxygen44"){
 const {tables,summary}=X.simulate(input);
 for(const [name,rows] of Object.entries(tables))write(prefix+"-"+name,rows);
 const r=tables.metrics.at(-1);
 console.log(r.removed_pct,r.atomPpmN,r.atomSPpmN,r.delta_mV);
 return summary;
}
if(require.main===module){
 if(process.argv[2]!=="axis")run();
 run(require("../examples/oxygen44-axis.json"),"oxygen44-axis");
}
module.exports={run};
