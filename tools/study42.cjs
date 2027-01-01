"use strict";
const X=require("../src/compare.js"),{write}=require("./study41.cjs");
const example=require("../examples/compare42.json");
function run(c=example){
 const {tables,summary}=X.simulate(c);
 for(const [name,rows] of Object.entries(tables))write("compare42-"+name,rows);
 console.log(summary.laserPeak_um,summary.peak_K);
 for(const r of tables.metrics)console.log(r.state,r.ppmN,r.delta_mV,r.share_pct);
 return summary;
}
if(require.main===module)run();
module.exports={run};
