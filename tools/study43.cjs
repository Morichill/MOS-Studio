"use strict";
const X=require("../src/oxygen.js"),{write}=require("./study41.cjs");
function run(c=require("../examples/oxygen43.json")){
 const {tables,summary}=X.simulate(c);
 for(const [name,rows] of Object.entries(tables))write("oxygen43-"+name,rows);
 for(const r of tables.metrics)console.log(r.state,r.removed_pct,r.ppmN,r.corePpmN,r.layerNppm,r.delta_mV);
 return summary;
}
if(require.main===module)run();
module.exports={run};
