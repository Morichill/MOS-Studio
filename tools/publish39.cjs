"use strict";
const {save}=require("./stat38.cjs");
function publish(name,rows,count){
 if(count!==undefined&&rows.length!==count)throw Error("Incomplete "+name+" cohort");
 save(name,rows,39);
}
module.exports={publish};
