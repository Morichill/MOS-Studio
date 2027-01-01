"use strict";
const A=require("../src/hydrogen42.js"),X=require("../src/compare.js");
const H=require("../src/photoH42.js"),{write}=require("./study41.cjs");
function run(settings={}){
 const {c}=X.setup(settings),photo=H.track();
 if(!c.energy_nJ)throw Error("Для истории носителей нужен импульс.");
 const h=A.heat(c,{sampleCarriers:photo.sample});
 write("charge42",photo.history);
 write("chargeCheck42",[300,400,500,700,900,1100,1300].flatMap(T_K=>
    [0,1e13,1e15,1e17,1e19].map(excess_cm3=>({T_K,excess_cm3,...H.fractions(T_K,excess_cm3)}))));
 write("optics42",[{...h.check,peak_um:h.g.x[h.peakZ??0]*1e6}]);
 console.log(photo.summary());
}
if(require.main===module)run();
module.exports={run};
