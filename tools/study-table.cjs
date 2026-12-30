"use strict";
const fs=require("node:fs"),path=require("node:path");
// Study tables use JSON scalars, without embedded commas or newlines.
module.exports=function studyTable(name,expected){
 const [head,...lines]=fs.readFileSync(path.resolve(__dirname,"../data",name+".csv"),"utf8").trim().split(/\r?\n/);
 const names=head.split(",");
 if(expected!=null&&lines.length!==expected)throw Error("Неполная серия "+name);
 return lines.map(line=>{
   const values=line.split(",");
   if(values.length!==names.length)throw Error("Некорректная серия "+name);
   return Object.fromEntries(names.map((key,i)=>[key,values[i]?JSON.parse(values[i]):null]));
 });
};
