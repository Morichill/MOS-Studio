"use strict";
const fs=require("node:fs"),assert=require("node:assert/strict"),path=require("node:path");
const clean=file=>fs.readFileSync(file,"utf8").replaceAll("\r","");
assert.equal(clean(process.argv[2]),clean(path.join(__dirname,"../data/record33-range.csv")));
console.log("All 882 uncertainty blocks reproduced.");
if(process.argv[3]){
 assert.equal(clean(process.argv[3]),clean(path.join(__dirname,"../data/memory33-range.csv")));
 console.log("All 4221 spatial blocks reproduced.");
}
