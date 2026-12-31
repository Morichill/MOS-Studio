"use strict";
// Reproduce a published job independently of its position in the queue.
// All physical arrays and conservation diagnostics must match.
const assert=require("node:assert/strict");
const E=require("../src/emc.js"),{cases}=require("./cases38.cjs"),{load}=require("./study38.cjs");
const name=process.argv[2]||"t_rf6d8_s0";
if(!Object.hasOwn(cases,name))throw Error("Specify an EMC case");
const stored=load(name);
if(!stored)throw Error("Study checkpoint missing");
const cuts=require("./study38.cjs").cuts(name);
const fresh=cuts?require("../src/relax.js").branches(cases[name],cuts):E.simulate(cases[name]);
for(const key of ["summary","trace","blocks","background","config","branches"])assert.deepEqual(fresh[key],stored[key]);
console.log("Reproduced",name,"including",fresh.trace.length,"time bins and",fresh.blocks.length,"groups");
