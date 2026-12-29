"use strict";
const {test}=require("node:test");
const assert=require("node:assert/strict");
const X=require("../src/experiment.js"),L=globalThis.Laser;
function model(params={}){
 return {...L.preset("wangSurface"),energy:.01,energyB:.02,widthB:.2,delayB:.1,tail:3,
   focus:10,focusB:10,probeZ:10,depth:20,pumpSpan:3,...params};
}
test("Lossless prefocal propagation preserves power at the handoff",()=>{
 const p=model({alpha:0,beta:0,kerr:0});
 const connected=X.run(p);
 assert.ok(connected.pair.upstream);
 assert.equal(connected.pair.upstreamAbs,0);
 assert.ok(Math.abs(connected.pair.upstream.port[0]/(p.energy*1e-9*connected.b.eff)-1)<1e-10);
 assert.ok(connected.check.optical<1e-9);
});
test("Prefocal absorption closes the surface-to-port optical energy budget",()=>{
 const r=X.run(model()),{pair,b}=r;
 assert.ok(pair.upstreamAbs>0&&pair.upstream.two>0);
 assert.ok(pair.upstream.port[0]>0&&pair.upstream.port[1]>0);
 const total=pair.upstream.port.reduce((sum,v)=>sum+v,0)+pair.upstreamAbs;
 assert.ok(Math.abs(total/(b.eff*b.energy)-1)<1e-10);
 assert.ok(r.check.optical<1e-9&&r.check.thermal<1e-8);
 assert.ok(X.summary(r).foreDensity_cm3>0);
});
