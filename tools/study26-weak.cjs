"use strict";
const path = require("node:path");
const fs = require("node:fs");
const X = require("../src/experiment.js");
const L = globalThis.Laser;
const p = {...L.preset("fastFreeze"), emWave:"iterated", energyB:.02, alpha:0, probeTime:5};
const rows = [];
for (const refinement of [1,2,3,4]) {
  const r = X.run({...p, gridZ:refinement, gridR:refinement, gridT:refinement});
  const b = L.beam(globalThis.PulsePair.second(p));
  const f = p.focusB * 1e-6;
  const length = b.zr * (Math.atan((p.depth * 1e-6 - f) / b.zr) + Math.atan(f / b.zr));
  const exact = b.beta * (b.energy * b.eff)**2 * Math.sqrt(2 * Math.log(2) / Math.PI) *
    length / (Math.PI * b.waist**2 * p.widthB * 1e-12);
  rows.push({
    refinement, nz:r.g.nz, nr:r.g.nr, steps:r.signal.length-1, two_J:r.two,
    weakLimit_J:exact, relativeError:r.two / exact-1,
    opticalResidual:r.check.optical, status:r.status
  });
}
fs.writeFileSync(path.join(__dirname,"../data/wang-weak-grid.csv"),X.csv(rows)+"\r\n");
console.table(rows);
