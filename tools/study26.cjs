"use strict";
const fs = require("node:fs");
const path = require("node:path");
const X = require("../src/experiment.js");
const L = globalThis.Laser;
process.chdir(path.join(__dirname, ".."));

const base = L.preset("wangConverge");
const rows = [];
const delays = Array.from({length: 11}, (_, i) => 2 * i - 10);
const central = [-4, -2, 0, 2, 4];
function run(series, overrides, values) {
  for (const delayB of values) {
    const p = {...base, ...overrides, delayB};
    const r = X.run(p);
    const s = X.summary(r);
    const row = {
      series, delayB_ps: delayB, zSplit: p.gridZ, rSplit: p.gridR, tSplit: p.gridT,
      window: p.waveWindow, nz: r.g.nz, nr: r.g.nr, steps: r.signal.length - 1,
      volumeFormal_um3: s.aFormal_um3, volumeResidual_um3: s.aResidual_um3,
      liquidPeak_um3: s.volume_um3, zAmorphous_um: s.zAformal_um,
      absorbed_nJ: s.absorbed_nJ, reflected_pJ: s.reflected_pJ, nMax_cm3: s.nMax_cm3,
      tLimit_ps: s.tLimit_ps, maxPhase: r.phase.wave?.maxPhaseStep ?? null,
      edge: r.phase.wave?.edgeFraction ?? null, pumpResidual: s.pumpResidual ?? null,
      pumpFailed: s.pumpFailed ?? null, status: r.status, flags: s.flags
    };
    if (Math.max(...Object.values(r.check)) > 1e-6) throw Error("Balance: " + JSON.stringify(row));
    rows.push(row);
    console.log(JSON.stringify(row));
  }
}
const fine = process.argv.includes("--fine");
const windowControl = process.argv.includes("--window-control");
if (windowControl) {
  run("window", {waveWindow:1.5, gridR:2}, [-4,0,2]);
} else if (fine) {
  run("fine", {gridZ:16, gridR:2, gridT:2, waveWindow:1.5}, [-2]);
} else {
  run("baseline", {}, delays);
  run("axial2", {gridZ:2}, delays);
  run("axial4", {gridZ:4}, [-2]);
  run("radial2", {gridR:2}, [-2]);
  run("time2", {gridT:2}, [-2]);
  run("window", {waveWindow:1.5, gridR:2}, [-2]);
  run("combined", {gridZ:2, gridR:2, gridT:2, waveWindow:1.5}, central);
  run("iteration", {pumpTol:.0003}, [-2]);
}
const name = windowControl ? "wang-window-grid" : fine ? "wang-fine-grid" : "wang-grid";
fs.writeFileSync("data/" + name + ".csv", X.csv(rows) + "\r\n");
