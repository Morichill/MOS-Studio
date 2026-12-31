"use strict";
// Full published inputs using only the standalone bundle. This is separate
// from the short CI tests because fits and Poisson ensembles take longer.
const fs=require("node:fs"),path=require("node:path"),A=require("node:assert/strict");
const {spawnSync}=require("node:child_process"),catalogue=require("./examples37.cjs");
const src=path.resolve(__dirname,".."),examples=path.join(src,"examples");
const out=path.resolve(process.argv[2]||fs.mkdtempSync(path.join(require("node:os").tmpdir(),"mos-")));
fs.mkdirSync(out,{recursive:true});
const program=path.join(out,"MOS-Solve.cjs");
fs.copyFileSync(path.join(src,"MOS-Solve.cjs"),program,fs.constants.COPYFILE_EXCL);
const json=(folder,file)=>JSON.parse(fs.readFileSync(path.join(folder,file),"utf8"));
const read=require("../tools/study-table.cjs");
const expected=read("metrics37");
const near=(x,y)=>A.ok(Math.abs(x-y)<1e-8*Math.max(1,Math.abs(y)),x+" vs "+y);
let verified=0;
for(const [file,mode] of Object.entries(catalogue)){
 const folder=path.join(out,file.slice(0,-5));
 const args=[program,mode,path.join(examples,file),folder];
 if(file==="calibration37.json")args.push(path.join(examples,"calibration37.csv"));
 const t=Date.now();
 console.log("start",file,new Date().toISOString());
 const p=spawnSync(process.execPath,args,{cwd:out,encoding:"utf8",timeout:1800000,windowsHide:true});
 A.equal(p.status,0,file+" "+(p.error?.message??p.stderr));
 const a=json(folder,"summary.json");
 A.ok(!a.flags?.includes("CHECK_BALANCE"),file);
 if(mode==="mos2d"){
   const name=file.slice(0,-7).replace("tied","tie").replace("pmos","psoi");
   const ref=expected.find(r=>r.name===name);
   if(ref){
     near(a.transient.ports.D.Q_fC,ref.QD_fC);
     near(a.aging.shift_mV,ref.shift_mV);
   }
   if(file==="fca37.json")A.ok(a.transient.fca.absorbed_fJ>0);
   if(file==="well37.json"){
     A.equal(a.parameters.device.wellDepth_nm,800);
     A.ok(a.transient.ports.D.Q_fC>0);
   }
   if(file==="rays37.json")near(a.optics.born,read("borzdov37").find(v=>v.name==="bz650v50_rays").born);
   if(file==="borzdov37.json"){
     near(a.optics.gateIntensity_W_m2,5e10);
     near(a.optics.born,293.03169493);
     near(a.transient.ports.D.Q_fC,.51275915346);
   }
   if(file==="burst37.json")A.equal(a.transient.cycles.length,8);
   if(file==="pair-mos37.json")A.equal(a.parameters.light.second.energy_pJ,35);
   if(file==="vector37.json")A.ok(a.optics.objective);
   A.ok(a.transient.balance.kcl_mA<1e-8);
 }
 if(mode==="array")A.ok(a.blocks===10&&a.nodeError_mA<1e-8);
 if(mode==="layers")near(a.full_fC,expected.find(r=>r.name==="bulk").QD_fC);
 if(mode==="identify")A.ok(a.rank===3&&a.validation<1&&a.holdout===4);
 if(mode==="shots")A.ok(a.stats.QD_fC.sd>0);
 if(mode==="setfit")A.ok(a.held>0);
 verified++;
 console.log("done",file,(Date.now()-t)/1000);
}
A.deepEqual(json(path.join(out,"identify37"),"summary.json"),json(path.join(out,"calibration37"),"summary.json"));
console.log("Verified",verified,"standalone examples");
