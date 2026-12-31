"use strict";
const A=require("node:assert/strict");
const test=require("node:test");
const fs=require("node:fs"),os=require("node:os"),path=require("node:path");
const {spawnSync}=require("node:child_process");
const root=path.resolve(__dirname,"..");
const probe=require("../src/contacts.js").inspect;
const decay=require("../src/decay.js");

function run(t,mode,input,csv,expected){
 const tmp=fs.mkdtempSync(path.join(os.tmpdir(),"mos-cli-"));
 t.after(()=>fs.rmSync(tmp,{force:true,recursive:true}));
 const out=path.join(tmp,"result");
 function invoke(data){
   const args=[path.join(root,"MOS-Solve.cjs"),mode,path.join(root,"examples",input),out];
   if(data)args.push(data);
   return spawnSync(process.execPath,args,{cwd:tmp,encoding:"utf8",timeout:120000});
 }
 if(csv){
   const bad=path.join(tmp,"bad.csv");
   fs.writeFileSync(bad,"time_ps,charge_pC\n100,5\n100,0\n");
   A.notEqual(invoke(bad).status,0);A.equal(fs.existsSync(out),false);
 }
 const file=csv?path.join(root,"examples",csv):null;
 const result=invoke(file);
 A.equal(result.status,0,result.stderr);
 A.deepEqual(fs.readdirSync(out).sort(),["input.json","summary.json",...expected].sort());
 const read=name=>fs.readFileSync(path.join(out,name),"utf8");
 const summary=read("summary.json");
 A.deepEqual(JSON.parse(summary),JSON.parse(result.stdout));
 A.deepEqual(JSON.parse(read("input.json")),require("../examples/"+input));
 const second=invoke(file);
 A.equal(second.status,1);A.match(second.stderr,/уже существует/);
 A.equal(read("summary.json"),summary);
 return {summary:JSON.parse(summary),lines:name=>read(name).trim().split(/\r?\n/)};
}

test("portable contacts command matches both contact statistics outside the project",t=>{
 const {summary,lines}=run(t,"contacts","contact39.json",null,["contacts.csv","implant.csv","metrics.csv"]);
 A.equal(summary.mode,"CONTACT_SUPPLY_ONLY");
 const p=probe(require("../examples/contact39.json"));
 for(const [key,value] of Object.entries(p.summary))A.equal(summary[key],value);
 A.equal(summary.Sn_incoming_mA,summary.Sn_fd_mA);
 A.ok(summary.Sn_fd_mA>summary.Sn_mb_mA);
 A.equal(lines("implant.csv").length,p.profile.length+1);
 A.equal(lines("contacts.csv").length,p.rows.length+1);
 A.equal(lines("metrics.csv").length,2);
});
test("portable decay command preserves charge input, fit and out-of-sample residuals",t=>{
 const {summary,lines}=run(t,"decay","decay39.json","decay39.csv",["metrics.csv","measured.csv","profile.csv","windows.csv"]);
 A.equal(summary.mode,"POST_PEAK_REGRESSION");
 const points=decay.parse(fs.readFileSync(path.join(root,"examples","decay39.csv"),"utf8"));
 const local=decay.evaluate(require("../examples/decay39.json"),points);
 A.deepEqual(summary.metrics,local.metrics);
 A.deepEqual(decay.parse(lines("measured.csv").join("\n")),points);
 A.equal(lines("windows.csv").length,local.trace.length+1);
 A.equal(lines("profile.csv").length,local.profile.length+1);
 A.equal(lines("metrics.csv").length,3);
});
