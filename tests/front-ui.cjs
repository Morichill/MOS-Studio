"use strict";
const {chromium}=require("playwright"),assert=require("node:assert/strict"),path=require("node:path"),{pathToFileURL}=require("node:url"),fs=require("node:fs");
process.chdir(path.join(__dirname,".."));
const tmp=process.env.MOS_SHOTS||".build/shots";
fs.mkdirSync(tmp,{recursive:true});
(async()=>{
 const browser=await chromium.launch({channel:process.env.CHANNEL||"msedge",headless:true});
 const page=await browser.newPage({viewport:{width:1540,height:1010},acceptDownloads:true});
 const errors=[];
 page.on("pageerror",e=>{errors.push(e.message);console.log(e)});
 page.on("console",a=>{if(a.type()==="error")console.log("error",a.text())});
 const wait=async()=>{
  await page.waitForFunction(()=>!worker&&(!!current||$("error").textContent),null,{timeout:120000});
  const err=await page.locator("#error").textContent();assert.equal(err,"");await page.waitForTimeout(100);
 };
 const click=v=>page.locator(v).first().click({timeout:4000});
 const tab=k=>click('[data-tab='+k+']'),side=k=>click('[data-side='+k+']');
 const shot=async n=>{await page.evaluate(()=>$("toast").textContent="");await page.screenshot({path:tmp+"/"+n+".png"})};
 const select=async ex=>{await page.selectOption("#example",ex);await wait()};
 await page.goto(pathToFileURL(path.resolve("MOS-Studio-2.html")).href);
 await wait();
 await select("wangFront");
 const mode=k=>click("[data-dual="+k+"]");
 assert.equal(await page.locator("#splitDose svg").count(),1);
 assert.equal(await page.locator("#panel tbody tr").count(),11);
 assert.equal(await page.locator("#panel tbody tr").filter({hasText:"Ниже"}).count(),2);
 await shot("split24");
 async function csv(id,word){
   const d=page.waitForEvent("download");await click("#"+id);
   const v=fs.readFileSync(await (await d).path(),"utf8");assert.ok(v.includes(word),id);
 }
 await csv("savePoints","figAxis_ps");
 await click("#openFront");await shot("reflect24");await csv("savePhase","overLimit");
 await csv("saveH","H_J_cm3");
 assert.ok(await page.evaluate(()=>current.fusion.limitTime<0&&current.status===3));
 await click("#cycleExample");await wait();await shot("cycle24");
 assert.ok(await page.evaluate(()=>current.fusion.maxVolume>0&&current.fusion.limitTime===null&&current.peaks.liquid.peak===0));
 await click("#frontMap");await click("#atPeak");await shot("melt24");
 assert.equal(await page.inputValue("#mapChoice"),"melt");
 await page.selectOption("#mapChoice","resolid");await tab("beam");await mode("front");
 const dl=page.waitForEvent("download");await click("#save");const file=await dl;
 await select("mos1550");await page.locator("#openFile").setInputFiles(await file.path());
 await page.waitForFunction(()=>draft.pulse==="pair"&&draft.frontModel==="coupled");
 await wait();
 assert.ok(await page.evaluate(()=>current.p.frontModel==="coupled"&&current.p.thBare===625&&current.p.meltOptics==="liquid"));
 await tab("beam");await mode("front");await click("#goPairSeries");
 assert.ok(await page.evaluate(()=>view.y==="volume_um3"));
 await tab("beam");
 for(const width of [1150,390]){
   await page.setViewportSize({width,height:900});
   for(const k of ["split","front","balance"]){
     await mode(k);
     const delta=await page.evaluate(()=>Math.max(document.documentElement.scrollWidth-innerWidth,...["panel","content","main"].map(i=>$(i).scrollWidth-$(i).clientWidth)));
     assert.ok(delta<=3,"overflow "+k+" "+width+" "+delta);
   }
 }
 assert.deepEqual(errors,[]);await browser.close();console.log("2.4 phase and delay UI passed");
})().catch(err=>{console.error(err);process.exit(1)});
