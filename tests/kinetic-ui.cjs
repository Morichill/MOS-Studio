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
 await select("fastFreeze");
 const mode=k=>click("[data-dual="+k+"]");
 async function csv(id,word){
   const d=page.waitForEvent("download");await click("#"+id);
   const v=fs.readFileSync(await (await d).path(),"utf8");assert.ok(v.includes(word),id);
 }
 assert.equal(await page.locator("#phaseLife svg").count(),1);
 assert.ok(await page.evaluate(()=>X.summary(current).aResidual_um3>0&&current.em.R>0));
 await shot("phase25");await csv("saveLife","aFormal_um3");await csv("saveDepth","hot_J_cm3");
 await mode("probe");await shot("probe25");await csv("waveSave","transmitted");
 assert.equal(await page.locator("#probeEcho svg").count(),1);
 await mode("motion");await click("#amap");await click("#atPeak");await shot("amap25");
 assert.equal(await page.inputValue("#mapChoice"),"amorphous");
 await page.selectOption("#mapChoice","backWave");await tab("beam");await mode("motion");
 await click("#wangExample");await wait();
 assert.ok(await page.evaluate(()=>X.summary(current).aResidual_um3===null&&current.status===3));
 await shot("wang25");await click("#goPairSeries");
 assert.equal(await page.inputValue("#steps"),"11");
 assert.equal(await page.inputValue("#sfrom"),"-10");
 assert.equal(await page.locator("#skey option[value=hotD]").count(),1);
 await click("#startSeries");
 await page.locator("#windowScore").waitFor({timeout:300000});
 assert.match(await page.locator("#windowScore").innerText(),/Единого разделяющего порога нет/);
 await shot("series25");await tab("beam");
 for(const width of [1150,390]){
   await page.setViewportSize({width,height:900});
   for(const k of ["motion","probe"]){
     await mode(k);
     const delta=await page.evaluate(()=>Math.max(document.documentElement.scrollWidth-innerWidth,...["panel","content","main"].map(i=>$(i).scrollWidth-$(i).clientWidth)));
     assert.ok(delta<=3,"overflow "+k+" "+width+" "+delta);
   }
 }
 await select("wangFront");assert.equal(await page.locator("[data-dual=probe]").count(),0);
 assert.deepEqual(errors,[]);await browser.close();console.log("2.5 kinetic and probe UI passed");
})().catch(err=>{console.error(err);process.exit(1)});
