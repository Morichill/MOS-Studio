"use strict";
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const path=require("node:path"),{pathToFileURL}=require("node:url");
process.chdir(path.join(__dirname,".."));

(async()=>{
 const browser=await chromium.launch({channel:process.env.CHANNEL||"msedge",headless:true});
 try {
   const page=await browser.newPage({viewport:{width:1540,height:1010}});
   const errors=[];
   page.on("pageerror",e=>errors.push(String(e)));
   await page.goto(pathToFileURL(path.resolve("MOS-Studio-2.html")).href);
   await page.waitForFunction(()=>current&&!worker);
   const mini=await page.evaluate(()=>JSON.stringify({format:"MOS-Studio/2",version:"2.9",
     params:{...L.preset("wangFull"),energy:.01,energyB:0,widthB:.2,delayB:0,tail:3,pumpSpan:3,focus:10,focusB:10,probeZ:10,depth:20}}));
   const click=k=>page.locator(k).first().click({timeout:5000});
   await page.locator("#openFile").setInputFiles({name:"causal.json",mimeType:"application/json",buffer:Buffer.from(mini)});
   await page.waitForFunction(()=>current?.pair?.causal&&!worker,null,{timeout:60000});
   await click("[data-dual=front]");
   assert.match(await page.locator("#panel").innerText(),/Двунаправленная накачка/);
   assert.match(await page.locator("#panel").innerText(),/Двунаправленная накачка от поверхности/);
   assert.ok(await page.evaluate(()=>current.pair.causal.full&&current.pair.causal.left_um===0&&current.absorbed>0&&current.check.optical<1e-8));
   if(process.env.MOS_FULL_SHOT){
     await page.setViewportSize({width:1060,height:1010});
     await page.locator("#panel .card").first().screenshot({path:process.env.MOS_FULL_SHOT});
   }
   await page.selectOption("[data-param=fullPump]","false");
   await click("#run");
   await page.waitForFunction(()=>!worker&&current?.pair?.causal&&!current.p.fullPump,null,{timeout:60000});
   assert.ok(await page.evaluate(()=>current.pair.causal.left_um>0));
   assert.deepEqual(errors,[]);
   console.log("2.9 surface-to-focus UI passed");
 }finally{await browser.close()}
})().catch(err=>{console.error(err);process.exit(1)});
