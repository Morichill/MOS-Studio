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
 await select("mosPair");
 const mode=k=>click("[data-dual="+k+"]");
 const input=k=>page.locator("[data-param="+k+"]");
 assert.equal(await page.locator("#pairTime svg").count(),1);
 for(const k of ["energy","width","focus","energyB","widthB","focusB","waistB","delayB"])assert.ok(await input(k).isVisible(),k);
 assert.equal(await input("width").inputValue(),"200");
 assert.equal(await input("energyB").inputValue(),"380");
 await shot("pair23");await click("#pairNorm");
 await mode("effect");await click("#pairRun");await wait();
 assert.equal(await page.locator("#panel table tr").count(),4);
 await page.selectOption("#pairSelect","delta");await shot("controls23");
 await page.selectOption("#pairSelect","out");
 const download=page.waitForEvent("download");await click("#csvPairIV");
 const data=fs.readFileSync(await (await download).path(),"utf8");
 assert.match(data,/transferAfter_mA/);assert.match(data,/A\+B/);
 await mode("balance");await shot("balance23");
 await mode("evidence");await shot("wang23");
 await click("#goPairMap");await page.selectOption("#mapChoice","crossBA");await click("#atPeak");await shot("map23");
 await tab("response");await tab("iv");await tab("test");assert.equal(await page.locator("#mcTest").count(),0);
 await tab("beam");await mode("pulses");await input("focusB").fill("14");await input("delayB").fill("-20");
 await click("#run");await wait();assert.ok(await page.evaluate(()=>current.p.focusB===14&&current.p.delayB===-20&&!current.controls));
 await click("#goPairSeries");await page.selectOption("#skey","focusDelta");
 await page.fill("#steps","3");await page.selectOption("#level","1");await click("#startSeries");await wait();
 assert.ok(await page.evaluate(()=>scan.rows.length===3&&scan.rows.every(a=>Math.abs(a.zA_um-a.zB_um-a.value)<1e-8)));
 await page.selectOption("#sy","delta_pct");await shot("series23");
 const d=page.waitForEvent("download");await click("#save");const file=await d;
 await select("mosInterface");await page.locator("#openFile").setInputFiles(await file.path());
 await page.waitForFunction(()=>draft.pulse==="pair"&&draft.focusB===14&&draft.delayB===-20);
 await wait();
 assert.ok(await page.evaluate(()=>current.p.focusB===14&&current.p.delayB===-20&&current.p.widthB===10));
 await tab("beam");for(const width of [1150,390]){
   await page.setViewportSize({width,height:900});
   for(const k of ["pulses","effect","balance","evidence"]){
     await mode(k);
     const delta=await page.evaluate(()=>Math.max(document.documentElement.scrollWidth-innerWidth,...["panel","content","main"].map(i=>$(i).scrollWidth-$(i).clientWidth)));
     assert.ok(delta<=3,"overflow "+k+" "+width+" "+delta);
   }
 }
 assert.deepEqual(errors,[]);await browser.close();console.log("2.3 two-focus UI passed");
})().catch(err=>{console.error(err);process.exit(1)});
