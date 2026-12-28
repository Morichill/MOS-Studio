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
  await page.waitForFunction(()=>!worker&&(!!current||$("error").textContent),null,{timeout:35000});
  const err=await page.locator("#error").textContent();assert.equal(err,"");await page.waitForTimeout(100);
 };
 const click=v=>page.locator(v).first().click({timeout:4000});
 const tab=k=>click('[data-tab='+k+']'),side=k=>click('[data-side='+k+']');
 const shot=async n=>{await page.evaluate(()=>$("toast").textContent="");await page.screenshot({path:tmp+"/"+n+".png"})};
 const select=async ex=>{await page.selectOption("#example",ex);await wait()};
 await page.goto(pathToFileURL(path.resolve("MOS-Studio-2.html")).href);
 await wait();
 const mode=k=>click("[data-si="+k+"]");
 await tab("test");assert.equal(await page.locator("#mcTest").count(),0);
 assert.match(await page.locator("#panel").innerText(),/Аналитический предел/);
 await tab("silicon");await click("#goSoi");await wait();
 assert.ok(await page.locator("#psiY svg").count());await shot("soi22");
 await mode("charge");await shot("collect22");
 await Promise.all([page.waitForEvent("download",{timeout:5000}),click("#download")]);
 await mode("bulk");await shot("sites22");
 await mode("seed");await shot("seed22");assert.equal(await page.locator("#panel table tr").count(),3);
 await mode("fit");await click("#demoY");
 assert.equal(await page.locator("#fitTable tr").count(),5);
 await page.fill("#xyY","1;2\n3;5");await click("#fitY");assert.ok(await page.locator("#useY").isDisabled());
 await mode("contrast");await shot("sat22");await page.fill("#ratio","0.017");
 await click("#applySat");await wait();assert.ok(await page.locator("#temporal svg").count());
 await select("mosInterface");await shot("interface22");await tab("iv");await shot("iv22");
 await tab("series");await page.selectOption("#skey","deltaOx");await page.fill("#steps","3");
 await click("#startSeries");await wait();
 await select("mosVolume");await side("damage");await tab("material");await shot("yield22");
 for(const w of [1280,900,390]){
   await page.setViewportSize({width:w,height:930});await tab("silicon");
   for(const k of ["mos","charge","bulk","fit","contrast","seed"]){
      await mode(k);
      const overflow=await page.evaluate(()=>Math.max(document.documentElement.scrollWidth-innerWidth,...["panel","content","main"].map(i=>$(i).scrollWidth-$(i).clientWidth)));
      assert.ok(overflow<=3,k+" "+w+" overflow "+overflow);
   }
 }
 assert.deepEqual(errors,[]);await browser.close();console.log("2.2 MOS UI passed");
})().catch(err=>{console.error(err);process.exit(1)});
