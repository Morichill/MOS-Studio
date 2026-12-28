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
 await wait();await select("buried");await side("laser");await tab("map");await shot("main");console.log("startup",await page.locator("#metrics").innerText());
 for(let k of ["beam","response","iv","material","series","test"]){await tab(k);await shot(k)}
 await click("#gridTest");await wait();await click("#mcTest");await wait();
 await page.locator("#mcPlot").scrollIntoViewIfNeeded({timeout:3000});await shot("checks");
 await tab("series");await page.fill("#steps","7");await click("#startSeries");await wait();await shot("sweep");
 await page.selectOption("#second","energy");await page.fill("#bn","3");await click("#startSeries");await wait();await page.selectOption("#sy","VCE1_V");await shot("matrix");
 await page.fill("#goal","48");await click("#findZ");await click("[data-apply]");await wait();
 await page.selectOption("#mapChoice","Nt");await click("#atPeak");await side("damage");await shot("damage");
 await click("#pin");await select("igbt");await tab("iv");await click("#ivpulse");
 await click("#cmp");await click("#close");await click("#pin");await select("ring");await tab("beam");await side("laser");await shot("ring");
 await page.selectOption('[data-param=shape]',"inverse");await click("#run");await wait();
 await tab("map");await click("#heatmap");await click("#setProbe");await wait();
 for(let t of ["gan","gaas","mos","igbt"]){await page.selectOption("#device",t);await wait();await side("device");await tab("iv");await click("#peakTime");await shot("iv-"+t);await tab("material");await tab("map")}
 await side("laser");await select("nano");await tab("response");await page.selectOption("#timeRange","full");await shot("nano");
 await select("sheet");await side("damage");await tab("material");await shot("sheet");
 await page.selectOption('[data-param=damage]',"measured");
 await page.locator("#csvFile").setInputFiles({name:"test.csv",mimeType:"text/csv",buffer:Buffer.from("x,N\n0,0\n0.015,2e17\n0.1,0")});
 await page.waitForFunction(()=>draft.profile.length===3);
 await click("#run");await wait();await tab("test");
 const dl=page.waitForEvent("download");await click("#download");assert.match((await dl).suggestedFilename(),/csv/);
 const dl2=page.waitForEvent("download");await click("#save");const file=await dl2;await page.locator("#openFile").setInputFiles(await file.path());await wait();
 await select("buried");await tab("map");await side("laser");
 for(let [width,height] of [[1366,768],[1100,800],[820,970],[390,840]]){
  await page.setViewportSize({width,height});await page.waitForTimeout(230);
  if(width<800)await click("#mobileparam");
  await shot("size"+width);
  for(let k of ["map","beam","iv","response","material","series","test"]){await tab(k);const diff=await page.evaluate(()=>Math.max(document.documentElement.scrollWidth-innerWidth,...["panel","content","main"].map(k=>$(k).scrollWidth-$(k).clientWidth)));if(diff>3)console.log("overflow",width,k,diff)}
  await tab("map");
 }
 assert.deepEqual(errors,[]);await browser.close();console.log("UI checks passed");
})().catch(err=>{console.error(err);process.exit(1)});

