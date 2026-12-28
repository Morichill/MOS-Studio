"use strict";
const {chromium}=require("playwright"),assert=require("node:assert/strict"),path=require("node:path"),{pathToFileURL}=require("node:url"),fs=require("node:fs");
process.chdir(path.join(__dirname,".."));
const tmp=process.env.MOS_SHOTS||"../.work/v21";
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
 const lab=k=>click("[data-lab="+k+"]");
 await tab("lab");await shot("calibration");assert.equal(await page.locator("#maChart svg").count(),1);
 await page.selectOption("#maCurrent","300");assert.equal(await page.evaluate(()=>labRows[4].J_Acm2),300);
 await click("#labPower");await wait();await shot("structure");await click("#tryFit");await click("#acceptFit");await wait();
 assert.equal(await page.evaluate(()=>current.p.solver),"fv");
 const dl=page.waitForEvent("download");await click("#saveLab");assert.match((await dl).suggestedFilename(),/profile/);
 await lab("custom");await page.locator("#ownFile").setInputFiles(path.resolve("examples/qsspc-F-fit.csv"));await page.locator("#ownPlot svg").waitFor();
 await page.fill("#ownX","200");await shot("own21");await click("#ownApply");await wait();
 assert.ok(await page.evaluate(()=>Math.abs(current.electrical.post.Vce-3.853)<.0001&&current.p.calibData.length===5));
 const proj=page.waitForEvent("download");await click("#save");const saved=await (await proj).path();
 await select("power");await page.locator("#openFile").setInputFiles(saved);await page.waitForFunction(()=>draft.calibData.length===5);await wait();
 await lab("custom");assert.equal(await page.inputValue("#ownF"),"1.5");await click("#labPower");await wait();
 await lab("pits");assert.equal(await page.locator("#applyRate").isDisabled(),true);
 await page.fill("#obsInput","2");assert.match(await page.locator("#prediction").innerText(),/интервала/);
 await page.fill("#obsInput","0,72");await shot("dislocations");
 await page.fill("#kappa","100");await click("#applyRate");await wait();assert.ok(await page.evaluate(()=>current.p.layerRate>0));
 await lab("fluence");await shot("fluence21");await page.fill("#obsInput","2,8");assert.equal(await page.locator("#applyRate").isDisabled(),true);
 await lab("life");await shot("qsspc");await click("#applyRate");await wait();
 await lab("direct");await page.fill("#rateX","200");await click("#applyRate");await wait();
 assert.ok(await page.evaluate(()=>current.p.layerStart===200&&current.p.layerRate===1e9));
 await shot("newlayer");await tab("material");await tab("iv");await tab("series");
 assert.equal(await page.inputValue("#skey"),"layerStart");
 await page.fill("#steps","3");await page.fill("#sto","305");await click("#startSeries");await wait();await shot("series21");
 await page.locator("#openFile").setInputFiles(path.resolve("examples/igbt.json"));await page.waitForFunction(()=>draft.solver==="classic");await wait();
 assert.equal(await page.evaluate(()=>current.p.solver),"classic");
 await select("power");await tab("lab");
 for(let [width,height] of [[1366,800],[1070,801],[390,840]]){
  await page.setViewportSize({width,height});await page.waitForTimeout(300);
  for(let key of ["ma","profile","pits","life","fluence","direct","custom"]){
   await lab(key);
   const diff=await page.evaluate(()=>Math.max(document.documentElement.scrollWidth-innerWidth,...["panel","content","main"].map(k=>$(k).scrollWidth-$(k).clientWidth)));
   if(diff>3)console.log("overflow",width,key,diff);
   if(key==="ma")await shot("lab"+width);
  }
 }
 assert.deepEqual(errors,[]);await browser.close();console.log("2.1 UI checks passed");
})().catch(err=>{console.error(err);process.exit(1)});

