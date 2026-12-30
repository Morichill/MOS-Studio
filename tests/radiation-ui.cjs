"use strict";
const path=require("node:path"),fs=require("node:fs");
const {pathToFileURL}=require("node:url");
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
process.chdir(path.join(__dirname,".."));
(async()=>{
 const browser=await chromium.launch({channel:process.env.CHANNEL||"msedge",headless:true});
 const page=await browser.newPage({viewport:{width:1600,height:1040}});
 const errors=[];
 page.on("pageerror",error=>errors.push(String(error)));
 const capture=async name=>{
   if(process.env.MOS_RAD_SHOTS)await page.screenshot({path:path.join(process.env.MOS_RAD_SHOTS,name+".png")});
 };
 try{
   await page.goto(pathToFileURL(path.resolve("MOS-Studio-2.html")).href);
   await page.waitForFunction(()=>current&&!worker,null,{timeout:90000});
   await capture("mos");
   await page.click('[data-tab="radiation"]');
   await page.waitForSelector("#radZ svg");
   await capture("radiation");
   assert.ok(await page.evaluate(()=>document.querySelector("#radForm + .compact").getBoundingClientRect().bottom<
      document.querySelector(".radTabs").getBoundingClientRect().top));
   await page.selectOption("#radSpecies","alpha");
   await page.waitForFunction(()=>radiationRows[0]?.species==="alpha");
   assert.equal(await page.inputValue('[data-rad="energy"]'),"5");
   await page.selectOption("#radSpecies","photon");
   await page.fill('[data-rad="energy"]',"0.006");
   await page.click("#radForm button");
   await page.waitForFunction(()=>radiationRows[0]?.energy_MeV===.006);
   assert.match(await page.innerText("#panel"),/Пик полного поглощения/);
   assert.ok(await page.evaluate(()=>radiationRows[0].FWHM_eV>110&&radiationRows[0].FWHM_eV<130));
   const download=page.waitForEvent("download");
   await page.click("#download");
   assert.match(fs.readFileSync(await (await download).path(),"utf8"),/laserRamo_fC/);
   await page.click('[data-rad-mode="signal"]');
   await page.waitForSelector("#ramoTrace svg");
   await page.click('[data-rad-mode="emission"]');
   assert.match(await page.innerText("#panel"),/фотоэффект/);
   await page.selectOption("#radSpecies","proton");
   await page.click('[data-rad-mode="scan"]');
   await page.click("#scanSource");
   await page.waitForSelector("#chargeScan svg",{timeout:60000});
   await capture("scan");
   const comparison=await page.evaluate(async()=>{
     const result=Radiation.compare(current,radiationSettings);
     const data=ChargeScan.sample(current,result,radiationSettings);
     const cpu=ChargeScan.cpuScan(data);
     const fallback=await ChargeScan.scan(data,false);
     if(!document.getElementById("scanStatus").textContent.includes("WebGPU"))
       return {backend:"CPU",positions:fallback.rows.length};
     const gpu=await ChargeScan.gpuScan(data);
     return {backend:gpu.backend,positions:fallback.rows.length,
       differences:gpu.hits.filter((hit,i)=>hit!==cpu[i]).length};
   });
   assert.equal(comparison.positions,257);
   if(comparison.backend!=="CPU")assert.equal(comparison.differences,0);
   console.log(comparison);
   await page.click('[data-rad-mode="dose"]');
   await page.click("#radForm summary");
   await page.fill('[data-rad="oxideDose"]',"1000");
   await page.click("#radForm button");
   await page.click("#oxideToMOS");
   assert.ok(await page.evaluate(()=>dirty&&draft.deltaOx===radiationRows[0].trapped_cm2));
   const save=page.waitForEvent("download");
   await page.click("#save");
   const saved=JSON.parse(fs.readFileSync(await (await save).path(),"utf8"));
   assert.equal(saved.radiation.species,"proton");
   assert.equal(saved.radiation.energy,10);
   assert.equal(saved.radiation.oxideDose,1000);
   saved.radiation.species="electron";
   saved.radiation.energy=1;
   await page.setInputFiles("#openFile",{name:"loaded.json",mimeType:"application/json",buffer:Buffer.from(JSON.stringify(saved))});
   await page.waitForFunction(()=>!worker&&radiationRows[0]?.species==="electron");
   assert.equal(await page.inputValue('[data-rad="oxideDose"]'),"1000");
   const parallel=await page.evaluate(async()=>{
     const entries=[5,3,7,9,1,6].map(value=>({value,second:2*value,
       p:{...Laser.preset("mos1550"),quality:1,energy:value*.001,tail:10}}));
     let stale=false;
     runJob({kind:"series",entries},()=>{stale=true});
     const rows=await new Promise(resolve=>runJob({kind:"series",entries},resolve));
     return {stale,values:rows.map(x=>[x.value,x.second]),ok:rows.every((x,i)=>x.pairs===Experiment.summary(Experiment.run(entries[i].p)).pairs)};
   });
   assert.deepEqual(parallel,{stale:false,values:[[5,10],[3,6],[7,14],[9,18],[1,2],[6,12]],ok:true});
   await page.click('[data-tab="lab"]');
   await page.click('[data-lab="wang"]');
   await page.waitForSelector("#studyDepth svg");
   assert.ok(await page.evaluate(()=>!worker&&labRows.every(v=>v.delay_ps===20)));
   const settings=page.waitForEvent("download");
   await page.click("#saveStudy");
   const exported=JSON.parse(fs.readFileSync(await (await settings).path(),"utf8"));
   assert.equal(exported.params.delayB,20);
   assert.equal(exported.params.gridR,await page.evaluate(()=>labRows[0].gridR));
   await capture("wang");
   await page.click('[data-study="linear"]');
   assert.equal(await page.evaluate(()=>labRows.length),28);
   await page.click('[data-study="delay"]');
   await page.waitForSelector("#studyDepth svg");
   assert.ok(await page.evaluate(()=>labRows.length===7&&labRows.every(v=>v.B_nJ===700)));
   await capture("delay");
   await page.click('[data-tab="radiation"]');
   await page.setViewportSize({width:400,height:860});
   await page.click('[data-rad-mode="depth"]');
   assert.ok(await page.evaluate(()=>document.body.scrollWidth<=innerWidth+1));
   assert.deepEqual(errors,[]);
   console.log("Radiation panel, collection scan and exports passed");
 }finally{await browser.close()}
})().catch(error=>{console.error(error);process.exit(1)});
