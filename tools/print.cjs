"use strict";
const path=require("node:path"),fs=require("node:fs"),{pathToFileURL}=require("node:url"),{chromium}=require("playwright");
process.chdir(path.join(__dirname,".."));
(async()=>{
 const browser=await chromium.launch({channel:process.env.CHANNEL||'msedge',headless:true});
 const page=await browser.newPage({viewport:{width:1250,height:1440}});
 await page.emulateMedia({media:"print"});
 for(const name of (process.argv.slice(2).length?process.argv.slice(2):["Physics","Tutorial"])){
   await page.goto(pathToFileURL(path.resolve("docs/"+name+".html")).href,{waitUntil:"load"});
   const status=await page.evaluate(async()=>{
    await document.fonts.ready;
    return [...document.querySelectorAll("article")].map((a,i)=>{
      const m=a.querySelector("main");const gap=()=>a.querySelector("footer").getBoundingClientRect().top-m.getBoundingClientRect().bottom;
      return [i+1,Math.floor(gap()),m.scrollWidth-m.clientWidth];
    })
   });
   console.log(name,status.map(([i,d,x])=>i+"="+d+(x>2?"W"+x:"")).join(" "));
   if(status.some(([,gap,overflow])=>gap<0||overflow>2))throw Error("Page overflow in "+name);
   const broken=await page.evaluate(()=>[...document.querySelectorAll('a[href^="#"]')].filter(a=>!document.getElementById(a.hash.slice(1))).map(a=>a.hash));
   if(broken.length)throw Error("Missing anchors: "+broken.join(", "));
   const imgs=await page.evaluate(()=>[...document.images].filter(v=>!v.naturalWidth).map(v=>v.src));if(imgs.length)throw Error(imgs.join(", "));
   await page.pdf({path:"docs/"+name+".pdf",printBackground:true,preferCSSPageSize:true,tagged:true,outline:true});
 }
 await browser.close();
})().catch(err=>{console.error(err);process.exit(1)});

