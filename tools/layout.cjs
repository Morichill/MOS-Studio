"use strict";
const path=require("node:path"),fs=require("node:fs");
process.chdir(path.join(__dirname,".."));
const fmt=(x,n=4)=>typeof x==="number"?Number(x.toPrecision(n)).toString().replace(".",",").replace("-","−"):x;
let style=`
@page{size:A4;margin:0}
*{box-sizing:border-box}body{margin:0;color:#122433;background:#ecf0f3;font:12pt/1.36 "Times New Roman",serif;font-variant-numeric:lining-nums tabular-nums}
article{width:210mm;height:296.8mm;background:white;padding:13mm 19mm 13mm 21mm;margin:6mm auto;position:relative;break-after:page}
article:last-of-type{break-after:auto}
header,footer{font:9.1pt "Segoe UI",sans-serif;display:flex;align-items:center;justify-content:space-between;color:#435f70}
header{margin-bottom:6.5mm;border-bottom:1px solid #adc1c9;padding-bottom:2.4mm}
header b{font-size:8.6pt;letter-spacing:1.55px;color:#007569;text-transform:uppercase}
footer{position:absolute;bottom:10mm;left:21mm;right:19mm;border-top:1px solid #c8d6dd;padding-top:1.9mm}
footer b{font-size:10pt;color:#133a4a}
p{margin:0 0 2.45mm;text-align:justify;hyphens:auto}p:last-child{margin-bottom:0}
h1,h2,h3{font-weight:bold;line-height:1.13;color:#122e43;break-after:avoid}
h1{font-size:22.3pt;margin:0 0 4mm;letter-spacing:-.3pt}
h2{font-size:17pt;margin:0 0 4.2mm}h3{font-size:13pt;margin:4mm 0 1.8mm}
h3 span{color:#057569}sup,sub{font-size:73%;line-height:0}i{font-style:italic}
.ann{font-size:11.1pt;line-height:1.34;padding:3.2mm 0;border-top:1px solid #8da9b7;border-bottom:1px solid #8da9b7;margin:2.5mm 0 3mm}
.keys{font-size:10.4pt;line-height:1.25;color:#254659;margin-bottom:3mm}
.eq{display:flex;align-items:center;justify-content:center;position:relative;padding:1.15mm 7mm 1.15mm 2mm;margin:1.8mm 0 2.2mm;font:12.1pt/1.42 "Cambria Math",serif;color:#102e41;text-align:center}
.eq em{position:absolute;right:0;font:10.8pt "Times New Roman";color:#486376}
.eq sub,.eq sup{font-size:72%}.thin{font-size:10.5pt;line-height:1.29}.note{font-size:10.4pt;line-height:1.32;color:#355162;margin-top:3mm}
table{width:100%;border-collapse:collapse;font:10.4pt/1.25 "Times New Roman";font-variant-numeric:tabular-nums;margin:0 0 3mm}
caption{text-align:left;color:#122e43;font-size:10.8pt;margin:1.3mm 0 1.7mm}
td,th{padding:1.16mm 1.65mm;text-align:right;border-bottom:.55pt solid #d4dfe3}
td:first-child, th:first-child{text-align:left}th{font-weight:bold;border-top:1pt solid #7695a7;border-bottom:.8pt solid #9db1bc;background:#ecf3f5}
tr:last-child td{border-bottom:1pt solid #96aeb9}
.params td:nth-child(3),.params th:nth-child(3){text-align:left;padding-left:4mm}.params td:nth-child(2){white-space:nowrap}
figure{margin:3mm 0 3.2mm}figcaption{font-size:10.55pt;line-height:1.27;margin-top:1.35mm;color:#233f53}
.pair{display:grid;grid-template-columns:1fr 1fr;gap:4mm}.pair svg,figure>svg{width:100%;display:block}
a{color:#006e67;text-decoration:none}
.refs{list-style:none;padding:0;counter-reset:refs;font-size:10.3pt;line-height:1.22;margin:0}
.refs li{position:relative;padding-left:8mm;margin:0 0 1.8mm;counter-increment:refs}.refs li:before{content:counter(refs) ".";position:absolute;left:0;font-weight:bold;color:#1c5b61}
.cond{font-size:10.7pt;color:#305365}.indent{margin-left:5mm}
@media print{body{background:white}article{margin:0}*{print-color-adjust:exact}}
`;
const pages=[];
const page=(section,content)=>pages.push({section,content});
const eq=(i,s)=>'<div class="eq"><div>'+s+'</div><em>('+i+')</em></div>';
const table=(no,caption,cols,rows,cls="")=>'<table class="'+cls+'"><caption><b>Таблица '+no+'.</b> '+caption+'</caption><thead><tr>'+cols.map(c=>'<th>'+c+'</th>').join("")+'</tr></thead><tbody>'+rows.map(a=>'<tr>'+a.map(v=>'<td>'+v+'</td>').join("")+'</tr>').join("")+'</tbody></table>';
const fig=(num,caption,...graphs)=>'<figure>'+(graphs.length===2?'<div class="pair">'+graphs.join("")+'</div>':graphs[0])+'<figcaption><b>Рис. '+num+'.</b> '+caption+'</figcaption></figure>';
const pal=["#006f65","#315eb6","#ba5518","#6b4a9d","#637483"];
const get=(d,key)=>typeof key==="string"?d[key]:key(d);
const tr=(a,x,y,label,col=0,dash=false)=>({pts:a.map(v=>[get(v,x),get(v,y)]).filter(a=>a.every(Number.isFinite)),label,col,dash});
let numFig=0;
function chart(label,xlabel,ylabel,xt,yt,lines,opt={}){
 const w=opt.w||355,h=opt.h||244,L=opt.l||44,T=opt.t||57,R=w-18,F=h-39,n=++numFig;
 const x=a=>L+(R-L)*(a-xt[0])/(xt.at(-1)-xt[0]),y=a=>F-(F-T)*(a-yt[0])/(yt.at(-1)-yt[0]);
 const line=(u,v,r,t,color="#d7e1e6",weight=1)=>'<line x1="'+u+'" x2="'+r+'" y1="'+v+'" y2="'+t+'" stroke="'+color+'" stroke-width="'+weight+'"/>';
 const txt=(u,v,k,align="middle",size=13.1,bold=false)=>'<text x="'+u+'" y="'+v+'" text-anchor="'+align+'" font-size="'+size+'" '+(bold?'font-weight="600"':'')+'>'+k+'</text>';
 let z='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+w+' '+h+'" font-family="Segoe UI,Arial" fill="#18384b"><defs><clipPath id="C'+n+'"><rect x="'+L+'" y="'+T+'" width="'+(R-L)+'" height="'+(F-T)+'"/></clipPath></defs>';
 z+=txt(0,14,label,"start",14.2,true)+txt(w-2,14,ylabel,"end",13.1);
 if(opt.shade)z+='<rect x="'+x(-1)+'" width="'+(x(1)-x(-1))+'" y="'+T+'" height="'+(F-T)+'" fill="#fff1d2"/>';
 for(let a of xt)z+=line(x(a),T,x(a),F)+txt(x(a),F+18,fmt(a),a===xt.at(-1)?'end':a===xt[0]?'start':'middle');
 for(let b of yt)z+=line(L,y(b),R,y(b))+txt(L-6,y(b)+4,fmt(b),"end",12.5);
 z+=line(L,T,L,F,"#819aaa")+line(L,F,R,F,"#819aaa")+txt(R,h-2,xlabel,"end",12.9);
 let lg=4;
 for(const {pts,label,col,dash} of lines){
   let style='stroke="'+pal[col]+'" stroke-width="2.25" fill="none" stroke-linejoin="round"'+(dash?' stroke-dasharray="6 3.5"':'');
   const points=pts.map(([a,b])=>x(a).toFixed(2)+","+y(b).toFixed(2)).join(" ");
   z+='<polyline points="'+points+'" '+style+' clip-path="url(#C'+n+')"/>';
   if(opt.markers)for(const [a,b] of pts)if(x(a)>=L&&x(a)<=R&&y(b)>=T&&y(b)<=F)z+='<circle cx="'+x(a)+'" cy="'+y(b)+'" r="2.7" fill="'+pal[col]+'"/>';
   z+='<path d="M'+lg+' 32h19" '+style+'/>'+txt(lg+24,36,label,"start",12.4);
   lg+=label.length*7+38;
 }
 return z+'</svg>';
}const ref=(url,name)=>'<a href="'+url+'">'+name+'</a>';
const doi=code=>ref("https://doi.org/"+code,"DOI "+code);
style+=`
main{overflow-wrap:break-word}
h2{font-size:17.2pt;margin:0 0 3.8mm}h3{margin-top:3mm}
h1{font-size:22.2pt;line-height:1.13}
.note{font-size:10.6pt;line-height:1.33;border-left:2.4pt solid #138173;background:#f0f7f6;padding:2.3mm 3.3mm;color:#234253;margin:2.6mm 0}
.note.warn{background:#fcf4e8;border-left-color:#ac6320}
.ann{font-size:11.6pt}
.small{font-size:11pt;line-height:1.32}.compact{font-size:11.55pt;line-height:1.32}
code{font:9.6pt Consolas;color:#006756}
.left td,.left th{text-align:left;vertical-align:top}
.left td:first-child{width:24%;font-weight:bold}
.left td:last-child{width:41%}
.books{font-size:11.15pt;line-height:1.29;margin:0;list-style:none;padding:0}
.books li{position:relative;padding-left:9mm;margin-bottom:2.55mm}
.books b{position:absolute;left:0;color:#006a65}
.toc a{display:flex;align-items:end;gap:4mm;justify-content:space-between;font:11.3pt/1.36 "Segoe UI";margin:.95mm 0;color:#1b4457}
.toc i{border-bottom:1px dotted #9ab0bb;flex:1;margin-bottom:4px}
.toc b{color:#057569;font-weight:600}
.rub{font:9pt "Segoe UI";letter-spacing:1pt;color:#04746a;text-transform:uppercase;margin-bottom:2.3mm}
@media screen{article{box-shadow:0 6px 24px #1c3e531a}}
`;
function publish(name,title,head,tail,css=""){
 const html='<!doctype html><html lang="ru"><head><meta charset="utf-8"><title>'+title+'</title><style>'+style+css+'</style></head><body>'+
 pages.map(({section,content},i)=>'<article id="p'+(i+1)+'"><header><b>'+head+'</b><span>'+section+'</span></header><main>'+content+'</main><footer><span>MOS Studio 2.12 &nbsp; / &nbsp; '+tail+'</span><b>'+(i+1)+' &nbsp; / &nbsp; '+pages.length+'</b></footer></article>').join("\n")+'</body></html>';
 fs.writeFileSync("docs/"+name+".html",html);
}
const box=(s,warning=false)=>'<div class="note'+(warning?' warn':'')+'">'+s+'</div>';
const nfmt=(v,d=4)=>v==null?"—":Math.abs(v)>0&&(Math.abs(v)<.001||Math.abs(v)>=1e5)?fmt(v/10**Math.floor(Math.log10(Math.abs(v))),d)+"·10<sup>"+Math.floor(Math.log10(Math.abs(v)))+"</sup>":fmt(v,d);
const toc=items=>'<div class="toc">'+items.map(([i,s])=>'<a href="#p'+i+'"><span>'+s+'</span><i></i><b>'+i+'</b></a>').join("")+'</div>';
module.exports={fmt,nfmt,fig,table,tr,chart,pal,get,page,pages,eq,ref,doi,box,toc,publish};
