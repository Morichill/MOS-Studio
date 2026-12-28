"use strict";
const $=id=>document.getElementById(id);
const colors={teal:"#008675",blue:"#386dd4",orange:"#ce731b",violet:"#875aba",red:"#c04e55",gray:"#6f8296",ink:"#1a3953"};
const icons={
wave:"M2 12h5l3-9 4 18 3-9h5",sun:"M12 2v2m0 16v2M2 12h2m16 0h2M5 5l1.5 1.5m11 11L19 19M5 19l1.5-1.5m11-11L19 5 M17 12a5 5 0 1 1-10 0 5 5 0 1 1 10 0",
folder:"M3 19V5h6l2 3h10v3M3 19l3-8h16l-3 8Z",save:"M4 3h13l4 4v14H3V3Z M7 3v6h9V3 M7 21v-8h10v8",
help:"M9 9a3 3 0 1 1 5 2c-2 1-2 2-2 3M12 17v.2M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0",
reset:"M4 4v6h6M4 10a8.5 8.5 0 1 1 1 7",play:"M6 4l13 8L6 20Z",curve:"M3 3v18h18M6 17c4-1 3-9 8-10h6M6 18c6 0 5-6 10-6h4",
layers:"M2 8l10-5 10 5-10 5zM2 12l10 5 10-5M2 16l10 5 10-5",check:"M12 2l9 4v6c0 5-5 8-9 10-4-2-9-5-9-10V6ZM8 12l3 3 5-6",
pin:"M7 3h10M9 3v7l-4 5h14l-4-5V3M12 15v7",download:"M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5",
x:"M6 6l12 12M6 18 18 6",bolt:"M14 2 4 14h7l-1 8 10-13h-7z",
clock:"M21 12a9 9 0 1 1-18 0 9 9 0 1 1 18 0M12 6v6l4 2",
sliders:"M4 6h4m4 0h8M4 12h10m4 0h2M4 18h1m4 0h11M8 4h4v4H8zM14 10h4v4h-4zM5 16h4v4H5z",
chip:"M5 5h14v14H5zM9 9h6v6H9zM8 2v3m8-3v3M8 19v3m8-3v3M2 8h3m-3 8h3m14-8h3m-3 8h3",
grid:"M3 3h18v18H3zM3 9h18M3 15h18M9 3v18M15 3v18",
charge:"M4 5h16M8 9v9m8-9v9M2 13h6m8 0h6M11 3h2",
eye:"M2 12Q12-2 22 12Q12 26 2 12ZM15 12a3 3 0 1 1-6 0 3 3 0 1 1 6 0",
};
const icon=k=>'<svg class="ic" aria-hidden="true" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.75" stroke-linecap="round" stroke-linejoin="round"><path d="'+icons[k]+'"/></svg>';
function fmt(x,d=3){
 if(!Number.isFinite(x))return "—";
 if(x===0)return "0";
 if(Math.abs(x)<.001 || Math.abs(x)>=1e5)return x.toExponential(Math.min(2,d)).replace(".",",").replace("e+","e");
 return Number(x.toPrecision(d)).toLocaleString("ru-RU",{maximumFractionDigits:8});
}
function ticks(low,high,n){
 const raw=(high-low)/n,pow=Math.pow(10,Math.floor(Math.log10(raw))),step=[1,2,2.5,5,10].find(v=>v*pow>=raw*.99999)*pow;
 const arr=[];for(let i=Math.ceil(low/step-1e-8);i<=Math.floor(high/step+1e-8);i++)arr.push(i*step);
 return arr;
}
let plots=[];
function plot(id,data,xKey,ys,opts={}){
 const el=$(id);
 const render=()=>{
 if(!el.isConnected)return;
 const W=Math.max(235,Math.floor(el.clientWidth)),H=opts.height||245;
 const x=d=>d[xKey],pad=ys.some(v=>v.dots)?.022*(x(data.at(-1))-x(data[0])):0;
 const xmin=opts.min??(x(data[0])-pad),xmax=opts.max??(x(data.at(-1))+pad), inv=v=>opts.log?Math.pow(10,v):v;
 const trans=v=>opts.log?Math.log10(Math.max(1e-12,v)):v;
 const xx=d=>x(d)>=xmin-1e-7&&x(d)<=xmax+1e-7;
 let arr=ys.flatMap(s=>(s.data||data).filter(xx).map(d=>d[s.key]).filter(v=>Number.isFinite(v)&&(!opts.log||v>0)).map(trans));
 if(!arr.length)arr=[0];
 let lo=Math.min(...arr),hi=Math.max(...arr);
 if(!opts.log&&!opts.tight){lo=Math.min(0,lo);hi=Math.max(0,hi)}
 if(hi-lo<1e-15){hi=lo+1}
 const span=hi-lo;
 hi+=.09*span;if(lo!==0)lo-=.08*span;
 if(opts.log){lo=Math.floor(lo);hi=Math.ceil(hi)}
 const sy=ticks(lo,hi,Math.floor((H-55)/35)),sx=ticks(xmin,xmax,Math.max(3,Math.floor((W-70)/62)));
 const precision=opts.log?3:Math.min(9,Math.max(3,Math.ceil(Math.log10(Math.max(1,Math.abs(hi),Math.abs(lo))/(hi-lo)))+2));
 const yt=v=>fmt(inv(v),precision);
 const L=Math.max(33,...sy.map(v=>yt(v).length*6.8+10)),R=W-13,T=27,B=H-35;
 const X=v=>L+(v-xmin)/(xmax-xmin)*(R-L),Y=v=>B-(trans(v)-lo)/(hi-lo)*(B-T);
 const line=(x1,y1,x2,y2,c,d='')=>'<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" stroke="'+c+'" '+d+'/>';
 const txt=(a,b,t,anchor='middle')=>'<text x="'+a+'" y="'+b+'" text-anchor="'+anchor+'">'+t+'</text>';
 let svg='<svg class="chart" role="img" aria-label="'+opts.y+' по оси '+opts.x+'" viewBox="0 0 '+W+' '+H+'" xmlns="http://www.w3.org/2000/svg"><defs><clipPath id="clip'+id+'"><rect x="'+L+'" y="'+T+'" width="'+(R-L)+'" height="'+(B-T)+'"/></clipPath></defs><g fill="#576e81" font-family="Segoe UI,Arial" font-size="11.5">';
 svg+=txt(2,14,opts.y,"start")+txt(R,H-3,opts.x,"end");
 for(let v of sy){let yy=Y(inv(v));svg+=line(L,yy,R,yy,"#e3eaf0")+txt(L-8,yy+4,yt(v),"end")}
 for(let v of sx){let px=X(v); svg+=line(px,T,px,B,"#e8eef3")+txt(px,B+16,fmt(v),px>R-13?"end":"middle")}
 svg+=line(L,B,R,B,"#b9cad5")+line(L,T,L,B,"#b9cad5")+'</g><g clip-path="url(#clip'+id+')">';
 if(opts.pulse){
   let p=opts.pulse,w=p.width, a=X(-w/2),b=X(w/2);
   if(p.pulse==="rect")svg+='<rect x="'+a+'" y="'+T+'" width="'+(b-a)+'" height="'+(B-T)+'" fill="#ffbf42" opacity=".16"/>';
   else{
     let d='M'+X(-2*w)+' '+B;
     for(let i=-100;i<=100;i++){let u=i/50;d+=' L'+X(u*w)+' '+(B-(B-T)*Math.exp(-4*Math.LN2*u*u))}
     svg+='<path d="'+d+'L'+X(2*w)+' '+B+'Z" fill="#ffbf42" opacity=".2"/>';
   }
 }
 for(const s of [...ys].reverse()){
   const d=s.data||data, points=d.filter(a=>Number.isFinite(a[s.key])&&(!opts.log||a[s.key]>0));
   let coords=points.map(a=>[X(x(a)).toFixed(2),Y(a[s.key]).toFixed(2)].join(","));
   if(s.dots)for(let xy of coords){let [x,y]=xy.split(",");svg+='<circle cx="'+x+'" cy="'+y+'" r="3" fill="white" stroke="'+s.color+'" stroke-width="1.6"/>'}
   else svg+='<polyline fill="none" points="'+coords.join(" ")+'" stroke="'+s.color+'" stroke-width="'+(s.width||2.2)+'" stroke-linecap="round" stroke-linejoin="round" '+(s.dash?'stroke-dasharray="'+s.dash+'"':'')+'/>';
 }
 if(opts.mark!=null)svg+=line(X(opts.mark),T,X(opts.mark),B,"#6b8190",'stroke-dasharray="3 4"');
 if(opts.dot){const d=opts.dot;svg+='<circle cx="'+X(x(d))+'" cy="'+Y(d[ys[0].key])+'" r="4.3" stroke="white" stroke-width="1.8" fill="'+ys[0].color+'"/>'}
 svg+='<g data-cross></g></g><rect data-catch x="'+L+'" y="'+T+'" width="'+(R-L)+'" height="'+(B-T)+'" fill="transparent" style="cursor:crosshair"/></svg>';
 el.innerHTML='<div class="legend">'+ys.map(s=>'<span><i style="--c:'+s.color+';border-top-style:'+(s.dash?"dashed":s.dots?"dotted":"solid")+'"></i>'+s.name+'</span>').join("")+'</div>'+svg+'<div class="tip"></div>';
 const overlay=el.querySelector('[data-catch]'),tip=el.querySelector('.tip'),cross=el.querySelector('[data-cross]');
 const nearest=(a,v)=>a.reduce((i,d,j)=>Math.abs(x(d)-v)<Math.abs(x(a[i])-v)?j:i,0);
 const value=ev=>xmin+(ev.clientX-overlay.getBoundingClientRect().left)/(R-L)*(xmax-xmin);
 overlay.onpointermove=ev=>{
   const index=nearest(data,value(ev)),d=data[index],px=X(x(d));
   let tag=opts.x.split(",")[0]+' = '+fmt(x(d),4)+' '+opts.x.split(",").at(-1).trim();
   let sg=line(px,T,px,B,"#537080",'stroke-dasharray="3 3"');
   for(const s of ys){
     const a=s.data||data;
     if(x(d)<x(a[0])-1e-8||x(d)>x(a.at(-1))+1e-8)continue;
     const val=(s.data?a[nearest(a,x(d))]:d)[s.key];if(!Number.isFinite(val))continue;
     sg+='<circle cx="'+px+'" cy="'+Y(val)+'" r="3.3" fill="'+s.color+'" stroke="white"/>';
     tag+='<div><i style="background:'+s.color+'"></i>'+s.name+'<b>'+fmt(val,Math.max(5,precision))+'</b></div>';
   }
   cross.innerHTML=sg;tip.innerHTML=tag;tip.style.display="block";tip.style.top="45px";
   tip.style.left=Math.max(0,px+tip.offsetWidth+15<W?px+12:px-tip.offsetWidth-12)+"px";
 };
 overlay.onpointerleave=()=>{cross.innerHTML="";tip.style.display="none"};
 if(opts.pick)overlay.onclick=ev=>opts.pick(nearest(data,value(ev)));
 };
 plots.push(render);render();
}
let resizing;
window.addEventListener("resize",()=>{clearTimeout(resizing);resizing=setTimeout(()=>plots.forEach(func=>func()),140)});
function scheme(p){
 const color=p.lambda<450?"#804ace":p.lambda<490?"#2379d1":p.lambda<570?"#00a566":p.lambda<610?"#d39b03":p.lambda<750?"#d44f31":"#a13465";
 const beam=x=>'<path d="M'+x+' 10v42" stroke="'+color+'" stroke-width="2" marker-end="url(#arrow)"/>';
 return '<svg class="scheme" viewBox="0 0 310 204" xmlns="http://www.w3.org/2000/svg" aria-label="Сечение КНИ-транзистора" role="img"><defs>'+
 '<marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="4" markerHeight="4" orient="auto-start-reverse"><path d="M0 0 10 5 0 10Z" fill="'+color+'"/></marker>'+
 '<linearGradient id="ray" x2="0" y2="1"><stop stop-color="'+color+'" stop-opacity="0"/><stop offset="1" stop-color="'+color+'" stop-opacity=".2"/></linearGradient>'+
 '<linearGradient id="chip" x2="0" y2="1"><stop stop-color="#d8ebff"/><stop offset="1" stop-color="#bed8f1"/></linearGradient>'+
 '<pattern id="buried" patternUnits="userSpaceOnUse" width="7" height="7"><rect width="7" height="7" fill="#e7eef5"/><path d="M0 0 7 7" stroke="#cfdae5"/></pattern></defs>'+
 '<rect x="16" y="146" width="278" height="37" rx="3" fill="#9db2c5"/><rect x="16" y="119" width="278" height="30" fill="url(#buried)"/>'+
 '<rect x="16" y="80" width="278" height="39" fill="url(#chip)"/><path fill="#5288c4" d="M16 80h74v39H16zM220 80h74v39h-74z"/>'+
 '<path fill="#e5cf93" d="M90 73h130v7H90z"/><path fill="#375470" d="M32 65h44v15H32zM234 65h44v15h-44zM90 56h130v17H90z"/>'+
 '<path stroke="#8195a8" stroke-width="1.4" d="M54 65V47m202 18V47"/><rect x="93" width="124" height="56" fill="url(#ray)"/>'+[113,141,169,197].map(beam).join('')+
 '<g font-family="Segoe UI,Arial" text-anchor="middle" font-size="12" font-weight="550" fill="#394f63"><text x="54" y="40">Исток</text><text x="256" y="40">Сток</text><text x="155" y="68" font-size="11" fill="white">Затвор</text>'+
 '<text x="54" y="104" fill="white">n⁺</text><text x="256" y="104" fill="white">n⁺</text><text x="155" y="104">Si · '+fmt(p.film)+' нм</text><text x="155" y="138">SiO₂ · '+fmt(p.box,4)+' нм</text><text x="155" y="170" fill="#193953">Подложка Si</text></g></svg>';
}
