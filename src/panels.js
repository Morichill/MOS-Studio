"use strict";
const mapLabels={absorbed:["Поглощённая энергия","Дж/см³","U"],F:["Флюенс на входе ячейки","Дж/см²","F"],pairs:["Сгенерировано пар","см⁻³","G∫"],nMax:["Пиковая плотность пар","см⁻³","nₘₐₓ"],tMax:["Нагрев решётки","К","ΔT"],Nt:["Добавочные центры","см⁻³","Nₜ"]};
const extraPairMaps={doseA:["Энергия от A","Дж/см³","Uₐ"],doseB:["Энергия от B","Дж/см³","Uᵦ"],crossBA:["Поглощение B на плазме A","Дж/см³","Uᵦ←ₐ"],crossAB:["Поглощение A на плазме B","Дж/см³","Uₐ←ᵦ"]};
Object.assign(mapLabels,{amorphous:["Аморфная доля к концу окна","доля","a"],crystal:["Кристаллическая доля","доля","c"],undecided:["Неопределённая доля","доля","u"],frontSpeed:["Пик оценки скорости фронта","м/с","v"],hotPeak:["Пик избыточной энергии","Дж/см³","Uₑ"],fluxHeat:["Тепло релаксации","Дж/см³","Qₑ"],backWave:["Локальное |E⁻/E⁺|², пик","отношение","ρ"],backShare:["Доля встречной мощности, пик","доля","ρ"]});
Object.assign(mapLabels,extraPairMaps,{enthalpy:["Пиковая энтальпия","Дж/см³","Hₘ"],melt:["Макс. доля расплава","доля","fₘ"],liquid:["Остаток расплава","доля","fₑ"],resolid:["Затвердевшая доля","доля","Δf"],liquidTime:["Интеграл доли жидкости","пс","∫f dt"]});
const tabNames={radiation:"Лазер и ионизирующее излучение",silicon:"МОП и объёмный кремний",lab:"Калибровка и проверка по публикациям",map:"Распределение по глубине",beam:"Оптика и энергия импульса",response:"Переходный процесс",iv:"Вольт-амперные характеристики",material:"Остаточные изменения",series:"Серии расчётов",test:"Проверка расчёта"};
const panel=html=>$("panel").innerHTML=html;
const card=(title,body,tools="")=>'<section class="card"><div class="cardhead"><h2>'+title+'</h2>'+tools+'</div>'+body+'</section>';
const chart=(id,title,tools="",desc="")=>card(title,'<div class="plot" id="'+id+'"></div>'+note(desc),tools);
const twin=(a,b,kind="twocol")=>'<div class="'+kind+'">'+a+b+'</div>';
const note=t=>t?'<div class="compact">'+t+'</div>':"";
const badge=(s,c="")=>'<span class="badge '+c+'">'+s+'</span>';
const tag=t=>'<div class="sectionTag">'+t+'</div>';
const btn=(id,t,c="")=>'<button id="'+id+'" class="'+c+'">'+t+'</button>';
const ctl=(id,options,value)=>'<select aria-label="Выбор режима" id="'+id+'">'+opts(options,value)+'</select>';
const graph=(key,name,col="teal",data,dash)=>({key,name,color:colors[col],data,dash});
const valueText=(v,u="",d=4)=>(typeof v==="string"?v:fmt(v,d))+(u?" "+u:"");
function rows(arr){return arr.map(([k,v,u,d])=>'<div class="row"><span>'+k+'</span><strong>'+valueText(v,u,d)+'</strong></div>').join("")}
function metrics(items){$("metrics").innerHTML=items.map(([i,t,x,u=""])=>'<div class="metric"><small>'+icon(i)+t+'</small><b>'+(typeof x==="string"?x:fmt(x,4))+' <span>'+u+'</span></b></div>').join("")}
const both=(v,w,u="")=>fmt(v,4)+" → "+fmt(w,4)+" "+u;
const cond=r=>L.devices[r.p.type].label+" ⁄ "+fmt(r.p.lambda,5)+" нм · "+duration(r.p.width)+(r.pair?" + "+duration(r.p.widthB)+" · B − A = "+duration(r.p.delayB):"")+" · "+fmt(r.b.energy*1e9,4)+" нДж · "+choices.shape[r.p.shape]+" · "+(r.p.source==="front"?"от затвора":"с тыла");
let view={map:"absorbed",r:0,z:0,log:true,full:false,zoom:false,ivlog:false,ivpulse:true,pRange:"pulse",beam:[],seriesKey:"focus",y:"zNt_um",settings:null,goal:0,minN:0};
function initView(r,keepScan){
 const p=r.p;
 if(!current)return;
 if(!r.field[view.map])view.map="absorbed";
 if(view.map==="Nt"&&p.damage==="off")view.map="absorbed";
 view.r=p.probeR;view.z=p.probeZ;view.zoom=false;
 view.channelZoom=p.type==="mos"&&p.stack==="soi"||p.type!=="igbt"&&p.damage==="manual";
 if(!keepScan){view.goal=Math.max(0,p.focus);view.minN=0;view.settings=null;view.second="";view.bSettings=null;view.seriesKey=p.damage==="manual"?"manualZ":"focus";view.y=p.damage==="off"?"zU_um":"zNt_um";if(r.mos)view.y=p.damage==="off"?"primary_fC":"dVT_mV";if(r.pair){view.seriesKey="delayB";view.y=p.damage==="off"?"BA_pJ":"zNt_um"}if(p.damage==="addedRate"){view.y="VCE1_V";view.seriesKey="layerStart"}else if(p.solver==="fv"&&p.type==="igbt"&&p.damage==="off"){view.y="VCE1_V";view.seriesKey="tau"}}
 reference=reference?.p.type===p.type?reference:null;
}
function status(){
 const c=current;if(!c)return;
 const s=c.status,t=c.issues.find(v=>v.severity===s);
 let out=dirty?'<div class="statusLine caution">'+icon("sliders")+'Параметры изменены. Графики соответствуют последнему расчёту.</div>':"";
 if(t){
  const msg=s===3?"За границей модели. Числа нельзя использовать как прогноз.":s===2?t.text:c.issues.find(v=>v.code==="surrogate")?"Глубина и число новых центров зависят от калибровки модели.":t.text;
  out+='<div class="statusLine '+(s===3?'alert':s===2?'caution':'')+'">'+icon("help")+'<span>'+msg+'</span><button class="link" id="issues">Подробнее · '+c.issues.length+'</button></div>';
 }
 if(reference)out+='<div class="statusLine">'+icon("pin")+'Закреплено · '+cond(reference)+'<button class="link" id="cmp">Сводка</button></div>';
 $("messages").innerHTML=out;
 if($("issues"))$("issues").onclick=()=>modal("Применимость модели",issues(c));
 if($("cmp"))$("cmp").onclick=()=>{
  const a=X.summary(reference),b=X.summary(c);
  modal("Закреплённый → текущий",rows(Object.keys(outputs(c.p)).map(k=>[outputs(c.p)[k],both(a[k],b[k])]))+note("Единицы токов · "+c.unit+". Подвижность указана для канала."));
 };
}
function issues(c){
 return c.issues.map(a=>'<p>'+badge(["","Условие","Проверить","Вне модели"][a.severity],["","","caution","alert"][a.severity])+" "+a.text+'</p>').join("")||"Диагностика не выявила нарушений встроенных критериев. Проверьте соответствие материала и параметров образцу.";
}
function draw(){
 const r=current;if(!r)return;
 plots=[];
 $("heading").textContent=r.pair&&tab==="beam"?"Два импульса · МОП":tabNames[tab];$("conditions").textContent=cond(r);
 $("pin").innerHTML=icon(reference?"x":"pin")+(reference?"Открепить":"Сравнить");$("pin").classList.toggle("active",!!reference);
 document.querySelectorAll("[data-tab]").forEach(v=>v.classList.toggle("active",v.dataset.tab===tab));
 $("state").textContent=r.g.nr+" × "+r.g.nz+" ячеек · "+(r.signal.length-1)+" шагов · "+fmt(r.ms/1000,3)+" с";
 status();
 ({radiation:radiationPanel,silicon:siliconPanel,lab:labPanel,map:mapPanel,beam:beamPanel,response:responsePanel,iv:ivPanel,material:materialPanel,series:seriesPanel,test:testPanel})[tab](r);
 document.querySelectorAll("[data-job]").forEach(v=>v.disabled=!!worker);
}
function exportRows(){
 const r=current;
 switch(tab){
 case "radiation":return radiationRows;
 case "lab":return labRows;
 case "silicon":return siliconRows;
 case "map":return X.axial(r,view.r);
 case "beam":return view.beam;
 case "response":return r.signal;
 case "iv":{const a=D.iv(r,timeIdx);return a.out.map((v,i)=>({t_ps:r.signal[timeIdx].t,Ud:v.x,I0:v.before,It:v.during,I1:v.after,Ug:a.transfer[i].x,Id0:a.transfer[i].before,Idt:a.transfer[i].during,Id1:a.transfer[i].after,gm0:a.transfer[i].g0,gm1:a.transfer[i].g1,unit:r.unit}))}
 case "material":return r.profiles;
 case "series":return scan?.rows;
 case "test":return gridTest||[X.summary(r)];
 }
}
const palette=[[11,29,59],[22,52,98],[13,99,137],[6,146,153],[44,187,154],[199,222,115],[255,194,71],[255,123,53],[254,246,188]];
function tone(u){
 const t=Math.max(0,Math.min(1,u))*(palette.length-1),k=Math.min(palette.length-2,Math.floor(t));
 return palette[k].map((x,i)=>Math.round(x+(palette[k+1][i]-x)*(t-k)));
}
function paintMap(r,xy=false){
 const canvas=$("heatmap"),ctx=canvas.getContext("2d"),box=$("mapArea");
 const {g,p,b}=r,key=view.map,field=r.field[key],peak=r.peaks[key],mx=peak.peak;
 const [name,unit,sym]=mapLabels[key];
 const W=Math.floor(box.clientWidth),H=xy?W-3:W>=450?268:230;
 if(W<100)return;
 const d=Math.min(2,window.devicePixelRatio||1.5);
 canvas.width=W*d;canvas.height=H*d;canvas.style.height=H+"px";ctx.scale(d,d);
 const l=48,top=21,w=W-l-13,h=H-top-37;
 const maxR=xy?b.waist*1e6*1.65:Math.min(g.rmax*1e6,view.full?Infinity:Math.max(b.waist*1e6*2.15,(peak.r||0)*1.25,view.r*1.1));
 const maxZ=view.zoom&&!xy?Math.min(p.depth,Math.max(.05,(peak.z||.1)*2.5,Math.min(.5,p.depth*.03))):p.depth;
 const xleft=xy?-maxR:0,xright=xy?maxR:maxZ;
 const posX=v=>l+w*(v-xleft)/(xright-xleft),posY=v=>top+h*(1-v/maxR)/2;
 const getX=a=>xleft+(xright-xleft)*(a-l)/w,getY=a=>maxR*(1-2*(a-top)/h);
 const iw=Math.round(w*d),ih=Math.round(h*d),img=ctx.createImageData(iw,ih),lut=Array.from({length:256},(_,i)=>tone(i/255));
 const gx=Array.from({length:iw},(_,i)=>getX(l+w*(i+.5)/iw));
 const iz=gx.map(z=>L.locate(g.Z,z*1e-6));
 const scale=v=>!v?0:view.log&&!xy?Math.max(0,1+Math.log10(v)/5):v;
 for(let j=0;j<ih;j++){
  const y=getY(top+h*(j+.5)/ih),ir=L.locate(g.R,Math.abs(y)*1e-6);
  for(let i=0;i<iw;i++){
   const k=4*(j*iw+i);
   const v=xy?L.spatial(p,Math.hypot(gx[i],y)/(b.waist*1e6)):mx?field[iz[i]*g.nr+ir]/mx:0;
   const rgb=lut[Math.min(255,Math.round(scale(v)*255))];
   img.data[k]=rgb[0];img.data[k+1]=rgb[1];img.data[k+2]=rgb[2];img.data[k+3]=255;
  }
 }
 ctx.putImageData(img,Math.round(l*d),Math.round(top*d));
 ctx.font="11.5px Segoe UI, sans-serif";ctx.fillStyle="#506982";ctx.textAlign="right";
 for(let v of ticks(-maxR,maxR,5))ctx.fillText(fmt(v),l-7,posY(v)+4);
 ctx.fillText(xy?"y, мкм":"±r, мкм",l+1,12);
 for(let v of ticks(xleft,xright,Math.max(3,Math.floor(w/62)))){ctx.textAlign=posX(v)>l+w-15?"right":"center";ctx.fillText(fmt(v),posX(v),top+h+15)}
 ctx.textAlign="right";ctx.fillText(xy?"x, мкм":"Глубина z, мкм",l+w,H-3);
 function line(x1,y1,x2,y2,stroke,dash=[]){ctx.beginPath();ctx.setLineDash(dash);ctx.strokeStyle=stroke;ctx.moveTo(x1,y1);ctx.lineTo(x2,y2);ctx.stroke()}
 line(l,posY(0),l+w,posY(0),"#fff5",[3,5]);
 if(!xy&&r.pair){
   for(const [z,name,color] of [[p.focus,"A","#ccf9ff"],[p.focusB,"B","#ffc068"]]){
     if(z<0||z>maxZ)continue;
     const f=posX(z);line(f,top,f,top+h,color,name==="A"?[5,4]:[2,3]);
   }
   ctx.textAlign="left";ctx.fillText("A "+fmt(p.focus,5)+"  /  B "+fmt(p.focusB,5)+" мкм",l,12);
 }else if(!xy&&p.focus>=0&&p.focus<=maxZ){
   const f=posX(p.focus);line(f,top,f,top+h,"#ffffffbf",[4,4]);
   ctx.textAlign=f>l+w-90?"right":f<l+75?"left":"center";ctx.fillText("Фокус "+fmt(p.focus)+" мкм",f,12);
 }
 if(!xy){
   const cx=posX(view.z),cy=posY(view.r);
   if(cx<=l+w&&cy>=top){
    ctx.setLineDash([]);ctx.beginPath();ctx.arc(cx,cy,5,0,2*Math.PI);ctx.lineWidth=3.5;ctx.strokeStyle="#112944";ctx.stroke();ctx.lineWidth=1.8;ctx.strokeStyle="white";ctx.stroke();
   }
 }
 const tip=$("mapTip");
 const at=e=>{
   const rect=canvas.getBoundingClientRect(),a=e.clientX-rect.left,c=e.clientY-rect.top;
   if(a<l||a>l+w||c<top||c>top+h)return;
   const z=getX(a),rv=getY(c),ir=L.locate(g.R,Math.abs(rv)*1e-6),iz=L.locate(g.Z,z*1e-6);
   return {z,rv,a,c,ir,iz};
 };
 canvas.onpointerleave=()=>tip.style.display="none";
 canvas.onpointermove=e=>{
   const v=at(e);if(!v)return canvas.onpointerleave();
   const {z,rv,a,c,ir,iz}=v;
   tip.innerHTML=xy?"r = "+fmt(Math.hypot(z,rv))+" мкм<br>I / Iₘ = "+fmt(L.spatial(p,Math.hypot(z,rv)/(b.waist*1e6))):
   g.media[iz]+" · z = "+fmt(z,4)+" мкм<br>r = "+fmt(Math.abs(rv))+" мкм<br>"+sym+" = "+fmt(field[iz*g.nr+ir],4)+" "+unit;
   tip.style.display="block";tip.style.left=Math.max(0,a+tip.offsetWidth+15<W?a+12:a-tip.offsetWidth-12)+"px";tip.style.top=Math.max(0,c-tip.offsetHeight-8)+"px";
 };
 canvas.onclick=e=>{const v=at(e);if(!v||xy)return;view.r=Math.abs(v.rv);view.z=v.z;draw()};
}
const canvasMarkup='<div id="mapArea"><canvas role="img" aria-label="Карта распределения" id="heatmap"></canvas><div class="tip" id="mapTip"></div></div>';
const mapLegend=(lo,hi)=>'<div id="legendGradient" style="background:linear-gradient(to right,'+palette.map(v=>'rgb('+v+')').join(",")+')"></div><div class="flex compact" style="justify-content:space-between;margin-top:3px"><span>'+lo+'</span><span>'+hi+'</span></div>';
function checkControl(k,t,v){return '<label class="checklabel"><input type="checkbox" id="'+k+'" '+(v?'checked':'')+'>'+t+'</label>'}
function bindCheck(k){$(k).onchange=e=>{view[k]=e.target.checked;draw()}}
function mapPanel(r){
 const {p,b,peaks:k,g}=r,v=view.map,u=k[v],[name,unit,sym]=mapLabels[v],m=Object.fromEntries(Object.entries(mapLabels).filter(([k])=>r.field[k]).map(([k,v])=>[k,v[0]]));
 const zview=view.z,rv=view.r;
 metrics([["bolt","Поглощено",r.absorbed*1e9,"нДж"],["wave","Пик пар",k.nMax.peak,"см⁻³"],["sun","Макс. нагрев",k.tMax.peak,"К"],p.damage==="off"?["layers","Пик энергии",k.absorbed.z,"мкм"]:["layers","Пик центров",k.Nt.z,"мкм"]]);
 const j=L.locate(g.R,rv*1e-6),i=L.locate(g.Z,zview*1e-6),ix=i*g.nr+j;
 const center=card("Сечение пучка",canvasMarkup+mapLegend(view.log&&u.peak?"≤ "+fmt(u.peak*1e-5):"0",fmt(u.peak,4)+" "+unit)+
  '<div class="mapbar">'+checkControl("log","Лог. цвет",view.log)+checkControl("full","Весь радиус",view.full)+checkControl("zoom","У входа",view.zoom)+btn("atPeak","К пику","link")+'</div>',ctl("mapChoice",m,v));
 const info=card("Локализация",tag("Максимум "+sym)+'<div class="heroNumber">'+fmt(u.peak,4)+' '+unit+'</div>'+rows([["Глубина z",u.z,"мкм"],["Радиус r",u.r,"мкм"],["Ширина FWHM",u.span,"мкм"],["Центр тяжести z",u.centroid,"мкм"]])+tag("Срез · "+g.media[i])+rows([["z от входа",zview,"мкм"],["x от затвора",p.source==="front"?zview:p.depth-zview,"мкм"],["Радиус r",rv,"мкм"],[sym,r.field[v][ix],unit]]),badge("r × z","subtle"));
 const data=X.axial(r,rv),cross=X.crossSection(r,zview);
 panel(twin(center,info,"split")+twin(chart("axis","Вдоль луча",badge("r = "+fmt(rv)+" мкм")),chart("radial","По радиусу",badge("z = "+fmt(zview)+" мкм")))+
  card("Данные сечения",note("Нажмите на карту, чтобы переместить срез. Общая кнопка CSV выгружает продольный профиль. FWHM вычислена вдоль z через глобальный максимум. Нагрев и концентрация достигают максимума в каждой точке в своё время.")+
  '<div class="operation">'+btn("crossCSV","Поперечный CSV")+btn("allCSV","Все ячейки CSV")+btn("setProbe","Назначить зондом")+'</div>'));
 const redraw=()=>paintMap(r);plots.push(redraw);redraw();
 $("mapChoice").onchange=e=>{view.map=e.target.value;draw()};
 ["log","full","zoom"].forEach(bindCheck);
 $("atPeak").onclick=()=>{if(!u.peak)return notify("Нет ненулевого максимума.");view.r=u.r;view.z=u.z;view.zoom=false;draw()};
 $("crossCSV").onclick=()=>downloadSheet(cross,"radial");
 $("allCSV").onclick=()=>downloadSheet(Array.from(g.z,(z,i)=>X.crossSection(r,z*1e6).map(v=>({...v,x:g.x[i]*1e6,medium:g.media[i]}))).flat(),"rz");
 $("setProbe").onclick=()=>{draft.probeR=rv;draft.probeZ=zview;side="sim";fields(true);changed();tab="response";calculate()};
 const y=v==="Nt"?"localNt":v,old=reference?.field[v]?X.axial(reference,rv):null;
 plot("axis",data,"z",[graph(y,sym),...(old?[graph(y,"Закреплено","gray",old,"4 4")]:[])],{x:"z, мкм",y:sym+", "+unit,mark:zview,height:211});
 plot("radial",cross,"r",[graph(v,sym,"blue")],{x:"r, мкм",y:sym+", "+unit,mark:rv,height:211,max:view.full?undefined:Math.min(g.rmax*1e6,Math.max(3*b.waist*1e6,rv*1.15,(u.r||0)*1.5))});
}

function beamPanel(r){
 if(r.pair)return dualPanel(r);
 const {p,b}=r;
 metrics([["bolt","Пик мощности",b.peak,"Вт"],["sun","Пик интенсивности",b.I*1e-13,"ГВт/см²"],["wave","Флюенс в фокусе",b.F*1e-4,"Дж/см²"],["clock","Средняя мощность",b.avg*1e3,"мВт"]]);
 panel(twin(card("Пятно в перетяжке",'<div style="max-width:339px;margin:auto">'+canvasMarkup+'</div>'+mapLegend("0","I / Iₘ = 1"),badge(choices.shape[p.shape])),
   card("Геометрическая оптика",rows([["Энергия фотона",b.ev,"эВ"],["Ширина зоны",b.m.gap,"эВ"],["Перетяжка w₀",b.waist*1e6,"мкм"],["Длина Рэлея",b.zr*1e6,"мкм"],["Апертура NA",b.na],["Радиус на входе",b.radius(0)*1e6,"мкм"],["Эфф. площадь",b.area0*1e12,"мкм²"],["Пик F на входе",b.F0*1e-4,"Дж/см²"]])+note("Указаны значения до отражения и поглощения. Действительный локальный флюенс смотрите на карте поля."),badge("n = "+fmt(b.n),"subtle")))+
   twin(chart("temporal","Мощность во времени",badge(choices.pulse[p.pulse])),chart("beamR","Профиль интенсивности",btn("normal","Все профили","link")))+
   twin(card("Оптические коэффициенты",rows([["Отражение R",100*b.R,"%"],["Доля на входе",100*b.eff,"%"],["Поглощение α",b.alpha*.01,"см⁻¹"],["Длина 1/α",b.alpha?1e6/b.alpha:null,"мкм"],["Коэффициент β",b.beta*1e11,"см/ГВт"]])+note("n и k интерполируются по справочным данным. Автоматический β — приближение по опорным значениям. Оптика барьера, оксида и металла задаётся через пропускание."),badge(b.m.name)),
    card("Баланс энергии",rows([["До входа",b.energy*(1-b.eff)*1e9,"нДж"],["Один фотон",r.one*1e9,"нДж"],["Два фотона",r.two*1e9,"нДж"],["Паразитное",r.passive*1e9,"нДж"],...(r.pair&&p.frontModel!=="off"?[["Отражено внутри",r.pair.reflected*1e9,"нДж"]]:[]),["На выходе",r.transmitted*1e9,"нДж"],["Число пар",r.generated]])))+
   chart("cone","Огибающая пучка",badge("w(z)","subtle"),"Параксиальная геометрия без аберраций и плазменной расфокусировки."));
 const render=()=>paintMap(r,true);plots.push(render);render();
 const a=Array.from({length:301},(_,i)=>{
   const u=2.2*i/300,x=(2*i/300-1)*Math.max(1,b.extent)*1.12;
   return {t_ps:x*p.width,P_W:b.peak*L.temporal(p,x)/b.tmax,r_um:u*b.waist*1e6,I_GW_cm2:b.I*1e-13*L.spatial(p,u),z_um:i*p.depth/300,w_um:b.radius(i*p.depth*1e-6/300)*1e6,
   ...Object.fromEntries(Object.keys(choices.shape).map(k=>[k,L.spatial({...p,shape:k},u)]))};
 });
 const series=p.pulse==="satellite"?L.timeline(p,b).ts.filter(t=>t<=p.width*b.extent).map(t=>({t_ps:t,P_W:b.peak*L.temporal(p,t/p.width)/b.tmax})):a;
 view.beam=series===a?a:Array.from({length:Math.max(series.length,a.length)},(_,i)=>({...a[i],t_ps:series[i]?.t_ps,P_W:series[i]?.P_W}));
 plot("temporal",series,"t_ps",[graph("P_W","P(t)")],{x:"t, пс",y:"P, Вт",height:223});
 const all=Object.entries(choices.shape).map(([k,v],i)=>graph(k,v,["teal","orange","violet","gray","blue"][i]));
 plot("beamR",a,"r_um",view.allShape?all:[graph("I_GW_cm2","I(r)","blue")],{x:"r, мкм",y:view.allShape?"I / Iₘ":"I, ГВт/см²",height:223});
 $("normal").textContent=view.allShape?"Текущий":"Все профили";$("normal").onclick=()=>{view.allShape=!view.allShape;draw()};
 plot("cone",a,"z_um",[graph("w_um","Радиус w","violet")],{x:"z, мкм",y:"w, мкм",height:190,mark:p.focus});
}
function timeBar(r){
 return '<div class="timebar"><span class="slabel">Момент</span><input aria-label="Индекс времени" type="range" min="0" max="'+(r.signal.length-1)+'" step="1" value="'+timeIdx+'" id="time"><b id="timeText">'+duration(r.signal[timeIdx].t)+'</b>'+btn("peakTime","Пик ΔI")+btn("switchTime",tab==="iv"?"Отклик":"ВАХ")+'</div>';
}
function setTime(r,refresh){
 const set=i=>{timeIdx=i;$("time").value=i;$("timeText").textContent=duration(r.signal[i].t);refresh()};
 $("time").oninput=e=>set(+e.target.value);
 $("peakTime").onclick=()=>set(r.electrical.index);
 $("switchTime").onclick=()=>{tab=tab==="iv"?"response":"iv";draw();$("main").scrollTop=0};
 return set;
}
function responsePanel(r){
 const {p,electrical:e,unit:u,signal:a}=r;
 const max=view.pRange==="pulse"?Math.min(a.at(-1).t,r.pair?r.b.pair.right+Math.max(p.width,p.widthB):(r.b.extent+3)*p.width):view.pRange==="medium"?Math.min(a.at(-1).t,Math.max(12*p.width,2*p.tau*1e3,r.b.pair?.right||0)):a.at(-1).t;
 const range={x:"t, пс",max};
 metrics([["wave","Пик ΔI",e.peak.delta,u],["clock","Время пика",duration(e.peak.t)],["charge","Интеграл ΔI",e.integral,e.qUnit],["curve","После фильтра",e.filtered.filtered,u]]);
 panel(card("Приращение тока",'<div class="plot" id="current"></div>'+timeBar(r)+'<div class="chartbar" id="instant"></div>',ctl("timeRange",{pulse:"Около импульса",medium:"Рекомбинация",full:"Всё время"},view.pRange))+
   twin(chart("pairT","Избыточные пары",badge("Зонд и максимум")),chart("tempT","Температура решётки"))+
   twin(chart("gateT","Подвижность канала"),chart("trapT","Заполнение ловушек"))+
   chart("energyT","Распределение поглощённой энергии",badge("Накоплено","subtle"),"Зонд при z = "+fmt(p.probeZ)+" мкм и r = "+fmt(p.probeR)+" мкм. Показано одно воздействие от начального состояния, для пары учитываются оба импульса. Интеграл тока ограничен временем наблюдения."));
 $("timeRange").onchange=v=>{view.pRange=v.target.value;draw()};
 const other=reference?[graph("delta","Закреплено","gray",reference.signal,"5 4")]:[];
 let set;
 const refresh=()=>{
   plots.length=0;const v=a[timeIdx];
   $("instant").innerHTML=badge("I = "+valueText(v.current,u))+badge("ΔI = "+valueText(v.delta,u),"subtle")+badge("Vₜ = "+fmt(v.vt,5)+" В","subtle")+badge("T зонда = "+fmt(v.T,6)+" К","subtle")+(v.t>max?badge("Срез за окном","caution"):"");
   const op={...range,mark:v.t,pick:i=>set(i),height:217};
   plot("current",a,"t",[graph("delta","Сумма"),graph("direct","Фотопроводимость","blue",null,"5 4"),graph("channel","Канал","orange"),...(p.rc?[graph("filtered","Фильтр","violet")]:[]),...other],{...op,height:256,y:"ΔI, "+u});
   plot("pairT",a,"t",[graph("N","Зонд"),graph("Nmax","Пик","blue"),graph("ng","У затвора","violet")],{...op,y:"n, см⁻³"});
   plot("tempT",a,"t",[graph("T","Зонд"),graph("Tmax","Пик","orange"),graph("Tch","Канал","blue")],{...op,y:"T, К",tight:true});
   plot("gateT",a,"t",[graph("mu","μ","blue")],{...op,y:"μ, см²/(В·с)",tight:true});
   plot("trapT",a,"t",[graph("filled","Доля занятых","violet")],{...op,y:"f"});
   plot("energyT",a,"t",[graph("hot","Горячие носители","orange"),graph("stored","Энергия пар","blue"),graph("lattice","Решётка"),graph("sink","Теплоотвод","gray"),graph("emitted","Излучение","violet")],{...op,y:"E, нДж"});
 };
 set=setTime(r,refresh);refresh();
}
function ivMetrics(r){
 const {electrical:e,unit:u}=r;
 metrics([["chip","До",e.before,u],["curve","После",e.after,u],["wave","Изменение",e.delta,"%"],["charge","Сдвиг порога",r.dev.shift*1e3,"мВ"]]);
}
function ivPanel(r){
 const {p,unit:u,electrical:e}=r,is=p.type==="igbt",output=is?"UКЭ":"UСИ",gate=is?"UЗЭ":"UЗИ",y=(is?"J":"I")+", "+u;
 ivMetrics(r);
 panel(card("Момент наблюдения",timeBar(r)+'<div class="operation">'+checkControl("ivpulse","Отклик в выбранный момент",view.ivpulse)+checkControl("ivlog","Логарифм тока",view.ivlog)+'</div>'+note("«До» — исходная структура. «После» — остывшая структура с новыми центрами. Временная кривая относится к обратимому отклику на первое воздействие, включая обе компоненты пары."),badge(choices.damage[p.damage],"subtle"))+
  twin(chart("out","Выходная ВАХ",badge(gate+" = "+fmt(p.vg)+" В")),chart("transfer","Передаточная ВАХ",badge(output+" = "+fmt(p.vd)+" В")))+
  twin(chart("gm","Крутизна"),chart("residual","Изменение после остывания"))+
  card("Рабочая точка",rows([["Подвижность канала",both(e.pre.mu,e.post.mu,"см²/(В·с)")],["Порог",both(e.pre.vt,e.post.vt,"В")],["Крутизна",both(e.pre.gm,e.post.gm,u+"/В")],...(r.dev.base.het?[["Электроны 2DEG",both(e.pre.ns,e.post.ns,"см⁻²")]]:[]),["Эффективная ёмкость",r.dev.base.C*100,"мкФ/см²"]]),badge("До → после")));
 bindCheck("ivlog");bindCheck("ivpulse");
 const old=reference?D.iv(reference,reference.tIndex):null;
 const render=()=>{
  plots=[];const a=D.iv(r,timeIdx);
  const traces=k=>[graph("before","До","gray",null,"5 4"),...(view.ivpulse?[graph("during","В момент t","orange")]:[]),graph("after","После"),...(old?[graph("after","Закреплено","violet",old[k],"3 4")]:[])];
  const op={y,log:view.ivlog,height:249};
  plot("out",a.out,"x",traces("out"),{...op,x:output+", В",mark:p.vd});
  plot("transfer",a.transfer,"x",traces("transfer"),{...op,x:gate+", В",mark:p.vg});
  plot("gm",a.transfer,"x",[graph("g0","До","gray",null,"5 4"),graph("g1","После")],{x:gate+", В",y:"gₘ, "+u+"/В",height:213});
  plot("residual",a.out,"x",[graph("delta","После − до","violet")],{x:output+", В",y:"Δ"+y,height:213});
 };
 setTime(r,render);render();
}
function materialPanel(r){
 const {p,electrical:e,dev:d,profiles:a,peaks:k}=r,is=p.type==="igbt",g0=e.pre,g1=e.post;
 const valid=is&&Number.isFinite(g0.Vce)&&Number.isFinite(g1.Vce);
 if(p.damage==="addedRate")metrics([["layers","Начало x",p.layerStart,"мкм"],["eye","Толщина слоя",p.layerThickness,"мкм"],["clock","Добавка Δ(1/τ)",p.layerRate,"с⁻¹"],["curve","Изменение UКЭ",valid?g1.Vce-g0.Vce:"—","В"]]);
 else metrics([["layers","Пик Nₜ",k.Nt.peak,"см⁻³"],["eye","В канале",d.def,"см⁻³"],["wave","μ после",g1.mu,"см²/В·с"],["charge","Сдвиг порога",d.shift*1e3,"мВ"]]);
 const power=card("База IGBT",rows([["Падение UКЭ",both(g0.Vce,g1.Vce,"В")],["Сохранённый заряд",valid?both(g0.stored,g1.stored,"мкКл/см²"):"—"],["Q / (ηJ)",valid?both(g0.tau,g1.tau,"нс"):"—"],["До 10 % заряда",valid?both(g0.tail.t10,g1.tail.t10,"нс"):"—"]].filter(()=>is))+note("Оценка спада заряда при снятии инжекции. Для коммутационных потерь нужна модель внешней цепи."),badge("J = "+fmt(p.jTest)+" А/см²"));
 const state=card("У затвора",rows([["Порог Vₜ",both(g0.vt,g1.vt,"В")],["Подвижность μ",both(g0.mu,g1.mu,"см²/В·с")],["Ток",both(e.before,e.after,r.unit)],["Эффективный слой",d.sheet,"см⁻²"]]),badge("До → после"));
 const model=card("Профиль центров",rows([["Глубина пика",k.Nt.z,"мкм"],["Ширина",k.Nt.span,"мкм"],["Масштаб рассеяния",p.scatter,"см⁻³"],["Сечение захвата",p.sigma,"см²"]]),badge(choices.damage[p.damage],"subtle"));
 panel(twin(state,is?power:model)+(is?"":'<div class="chartbar">'+checkControl("channelZoom","Увеличить область затвора",view.channelZoom)+"</div>")+twin(chart("defects",p.damage==="addedRate"?"Добавочная рекомбинация":"Концентрация центров",badge(choices.damage[p.damage],"subtle")),chart("mobility","Локальная подвижность"))+
  twin(chart("tauZ","Время жизни"),is&&valid?chart("plasma","Плазма в базе",badge("J = "+fmt(p.jTest)+" А/см²")):is?model:chart("channelQ","Листовая плотность канала"))+
  (valid?chart("tailQ","Спад заряда после выключения",btn("saveTail","CSV хвоста"),"Доля заряда в базе, отсчитанная от момента отключения инжекции. Время t₁₀ относится к Q, а не к току вывода."):"")+
  card("Как читать профили",note("z — от освещённой поверхности, x в CSV — от затвора. Для фотоиндуцированных центров показано среднее под затвором (для компактной модели по диску сбора) и локальное значение при r = "+fmt(view.r)+" мкм. Заданный вручную и загруженный слои однородны в поперечнике. Линии через изолятор не означают переноса в нём.")));
 if(!is)bindCheck("channelZoom");
 const bound=Math.min(p.depth,Math.max(r.g.front*1e6+p.gateDepth*.005,p.type==="mos"&&p.stack==="soi"?p.film*.001:0,p.damage==="manual"?p.manualZ+4*p.manualSigma:0));
 const limits=!is&&view.channelZoom?p.source==="front"?{min:0,max:bound}:{min:p.depth-bound,max:p.depth}:{};
 const op={x:"z, мкм",height:225,mark:p.focus,...limits},ax=X.axial(r,view.r),old=reference?[graph("Nt","Закреплено","gray",reference.profiles,"4 4")]:[];
 if(p.damage==="addedRate")plot("defects",d.final.bulk.profileAt,"x",[graph("extra_rate_s","Слой","orange")],{x:"x, мкм",y:"Δ(1/τ), с⁻¹",min:Math.max(p.driftStart,p.layerStart-2*p.layerThickness),max:Math.min(p.depth,p.layerStart+3*p.layerThickness),height:225});else plot("defects",ax,"z",[graph("Nt","Среднее"),graph("localNt","Локально","orange",null,"4 4"),...old],{...op,y:"Nₜ, см⁻³"});
 plot("mobility",a,"z",[graph("mu0","До","gray",null,"5 4"),graph("mu","После","blue")],{...op,y:"μₙ, см²/(В·с)",tight:true});
 plot("tauZ",a,"z",[graph("tau","После","violet")],{...op,y:"τ, нс",tight:true});
 if(valid){
   plot("plasma",a,"z",[graph("plasma0","До","gray",null,"5 4"),graph("plasma","После")],{...op,y:"Δp, см⁻³"});
   plot("tailQ",g0.tail.data,"t",[graph("fraction","До","gray",null,"5 4"),graph("fraction","После","teal",g1.tail.data)],{height:216,y:"Q / Q₀",x:"t, нс",max:2*Math.max(g0.tail.t10,g1.tail.t10)});
   $("saveTail").onclick=()=>downloadSheet([g0,g1].flatMap((v,i)=>v.tail.data.map(a=>({stage:i?"after":"before",...a}))),"off");
 }else if(!is)plot("channelQ",D.iv(r,timeIdx).transfer,"x",[graph("n0","До","gray",null,"5 4"),graph("n1","После")],{x:"UЗИ, В",y:"nₛ, см⁻²",height:225});
}

function outputs(p){
 return {...(p.pulse==="pair"&&p.frontModel==="kinetic"?{aFormal_um3:"a-Si, формально, мкм³",aResidual_um3:"a-Si после проверок, мкм³",zAformal_um:"Пик a-Si, формально, мкм",aSPE_um3:"Эпитаксия, мкм³",hotPeak_J_cm3:"Пик Uₑ, Дж/см³",probeR_formal:"R зонда, формально"}:{}),...(p.pulse==="pair"&&p.frontModel!=="off"?{reflected_pJ:"Отражено, пДж",reflectedB_pJ:"Отражено B, пДж",...(["heat","coupled","kinetic"].includes(p.frontModel)?{meltMax:"Макс. доля расплава",volume_um3:"Пик объёма жидкости, мкм³",hPeak_J_cm3:"Макс. энтальпия, Дж/см³",zH_um:"Пик энтальпии, мкм",tMelt_ps:"Начало плавления, пс",liquidAbs_nJ:"Поглощение в расплаве, нДж"}:{})}:{}),...(p.pulse==="pair"?{xNt_um:"Пик Nₜ от затвора, мкм",centroidNt_um:"Центр тяжести, мкм",zDoseA_um:"Глубина Uₐ, мкм",zDoseB_um:"Глубина Uᵦ, мкм",zCrossBA_um:"Глубина B ← A, мкм",BA_pJ:"B на плазме A, пДж",AB_pJ:"A на плазме B, пДж",absorbedA_pJ:"Поглощено A, пДж",absorbedB_pJ:"Поглощено B, пДж",mixedTPA_pJ:"Смешанное ТПП, пДж"}:{}),...(MosPhysics.enabled(p)?{dVT_mV:"ΔVₜ, мВ",SS1_mV:"SS, мВ/дек",Ioff1_mA:"Ioff, мА",Ion1_mA:"Ion, мА",primary_fC:"Первичный Q, фКл",bipolar_fC:"Биполярный Q, фКл",psi1_V:"Потенциал, В"}:{}),zNt_um:"Глубина Nₜ, мкм",widthNt_um:"Ширина Nₜ, мкм",NtMax_cm3:"Пик Nₜ, см⁻³",Nt_channel_cm3:"Nₜ канала, см⁻³",zU_um:"Глубина U, мкм",Um_J_cm3:"Пик U, Дж/см³",absorbed_nJ:"Поглощено, нДж",peak_W:"Мощность, Вт",nMax_cm3:"Пары, см⁻³",Tmax_K:"Температура, К",mu1_cm2_Vs:"μ канала, см²/(В·с)",VT1_V:"Порог, В",transient:"Импульс ΔI, "+current.unit,post:"Ток после, "+current.unit,delta_pct:"ΔI после, %",gm_post:"Крутизна, "+current.unit+"/В",...(p.type==="igbt"?{...(p.solver==="fv"?{delta_U_V:"ΔUКЭ, В",delta_Q_uCcm2:"ΔQ, мкКл/см²",Udrift1_V:"N⁻ после, В",Ufs1_V:"Буфер после, В",Jrec_Acm2:"Рекомбинация, А/см²",grad_max_Vcm:"Градиент, В/см"}:{}),VCE1_V:"UКЭ, В",Q1_uC_cm2:"Заряд, мкКл/см²",t10_1_ns:"Спад Q до 10 %, нс",tauEff1_ns:"Q / (ηJ), нс"}:{})};
}
function scanParams(p){
 return {...(p.pulse==="pair"&&p.frontModel==="kinetic"?{hotD:"Перенос Dᴇ, см²/с",hotV:"Масштаб vᴇ, мкм/пс",ep:"τₑₚ, пс",vCrit:"Скорость vс, м/с",phasePower:"Показатель m",speLength:"Длина роста, нм",probeTime:"Пик зонда, пс",probeSpan:"Длина окна, мкм"}:{}),...(p.pulse==="pair"?{delayB:"B − A, пс",focusDelta:"zA − zB, мкм",focus:"Фокус A, мкм",focusB:"Фокус B, мкм",energy:"Энергия A, нДж",energyB:"Энергия B, нДж",width:"FWHM A, пс",widthB:"FWHM B, пс",waist:"Радиус A, мкм",waistB:"Радиус B, мкм",...(p.pairLaw==="wang"?{gammaPair:"Распад γ, см³/с",ionShare:"Доля ионизации"}:{})}:{focus:"Фокус, мкм",energy:"Энергия, нДж",width:"Длительность, пс",waist:"Перетяжка, мкм",peakPower:"Пик P, Вт",avgPower:"Средняя P, мВт"}),na:"Апертура NA",lambda:"Длина волны, нм",offset:"Смещение, мкм",trans:"Пропускание",alpha:"α, см⁻¹",beta:"β, см/ГВт",
  ...(p.type==="igbt"&&p.solver==="fv"?{fsWidth:"Буфер, мкм",fsDoping:"Доноры FS, см⁻³",fsTau:"τ буфера, нс",srhRatio:"τₙ / τₚ",inj:"Инжекция η",jTest:"J, А/см²",extract:"S, м/с",ND:"Доноры базы, см⁻³",bulkMu:"μₙ базы, см²/(В·с)",bulkMup:"μₚ базы, см²/(В·с)"}:{}),
    ...(p.damage==="addedRate"?{layerStart:"Начало слоя x, мкм",layerThickness:"Толщина δ, мкм",layerRate:"Δ(1/τ), с⁻¹"}:{}),
    ...(p.damage==="manual"?{manualZ:"Слой x, мкм",manualN:"Добавка, см⁻³"}:{}),
  ...(p.pulse==="satellite"?{satContrast:"Контраст C",satWidth:"Ширина спутника, пс",satDelay:"Задержка, пс"}:{}),
  ...(MosPhysics.enabled(p)?{L:"Длина, мкм",W:"Ширина, мкм",NA:"Акцепторы, см⁻³",vsb:"VSB, В",dit0:"Dᵢₜ, см⁻² эВ⁻¹",deltaDit:"ΔDᵢₜ, см⁻² эВ⁻¹",deltaOx:"ΔNₒₓ, см⁻²",oxidePos:"Центр заряда",fieldScale:"E₀, МВ/см",collectionTime:"Время сбора, пс",...(p.stack==="soi"?{film:"Плёнка, нм",box:"BOX, нм",backBias:"Задний затвор, В",...(p.bodyMode==="floating"?{bodyTime:"Время тела, пс",bodyGain:"Усиление"}:{})}:{})}:{}),
  ...(p.damage==="yield"?{stableYield:"Доля Y"}:{}),
  ...(["thermal","dose","yield"].includes(p.damage)?{pulses:"Импульсов"}:{}),...(p.damage==="dose"?{Us:"Масштаб Uₛ, Дж/см³"}:{}),
  tau:"Время жизни, нс",mu:"Подвижность, см²/(В·с)",vg:"Затвор, В",charge:"Заряд / q",sigma:"Сечение, см²",...(["gan","gaas"].includes(p.type)?{barrier:"Толщина, нм",ns:"Плотность 2DEG, см⁻²"}:{tox:"Оксид, нм"})};
}
const wrap=(t,el)=>'<label>'+t+el+'</label>';
const boxNum=(id,t,val)=>wrap(t,'<input id="'+id+'" inputmode="decimal" value="'+val+'">');
const readN=id=>parseNum($(id).value);
function tableRows(a,cols,apply=false){
 return '<div class="scroll"><table><thead><tr>'+Object.values(cols).map(k=>'<th>'+k+'</th>').join("")+(apply?'<th></th>':'')+'</tr></thead><tbody>'+a.map((v,i)=>'<tr>'+Object.keys(cols).map(k=>'<td>'+(k==="status"?badge(["В норме","Условия","Проверить","Вне модели"][v[k]],["","","caution","alert"][v[k]]):valueText(v[k]))+'</td>').join("")+(apply?'<td><button class="link" data-apply="'+i+'">Открыть</button></td>':'')+'</tr>').join("")+'</tbody></table></div>';
}
function matrixView(scan,keys){
 const vals=scan.rows.map(v=>v[view.y]).filter(Number.isFinite),min=Math.min(...vals),max=Math.max(...vals);
 const xa=scan.entries.filter(v=>v.second===scan.entries[0].second).map(v=>v.value),yb=scan.entries.filter(v=>v.value===xa[0]).map(v=>v.second);
 const cell=(v,i)=>{
   const y=v[view.y],outside=v.status===3;
   const level=Number.isFinite(y)?(max>min?(y-min)/(max-min):.5):null;
   const rgb=outside?"#ffd7ce":level===null?"#f1f3f5":"rgb("+tone(.11+.74*level)+")";
   return '<td style="padding:2px"><button data-apply="'+i+'" style="width:100%;border:0;background:'+rgb+';color:'+(!outside&&level!==null&&level<.40?"white":"#132f46")+'" title="x = '+fmt(v.value)+', y = '+fmt(v.second)+' · '+v.flags+'">'+fmt(y,4)+(outside?" ×":v.status===2?" *":"")+'</button></td>';
 };
 return tag("Строки · "+keys[scan.second]+" &nbsp; / &nbsp; Столбцы · "+keys[scan.key])+
 '<div class="scroll"><table><thead><tr><th>y \\ x</th>'+xa.map(v=>'<th>'+fmt(v,4)+'</th>').join("")+'</tr></thead><tbody>'+
 yb.map((y,i)=>'<tr><th>'+fmt(y,4)+'</th>'+xa.map((x,j)=>cell(scan.rows[i*xa.length+j],i*xa.length+j)).join("")+'</tr>').join("")+
 '</tbody></table></div>'+note("Щелчок по ячейке открывает расчёт. Звёздочка означает предупреждение, крест — выход за границы модели. Цвет нормирован по диапазону этой таблицы.");
}
function windowScore(r){
 if(!r.motion||scan.second||scan.key!=="delayB")return "";
 const marks=[-4,-2],rows=scan.rows;
 if(rows.length!==11||rows.some((v,i)=>Math.abs(v.delayB_ps-2*i+10)>1e-8))return note("Для проверки рис. 3e задайте 11 точек от −10 до +10 пс.");
 const aligned=rows.map(v=>({...v,delayB_ps:Math.round(v.delayB_ps)}));
 const test=Kinetics.compare(aligned,marks),d=test||Kinetics.compare(aligned,marks,"aFormal_um3");
 if(!d)return "";
 const result=d.extinct?"Расчёт даёт полное подавление.":d.separated?"Объёмы разделяются порогом. Исчезновение не доказано.":"Единого разделяющего порога нет.";
 const info=test?"Доступны все 11 оценок.":"Часть точек исключена. Приведено только формальное сравнение без прогностической силы.";
 return card("Wang · проверка по рис. 3e",'<div id="windowScore" class="notice info">'+info+' '+result+'</div>'+
 note("Сравнение по объёму a-Si для текущих настроек. При B − A = −4 и −2 пс максимум равен "+fmt(d.maxIn,5)+" мкм³. Минимум в остальных точках равен "+fmt(d.minOut,5)+" мкм³. Для строгого разделения отношение должно быть меньше единицы."),badge("Отношение "+fmt(d.ratio,5),"subtle"));
}
function seriesPanel(r){
 const {p,b}=r,Y=outputs(p),keys=scanParams(p);
 ivMetrics(r);
 const k=view.seriesKey,[a,bound]=L.limits[k]||[-1500,1500],v=({focusDelta:p.focus-p.focusB,energy:r.pair?p.energy:b.energy*1e9,peakPower:b.peak,avgPower:b.avg*1e3,waist:b.waist*1e6,na:b.na,alpha:b.alpha/100,beta:b.beta*1e11})[k]??p[k];
 const init=({focusB:[0,p.depth],focusDelta:[-5,7],delayB:[-40,40],widthB:[.19,10000],layerStart:[p.driftStart,Math.floor((p.depth-p.layerThickness)*1e5)/1e5],focus:[0,p.depth],manualZ:[0,p.depth],width:[.2,10000],pulses:[1,20],lambda:[355,1550],charge:[-1,1],vg:[p.vgMin,p.vgMax],offset:[0,2*b.waist*1e6],trans:[0,1]})[k]||[Math.max(a,v*.5),Math.min(bound,v>0?v*1.5:1)];
 const [start,end,n,log,ql]=view.settings||[+init[0].toPrecision(6),+init[1].toPrecision(6),9,["width","widthB"].includes(k),p.quality];
 const second=view.second||"";
 const kv=second&&({focusDelta:p.focus-p.focusB,energy:r.pair?p.energy:b.energy*1e9,peakPower:b.peak,avgPower:b.avg*1e3,waist:b.waist*1e6,na:b.na,alpha:b.alpha/100,beta:b.beta*1e11})[second]||p[second]||1;
 const bb=second?(L.limits[second]||[-1500,1500]):[0,1];
 const b0=second==="focusDelta"?[-5,7]:second==="delayB"?[-40,40]:second==="focusB"?[0,p.depth]:second==="widthB"?[.19,10000]:second==="layerStart"?[p.driftStart,p.depth-p.layerThickness]:second==="focus"||second==="manualZ"?[0,p.depth]:second==="width"?[.2,10000]:second==="pulses"?[1,10]:second==="charge"?[-1,1]:kv<0?[kv*1.5,kv*.5]:[Math.max(bb[0],kv*.5),Math.min(bb[1],kv*1.5)];
 const [bfrom,bto,bn,blog]=view.bSettings||[+b0[0].toPrecision(6),+b0[1].toPrecision(6),5,second==="width"];
 const extraAxis='<div class="operation">'+wrap("Вторая ось",ctl("second",{"":"Без второй оси",...keys},second))+
 (second?boxNum("bfrom","От",bfrom)+boxNum("bto","До",bto)+boxNum("bn","Точек",bn)+wrap("Шкала",ctl("bscale",{lin:"Линейная",log:"Логарифм"},blog?"log":"lin")):"")+'</div>';
 const controls=card("План эксперимента",'<div class="operation">'+wrap("Параметр",ctl("skey",keys,k))+boxNum("sfrom","От",start)+boxNum("sto","До",end)+boxNum("steps","Точек",n)+wrap("Шкала",ctl("spacing",{lin:"Линейная",log:"Логарифм"},log?"log":"lin"))+wrap("Сетка",ctl("level",choices.quality,ql))+'<button data-job class="primary" id="startSeries">'+icon("play")+'Серия</button></div>'+
  extraAxis+note("Основой служит последний рассчитанный набор. Перед серией примените изменения слева. Для ширины сохраняется выбранный способ задания энергии. При изменении мощности или перетяжки способ ввода переключается автоматически."),badge("1D до 61 · 2D до 144 точек","subtle"));
 let extra="";
 if(scan){
  const best=X.best(scan.rows,view.goal,view.minN);
  const title=keys[scan.key];
  extra=windowScore(r)+(scan.second?card("Карта параметров",matrixView(scan,keys),ctl("sy",Y,view.y)):chart("splot","Зависимость от параметра",ctl("sy",Y,view.y),"По горизонтали — "+title.toLowerCase()+". Красные точки выходят за пределы модели. Строки с отсутствующим результатом обозначены прочерком."))+
   (p.damage==="addedRate"?"":card("Поиск по глубине Nₜ",'<div class="operation">'+boxNum("goal","Цель z, мкм",view.goal)+boxNum("minN","Минимум Nₜ, см⁻³",view.minN)+btn("findZ","Найти")+'</div>'+
    (best?'<div class="notice info">Ближайшая точка в серии при '+title+' = '+fmt(best.value,5)+(scan.second?" и "+keys[scan.second]+" = "+fmt(best.second,5):"")+'. Пик на глубине '+fmt(best.zNt_um,5)+' мкм, ширина '+fmt(best.widthNt_um,4)+' мкм, Nₜ = '+fmt(best.NtMax_cm3)+' см⁻³. '+(best.status===2?"Проверьте предупреждения. ":"")+'<button class="link" data-apply="'+scan.rows.indexOf(best)+'">Открыть</button></div>':note("Нет подходящей точки. Для поиска включите образование центров, задайте критерии и пересчитайте серию."))+
    note("Выбирается ближайший максимум из уже рассчитанных вариантов. Исключаются выходы за границы модели. Ширину, нагрев и предупреждения проверяйте отдельно. Это сравнение сценариев, без гарантии получения дефектов.")))+
   card("Численные результаты",tableRows(scan.rows,{value:title,...(scan.second?{second:keys[scan.second]}:{}),[view.y]:Y[view.y],...(p.damage==="addedRate"?{VCE1_V:"UКЭ, В",delta_U_V:"ΔU, В",Q1_uC_cm2:"Q, мкКл/см²",t10_1_ns:"t₁₀, нс",layer_rate_s:"Δr, с⁻¹"}:{zNt_um:"zₘ, мкм",widthNt_um:"Ширина, мкм",Tmax_K:"T, К",mu1_cm2_Vs:"μ канала",delta_pct:"ΔI, %"}),status:"Режим"},true),badge(scan.rows.length+" точек"));
 }else extra=card("Как поставить опыт",note("1. В примере IGBT перемещайте фокус внутри базы при фиксированной энергии. Положение максимума сверяйте с шириной области и пиковым нагревом.")+note("2. Переключите ось результата на UКЭ или спад заряда. Для МОП удобны сдвиг порога и подвижность.")+note("3. Для заданного слоя меняйте его координату x независимо от оптики. Это отделяет чувствительность прибора к дефектам от предположений об их создании."));
 panel(controls+extra);
 const secondSetup=()=>second?[readN("bfrom"),readN("bto"),readN("bn"),$("bscale").value==="log",+$("level").value]:null;
 $("skey").onchange=e=>{view.seriesKey=e.target.value;view.settings=null;view.bSettings=secondSetup();draw()};
 $("second").onchange=e=>{view.second=e.target.value;view.settings=settings();view.bSettings=null;draw()};
 const settings=()=>[readN("sfrom"),readN("sto"),readN("steps"),$("spacing").value==="log",+$("level").value];
 $("startSeries").onclick=()=>{
  try{
   if(dirty)throw Error("Сначала примените изменения кнопкой «Рассчитать».");
   const s=settings(),s2=secondSetup(),entries=s2?X.matrixPlan(p,k,s,second,s2):X.plan(p,k,...s);view.settings=s;view.bSettings=s2;
   runJob({kind:"series",entries},result=>{scan={key:k,second,entries,rows:result.map(v=>({axisX:k,...(second?{axisY:second}:{}),...v})),log:s[3]};draw();notify("Серия готова · "+result.length+" точек")});
  }catch(e){fail(e)}
 };
 if(!scan)return;
 $("sy").onchange=e=>{view.y=e.target.value;view.settings=settings();draw()};
 if($("findZ"))$("findZ").onclick=()=>{
  try{const a=readN("goal"),m=readN("minN");X.best(scan.rows,a,m);view.goal=a;view.minN=m;view.settings=settings();draw()}catch(e){fail(e)}
 };
 document.querySelectorAll("[data-apply]").forEach(v=>v.onclick=()=>{if(p.damage==="addedRate"){labMode="profile";tab="lab"}else tab="map";openParams({...scan.entries[+v.dataset.apply].p},"",true)});
 if(scan.second)return;
 const arr=scan.rows.map(v=>({...v,h:scan.log?Math.log10(v.value):v.value,red:v.status===3?v[view.y]:null,pt:v[view.y]}));
 if(!arr.some(v=>Number.isFinite(v.pt)))$("splot").innerHTML=note("В этой серии нет значений. Выберите другую величину.");
 else plot("splot",arr,"h",[graph(view.y,"Расчёт"),{...graph("pt","Узлы","blue"),dots:true},{...graph("red","Вне модели","red"),dots:true}],{x:(scan.log?"lg · ":"")+keys[scan.key],y:Y[view.y],tight:true,height:252});
}
function testPanel(r){
 const {p,check:c,g,dev:d}=r;
 metrics([["check","Свет · невязка",c.optical],["check","Энергия · невязка",c.thermal],["check","Пары · невязка",c.carriers],["grid","Ячеек",g.k]]);
 const a=mc,weak=X.weakTPA(r);
 panel(twin(card("Проверка применимости",'<div class="compact">'+issues(r)+'</div>'),card("Дискретизация",rows([["Радиус × глубина",g.nr+" × "+g.nz],["Минимум Δz",Math.min(...g.dz)*1e9,"нм"],["Радиус области",g.rmax*1e6,"мкм"],["Шагов времени",r.signal.length-1],["Поглощено",r.absorbed*1e9,"нДж"],["Рекомбинировало",r.lossN,"пар"],...(r.mos?[["Баланс фотосбора",c.terminal],["Невязка Гаусса",Math.max(r.mos.pre.worst,r.mos.post.worst),"Кл/м²"]]:[]),...(p.type==="igbt"?[["Невязка базы",d.final.bulk.check],["Невязка выключения",r.electrical.post.tail.err]]:[])])+note("Малые невязки показывают сохранение интегральных величин. Проверку распределений проводите при сгущении сетки.")))+
  card("Сходимость по сетке",note("Три уровня последовательно повышают разрешение по радиусу, глубине, оптическим кольцам и времени. Сравните интересующую величину на двух последних уровнях.")+
   (gridTest?tableRows(gridTest,{quality:"Уровень",absorbed_nJ:"E, нДж",Tmax_K:"T, К",nMax_cm3:"n, см⁻³",zNt_um:"zₘ, мкм",widthNt_um:"FWHM",transient:"ΔI, "+r.unit,...(p.type==="igbt"?{VCE1_V:"UКЭ, В",t10_1_ns:"t₁₀, нс"}:{mu1_cm2_Vs:"μ",VT1_V:"Vₜ, В"})}):""),'<button data-job id="gridTest">Три сетки</button>')+
  (weak?card("Аналитический предел · два фотона",rows([["Эффективный путь в Si",weak.effective_um,"мкм"],["Без истощения",weak.pairs,"пар",6],["Численное решение",r.generated,"пар",6],["Отклонение",100*weak.relative,"%"]])+note("Формула Б4 отчёта. Для КНИ исключён BOX. При сильном возбуждении и паразитных потерях отклонение включает физическое различие моделей.")):"")+
  (r.pair?card("Баланс двух пучков",rows([["Невязка A",c.armA],["Невязка B",c.armB],["Разбиение дозы",c.budgetAB]])+note("Раздельные контрольные опыты доступны в «Пучок → Глубина и ВАХ». Пакеты одного пучка не учитывают изменение плазмы второй компонентой.")):p.propagation==="wave"?card("Монте-Карло · траектории энергии",note("Проверка по независимым траекториям применима к заданному пучку. В волновом режиме проверяйте аналитический предел, баланс и сходимость по сеткам.")):
  card("Монте-Карло · траектории энергии",note("Независимая выборка пути пакета в заданном пучке. Для сравнения обратная связь свободных носителей отключена в обоих решениях. При малом числе событий оценка ошибки ненадёжна.")+
   '<div class="operation">'+boxNum("count","Число историй",a?.count||50000)+boxNum("seed","Начальное число",a?.seed??421)+'<button class="primary" data-job id="mcTest">Проверить</button></div>'+
   (a?twin('<div id="mcPlot" class="plot"></div>','<div>'+rows([["Поглощено · сетка",a.reference,"нДж",6],["Поглощено · МК",a.energy,"нДж",6],["Станд. ошибка",a.stderr,"нДж"],["Поглощений",a.hit],["Вышло",a.pass],["Средняя глубина",a.meanDepth,"мкм"],["Пар · МК",a.pairs]])+(a.caution?note("Менее 30 событий одного типа. Сравните несколько выборок."):"")+'</div>',"split"):""),a?btn("mcCSV","CSV Монте-Карло"):""))+
  card("Паспорт расчёта",note("Выгрузите одну строку со значениями оптики, параметрами прибора, пиками, невязками и кодами предупреждений. Для повторного запуска отдельно сохраните JSON входных данных."),btn("summary","Сводка CSV")));
 $("gridTest").onclick=()=>runJob({kind:"grid",entries:X.plan(p,"quality",1,3,3)},result=>{gridTest=result;draw()});
 if($("mcTest"))$("mcTest").onclick=()=>runJob({kind:"mc",p,count:readN("count"),seed:readN("seed")},result=>{mc=result;draw()});
 $("summary").onclick=()=>downloadSheet([X.summary(r)],"summary");
 if(a){
   $("mcCSV").onclick=()=>downloadSheet(a.bins,"photons");
   plot("mcPlot",a.bins,"z",[graph("grid","Сетка"),{...graph("mc","Монте-Карло","orange"),dots:true}],{x:"z, мкм",y:"Энергия слоя, нДж"});
 }
}

