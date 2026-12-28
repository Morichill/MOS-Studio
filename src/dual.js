"use strict";
let pairMode="pulses",pairRelative=false,pairCurve="transfer";
function pairAxis(r){
 const {g,p,pair:d}=r;
 return Array.from(g.z,(z,i)=>{
   const j=i*g.nr;
   return {z_um:z*1e6,x_um:g.x[i]*1e6,UA_Jcm3:d.energyA[j],UB_Jcm3:d.energyB[j],
    U_Jcm3:r.field.absorbed[j],BA_Jcm3:d.fromA[j],AB_Jcm3:d.fromB[j],Nt_cm3:r.field.Nt[j],gate_cm3:r.depth[i],
    ...(r.controls?{onlyA_cm3:r.controls[0].profile[i].Nt,onlyB_cm3:r.controls[1].profile[i].Nt}:{}),
    focusA_um:p.focus,focusB_um:p.focusB,delayB_ps:p.delayB};
 });
}
function dualPanel(r){
 const {p,b,pair:d,electrical:e}=r,s=X.summary(r),{A,B}=b.pair;
 const labels={pulses:"Импульсы",effect:"Глубина и ВАХ",balance:"Баланс",evidence:"Wang 2025"};
 const bar='<div class="labbar"><div class="seg">'+Object.entries(labels).map(([k,t])=>'<button class="'+(k===pairMode?"active":"")+'" data-dual="'+k+'">'+t+'</button>').join("")+'</div>'+btn("goPairSeries","Серия по задержке")+btn("goPairMap","Карта","primary")+'</div>';
 const make=body=>{
    panel(bar+body);
    document.querySelectorAll("[data-dual]").forEach(b=>b.onclick=()=>{pairMode=b.dataset.dual;draw();$("main").scrollTop=0});
    $("goPairSeries").onclick=()=>{view.seriesKey="delayB";view.settings=null;view.bSettings=null;view.second="";scan=null;view.y=p.damage==="off"?"BA_pJ":"zNt_um";tab="series";draw();$("main").scrollTop=0};
    $("goPairMap").onclick=()=>{view.map=r.peaks.Nt.peak?"Nt":"doseB";view.r=r.peaks[view.map].r||0;view.z=r.peaks[view.map].z??p.probeZ;tab="map";draw();$("main").scrollTop=0};
 };
 const mk=(a,b,c,d)=>metrics([["wave",...a],["layers",...b],["curve",...c],["chip",...d]]);
 const marker=badge("Δz = "+fmt(p.focus-p.focusB,5)+" мкм","subtle");
 const axis=pairAxis(r),summaryLink=btn("pairSave","Сводка CSV");
 const condition=r.status===3?'<div class="statusLine alert">За границей модели. Результаты годятся только для диагностики расчёта.</div>':"";
 const weak=!["dose","thermal","yield"].includes(p.damage)?note("Профиль новых центров не зависит от пучков. Для оценки сдвига включите в «Дефектах» зависимость от энергии, активацию или выход на пару."):"";
 const noteLaw=note("Одна экспозиция — пара A + B. Число пар импульсов для остаточного профиля задаётся слева в «Дефектах». Между парами учитывается только сохранение центров.");
 if(pairMode==="pulses"){
   mk(["Задержка B − A",duration(p.delayB)],["Сдвиг zA − zB",p.focus-p.focusB,"мкм"],["Энергия пары",p.energy+p.energyB,"нДж"],["Поглощение B ← A",s.BA_pJ,"пДж"]);
   const time=r.signal.filter(t=>t.t<=b.pair.right+1e-10).map(({t})=>{
     const v=PulsePair.at(p,t);
     return {t_ps:t,A_W:v.a,B_W:v.b,sum_W:v.total,A_relative:v.a/(A.peak||1),B_relative:v.b/(B.peak||1)};
   });
   view.beam=time;
   const options=['<div class="dualKey"><span>A</span><strong>'+duration(p.width)+'</strong><span>B</span><strong>'+duration(p.widthB)+'</strong></div>'];
   make(twin(chart("pairTime","Мощность на входе",btn("pairNorm",pairRelative?"Ватты":"Нормировать","link"),"Нуль времени — центр A. Длительности заданы по полувысоте интенсивности."),
     chart("pairU","Вклад в поглощение",marker,"Плотность энергии на оси в совместном опыте. Откройте «Глубина и ВАХ» для сравнения с одиночными импульсами."))+
    twin(card("Параметры пучков",tableRows([A,B].map((v,i)=>({beam:i?"B":"A",E:i?p.energyB:p.energy,w:i?p.widthB:p.width,z:i?p.focusB:p.focus,waist:v.waist*1e6,zr:v.zr*1e6,P:v.peak})),
     {beam:"Канал",E:"нДж",w:"пс",z:"z, мкм",waist:"w₀, мкм",zr:"zR, мкм",P:"Вт"})+note("Оба фокуса отсчитываются от освещённой поверхности. Установите энергию одного канала в ноль для одиночного воздействия.")+noteLaw,options[0]),
    card("Изменения МОП",rows([["Пик Nₜ от входа",s.zNt_um,"мкм"],["Пик Nₜ от затвора",s.xNt_um,"мкм"],["Ток до → после",both(e.before,e.after,"мА")],["Сдвиг порога",s.dVT_mV??r.dev.shift*1e3,"мВ"],["Подвижность",both(e.pre.mu,e.post.mu,"см²/(В·с)")]])+weak+condition,summaryLink)));
   $("pairNorm").onclick=()=>{pairRelative=!pairRelative;draw()};
   plot("pairTime",time,"t_ps",[graph(pairRelative?"A_relative":"A_W","A"),graph(pairRelative?"B_relative":"B_W","B","orange"),...(pairRelative?[]:[graph("sum_W","Сумма","gray",null,"5 3")])],{x:"t, пс",y:pairRelative?"P / Pₘ":"P, Вт",height:220});
   plot("pairU",axis,"z_um",[graph("UA_Jcm3","От A"),graph("UB_Jcm3","От B","orange"),graph("U_Jcm3","Всего","violet",null,"5 3")],{x:"z, мкм",y:"U, Дж/см³",height:220});
 }else if(pairMode==="effect"){
   mk(["Пик от входа",s.zNt_um,"мкм"],["От затвора",s.xNt_um,"мкм"],["Сдвиг порога",r.dev.shift*1000,"мВ"],["Ток после",s.delta_pct,"%"]);
   const comparison=r.controls||[],cases=[...comparison,r.pairResult??=X.pairCase(r)];
   view.beam=axis;
   const sample=cases.map(c=>({...c.summary,dV:1e3*(c.summary.VT1_V-c.summary.VT0_V),I:1e3*c.summary.post}));
   const controls=comparison.length?btn("csvAllPair","Опыты CSV"):'<button data-job class="primary" id="pairRun">Сравнить с A и B отдельно</button>';
   make(condition+weak+twin(chart("pairN","Добавочные центры на оси",badge(choices.damage[p.damage]),"z от стороны ввода света. В таблице приведён максимум по всей карте. При кольцевом профиле он возможен вне оси."),
    chart("pairIV","Стационарные ВАХ",ctl("pairSelect",{transfer:"Передаточная",out:"Выходная",delta:"ΔI по затвору"},pairCurve),"Изменения после остывания. Импульсный ток и временной срез доступны на вкладке «ВАХ»."))+
    card("Влияние каждой компоненты",tableRows(sample,{label:"Опыт",zNt_um:"z, мкм",xNt_um:"x, мкм",widthNt_um:"FWHM",Nt_channel_cm3:"N* в канале",dV:"ΔVₜ, мВ",mu1_cm2_Vs:"μ",I:"I, мкА",delta_pct:"ΔI, %",status:"Статус"})+
     note("В контрольных опытах обнуляется одна энергия, сетки и частота повторения сохраняются. N* — концентрация с весом инверсионного заряда, см⁻³. Вверху CSV выгружает профиль по глубине.")+
     '<div class="yactions">'+btn("csvPairIV","Кривые ВАХ · CSV")+btn("jumpIv","Временной срез ВАХ","link")+'</div>',controls));
   if($("pairRun"))$("pairRun").onclick=()=>{
     if(dirty)return notify("Сначала примените изменения слева.");
     runJob({kind:"pairControls",p},result=>{r.controls=result;draw()});
   };
   if($("csvAllPair"))$("csvAllPair").onclick=()=>downloadSheet(sample,"pair-comparison");
   $("pairSelect").onchange=v=>{pairCurve=v.target.value;draw()};
   $("jumpIv").onclick=()=>{tab="iv";draw();$("main").scrollTop=0};
   $("csvPairIV").onclick=()=>downloadSheet(cases.flatMap(c=>c.out.map((v,j)=>({case:c.summary.label,status:c.summary.status,Vds_V:v.x,outputBefore_mA:v.before,outputAfter_mA:v.after,Vgs_V:c.transfer[j].x,transferBefore_mA:c.transfer[j].before,transferAfter_mA:c.transfer[j].after}))),"pair-iv");
   const key=pairCurve==="out"?"out":"transfer",change=pairCurve==="delta",curves=cases.at(-1)[key];
   plot("pairN",axis,"z_um",[graph("Nt_cm3","A+B"),graph("gate_cm3","Под затвором","violet",null,"4 3"),...(comparison.length?[graph("onlyA_cm3","A","blue"),graph("onlyB_cm3","B","orange")]:[])],{x:"z, мкм",y:"ΔNₜ, см⁻³",height:230});
   plot("pairIV",curves,"x",[...(!change?[graph("before","До","gray",null,"4 4")]:[]),graph(change?"delta":"after","A+B"),
     ...comparison.map((c,i)=>graph(change?"delta":"after",i?"B":"A",i?"orange":"blue",c[key],"4 3"))],{x:key==="out"?"VDS, В":"VGS, В",y:change?"ΔI, мА":"I, мА",height:230});
 }else if(pairMode==="balance"){
   mk(["Вошло",(d.A.entered+d.B.entered)*1e9,"нДж"],["Свободные носители",s.plasmaAbs_pJ,"пДж"],["Смешанное ТПП",s.mixedTPA_pJ,"пДж"],["Невязка",r.check.budgetAB]);
   view.beam=axis;
   make(twin(chart("pairHeat","Перекрёстное поглощение",marker,"B ← A означает, что энергию отдаёт B носителям, отнесённым к A. Оценка по происхождению пар включена в полную дозу."),
     chart("pairCloud","Носители в объёме",badge(choices.pairLaw[p.pairLaw]),"Численность после переноса и рекомбинации. Во время перекрытия источник разделён в отношении локальных интенсивностей."))+
    twin(card("Разделение энергии",tableRows([d.A,d.B].map((v,i)=>({arm:i?"B":"A",in:v.entered*1e12,loss:v.absorbed*1e12,out:v.transmitted*1e12,err:v.error})),{arm:"",in:"Вход, пДж",loss:"Погл., пДж",out:"Выход, пДж",err:"Невязка"})+note("Вход в Si после пропускания и отражения. Смешанный вклад ТПП включён в поглощение обоих каналов. Двойного суммирования нет."),summaryLink),
    card("След первого пучка",rows([["B ← A",s.BA_pJ,"пДж"],["A ← B",s.AB_pJ,"пДж"],["Глубина пика B ← A",s.zCrossBA_um,"мкм"],["Пар от вторичной ионизации",s.secondary_pairs],["Шаг нелинейной фазы",r.phase.wave?.maxPhaseStep??null,"рад"]])+note("Длительности и задержка относятся к интенсивностям. Фазовая интерференция не учитывается."))));
   plot("pairHeat",axis,"z_um",[graph("BA_Jcm3","B ← A","orange"),graph("AB_Jcm3","A ← B","blue")],{x:"z, мкм",y:"U, Дж/см³",height:220});
   plot("pairCloud",r.signal,"t",[graph("pairsA","От A"),graph("pairsB","От B","orange")],{x:"t, пс",y:"Пар",max:b.pair.right+Math.max(p.width,p.widthB),height:220});
 }else{
   const pts=SiData.focusSeries;
   $("conditions").textContent="Данные статьи · рис. 3b и приложение S4 · отдельно от рассчитанных величин";
   mk(["Волна",1550,"нм"],["NA",.85],["Минимум ≈",67,"нДж"],["При сдвиге ≈",5,"мкм"]);
   view.beam=pts;
   make(twin(chart("focusEvidence","Порог пишущего импульса",badge("Рис. 3b ≈"),"Координаты маркеров считаны с графика. В тексте приведено 220 нДж при совмещении. По первому маркеру получается около 202 нДж."),
    card("Два способа сравнения",note("Ось Δz = zA − zB совпадает с рис. 3b для A = фс. В программе Δt = tB − tA. На рис. 3e время отложено с обратным знаком. Область подавления записи при Δt около 0…4 пс требует отдельной проверки.")+
     note("Демонстрация с малой энергией показывает изменение ВАХ. Пара на масштабе статьи служит для проверки границ. Оба примера заменяют текущие параметры.")+
     '<div class="yactions">'+btn("labDemo","МОП · 55 + 380 пДж","primary")+btn("labStrong","140 + 400 нДж")+'</div>'+
     note(pubLink("https://doi.org/10.1038/s41467-025-61983-9","Wang и др., 2025")+" · "+pubLink("https://pmc-oa-opendata.s3.amazonaws.com/PMC12284106.1/41467_2025_61983_MOESM1_ESM.pdf#page=9","Приложение S4"))))+
    card("Распад плазмы между импульсами",rows([["По формуле (4-2)","n(t) = n₀ / (1 + γ n₀ t)"],["Эффективный γ",1.7e-9,"см³/с"],["При n₀ = 3·10¹⁸ см⁻³ через 20 пс",3e18/1.102,"см⁻³"]])+note("Квадратичная кинетика по данным теневой съёмки. Сравнение без диффузии и дальнейшей генерации. Измеренные пороги структурной модификации не используются для вычисления Nₜ.")));
   plot("focusEvidence",pts,"shift_um",[labDot("threshold_nJ","Оценка по маркерам","teal")],{x:"zA − zB, мкм",y:"E пишущего, нДж",height:222});
   const load=name=>{side="laser";pairMode="pulses";openParams(L.preset(name),name)};
   $("labDemo").onclick=()=>load("mosPair");$("labStrong").onclick=()=>load("wangPair");
 }
 if($("pairSave"))$("pairSave").onclick=()=>downloadSheet([s],"pair-summary");
}
