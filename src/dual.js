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
 const labels={pulses:"Импульсы",effect:"Глубина и ВАХ",balance:"Баланс",front:"Фронт и фазы",...(r.motion?{motion:"Аморфизация",...(r.pair.causal?{}:{probe:"Зонд E±"})}:{}),split:"Подавление",evidence:"Wang 2025"};
 if(!labels[pairMode])pairMode="pulses";
 const bar='<div class="labbar"><div class="seg">'+Object.entries(labels).map(([k,t])=>'<button class="'+(k===pairMode?"active":"")+'" data-dual="'+k+'">'+t+'</button>').join("")+'</div>'+btn("goPairSeries","Серия по задержке")+btn("goPairMap","Карта","primary")+'</div>';
 const make=body=>{
    panel(bar+body);
    document.querySelectorAll("[data-dual]").forEach(b=>b.onclick=()=>{pairMode=b.dataset.dual;draw();$("main").scrollTop=0});
    $("goPairSeries").onclick=()=>{view.seriesKey="delayB";view.settings=r.motion?[-10,10,11,false,p.quality]:null;view.bSettings=null;view.second="";scan=null;view.y=r.motion?"aFormal_um3":r.fusion?"volume_um3":p.damage==="off"?"BA_pJ":"zNt_um";tab="series";draw();$("main").scrollTop=0};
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
 }else if(pairMode==="motion"){
   const m=r.motion,end=r.signal.at(-1),q=r.peaks.amorphous;
   mk(["a-Si · после проверок",s.aResidual_um3,"мкм³"],["Пик расплава",s.volume_um3,"мкм³"],["Пик Uₑ",s.hotPeak_J_cm3,"Дж/см³"],["Глубина пика a-Si",q.z,"мкм"]);
   const time=r.signal.map(v=>({t_ps:v.t,liquid_um3:v.volume_um3,aFormal_um3:v.amorphous_um3,unknown_um3:v.unresolved_um3,hot_nJ:v.hot,Tmax_K:v.Tmax,overLimit:+(s.tLimit_ps!=null&&v.t>=s.tLimit_ps)}));
   const center=X.axial(r,0).map(v=>({z_um:v.z,a:v.amorphous,f:v.liquid,c:v.crystal,u:v.undecided,ever:v.melt,hot_J_cm3:v.hotPeak,Q_J_cm3:v.fluxHeat}));
   view.beam=time;
   const caveat=s.aResidual_um3==null?'<div class="statusLine alert">Остаточный объём не определён. Кривые и баланс фаз ниже формальны. '+(s.tLimit_ps!=null?'Предел свойств превышен при '+fmt(s.tLimit_ps,4)+' пс.':r.status===3?'Проверьте предупреждения расчёта.':'Проверьте остаток жидкости и неизвестную долю.')+'</div>':"";
   make(caveat+twin(chart("phaseLife","Плавление и закалка",btn("saveLife","Ход · CSV"),"Объём a-Si в конце окна зависит от скорости фронта и последующего роста кристалла."),
     chart("phaseDepth","Фазы на оси",btn("saveDepth","Ось · CSV"),"В каждой ячейке сопоставлены максимальная доля жидкости и доля a-Si в конце наблюдения."))+
     twin(card("Баланс a-Si",rows([["Образовалось",m.formed,"мкм³"],["Повторно расплавлено",m.remelt,"мкм³"],["Эпитаксиальный рост",m.annealed,"мкм³"],["Итог формулы",s.aFormal_um3,"мкм³"],["Без классификации",end.unresolved_um3,"мкм³"],["Невязка",m.phaseError]]),summaryLink),
       card("Границы интерпретации",rows([["Переход vс",p.vCrit,"м/с"],["Перенос энергии",p.hotD,"см²/с"],["Время обмена",p.ep,"пс"]])+note("Один цикл. Доля a-Si не задаёт видимость записи, плотность ловушек и сдвиг порога МОП. Оптические пороги вкладки «Подавление» здесь не используются.")+'<div class="yactions">'+btn("freezeExample","Цикл Si")+btn("wangExample","Опыт Wang")+'</div>',btn("amap","Карта a-Si"))));
   plot("phaseLife",time,"t_ps",[graph("liquid_um3","Жидкость","orange"),graph("aFormal_um3","a-Si")],{x:"t, пс",y:"мкм³",height:235});
   const z=q.z??p.focus;
   plot("phaseDepth",center,"z_um",[graph("ever","Было жидким","orange"),graph("a","a-Si")],{x:"z, мкм",y:"Доля",height:235,min:Math.max(0,z-5),max:Math.min(p.depth,z+5)});
   $("saveLife").onclick=()=>downloadSheet(time,"kinetic-time");
   $("saveDepth").onclick=()=>downloadSheet(center,"kinetic-depth");
   $("amap").onclick=()=>{view.map="amorphous";view.r=q.r??0;view.z=z;tab="map";draw();$("main").scrollTop=0};
   $("freezeExample").onclick=()=>{side="laser";openParams(L.preset("fastFreeze"),"fastFreeze")};
   $("wangExample").onclick=()=>{side="laser";openParams(L.preset("wangMotion"),"wangMotion")};
 }else if(pairMode==="probe"){
   const u=r.em;
   mk(["Отражено",u?100*u.R:null,"%"],["Прошло",u?100*u.T:null,"%"],["Работа поля",u?100*u.work:null,"%"],["Невязка",u?.residual??null]);
   if(!u){
     make(card("Зонд вне окна",note("Проверьте координаты z, r и время пика зонда. Продлите наблюдение до выхода поля.")));
     return;
   }
   const fields=u.trace.map(v=>({...v,time_fs:1e3*(v.t_ps-u.center)}));
   view.beam=fields;
   const mid=1000*((u.centroid??u.center)-u.center);
   make(condition+twin(chart("probeIn","Входной порт",btn("waveSave","Поля · CSV"),"Падающее и отражённое поля нормированы на пик падающей волны."),
     chart("probeEcho","Возвращение волны",badge("E⁻","subtle"),"Фрагмент длиной 40 фс вокруг центра энергии отражения. Время от пика входного зонда."))+
     twin(card("Зонд Максвелла — Друде",rows([["Левая граница",u.left,"мкм"],["Правая граница",u.right,"мкм"],["Радиус",p.probeR,"мкм"],["Пик зонда",u.center,"пс"],["Шаг по z",u.dx_nm,"нм"],["Шаг времени",u.dt_fs,"фс"]]),summaryLink),
       card("Энергия зонда",rows([["Остаток поля",u.stored],["R + T + W + остаток",u.R+u.T+u.work+u.stored],["Центр отражения",u.centroid==null?null:mid,"фс"]])+note("Слабый зонд 80 фс проходит через меняющийся профиль накачки без обратного действия. Работа поля включает энергию тока. Отражение накачки показано во вкладке «Фронт и фазы».")+(s.probeOverLimit?note("Профиль выходит за температурную границу модели."):""))));
   plot("probeIn",fields,"time_fs",[graph("incident","E⁺","gray"),graph("reflected","E⁻","orange")],{x:"Δt, фс",y:"E / E₀",min:-130,max:Math.max(140,mid+100),height:235});
   plot("probeEcho",fields,"time_fs",[graph("reflected","E⁻","orange")],{x:"Δt, фс",y:"E / E₀",min:mid-20,max:mid+20,height:235});
   $("waveSave").onclick=()=>downloadSheet(fields,"probe-fields");
 }else if(pairMode==="front"){
   const h=r.fusion,v=r.signal,back=d.reflected*1e12;
   mk(["Отражено внутри",back,"пДж"],["Поглощено",r.absorbed*1e9,"нДж"],["Макс. расплав",h?100*s.meltMax:null,"%"],["Пик объёма",s.volume_um3??null,"мкм³"]);
   const details=h?rows([["Начало плавления",h.meltStart,"пс"],["Пик жидкого объёма",h.maxTime,"пс"],["Расплав в конце",100*s.meltEnd,"%"],["Предел свойств",h.limitTime,"пс"]])+note("Доля после затвердевания не определяет долю аморфной фазы. Нужны данные о кинетике роста."):note("Для расчёта расплава выберите «Отражение и фазы» слева или загрузите пример.");
   const cycle=v.map(t=>({t_ps:t.t,RA_W:t.returnA??0,RB_W:t.returnB??0,volume_um3:t.volume_um3??null,liquidPeak:t.liquidPeak??null,
     Tmax_K:t.Tmax,overLimit:+(h?.limitTime!=null&&t.t>=h.limitTime)}));
   view.beam=cycle;
   const neck=p.frontModel==="off"?note("Включите модель в группе «Фронт и фазы» для объёмного Si с кинетикой Друде. При отключённом отражении обратный поток принят нулевым."):"";
   const flag=h?.limitTime!=null?'<div class="statusLine alert">С '+fmt(h.limitTime,4)+' пс превышен предел свойств жидкости. Все последующие значения формальны. Испарение не рассчитано.</div>':"";
   const it=r.pair.iteration;
   const causal=r.pair.causal;
   const solver=causal?card(causal.full?"Двунаправленная накачка от поверхности":"Двунаправленная накачка",rows([
     ["Левый порт",causal.left_um,"мкм"],["Правый порт",causal.right_um,"мкм"],
     ["Ячеек по z",causal.nz],["Колец",causal.nr],["Радиус области",causal.radius_um,"мкм"],
     ...(causal.radialMesh?[["Шаг у оси",causal.radialMesh.innerPitch_um,"мкм"],
       ["Шаг внешних колец",causal.radialMesh.outerPitch_um,"мкм"],
       ["Фаза на внешнее кольцо",causal.radialMesh.pupilPhase,"рад"],
       ["Отношение дискретного k⊥² к непрерывному",causal.radialMesh.pupilLaplacian]]:[]),
     ["Мельчайший шаг z",causal.minDz_nm,"нм"],["Крупнейший шаг z",causal.maxDz_nm,"нм"],
     ["Шаг поля",causal.dt_fs,"фс"],["Шагов среды",r.signal.length-1],
     ...(causal.full?[["Плотность при Re ε = 0 · Друде без Керра",s.drudeZero_cm3,"см⁻³"],
       ["Доля от этой плотности",s.drudeFraction],["Центр ΔTₘₐₓ при r ≤ 1 мкм",s.heatCenter_um,"мкм"],
       ["Интервал 10–90 %",fmt(s.heatQ10_um,5)+" … "+fmt(s.heatQ90_um,5),"мкм"],
       ["Поглощено при r ≤ 1 мкм",s.coreAbs_nJ,"нДж"],["Hₘₐₓ / H плавления",s.Hratio]]:[]),["Отмеченных для сгущения интервалов",causal.marked],
     ["Доля продольной компоненты A на входе",100*causal.A[1],"%"],
     ["Ушло радиально",causal.radial*1e9,"нДж"],["Остаток поля",causal.stored*1e9,"нДж"],
     ...(causal.source?[["GDD A",causal.source.A.gdd,"пс²"],["GDD B",causal.source.B.gdd,"пс²"]]:[])
   ])):it?card("Согласование встречного поля",rows([
     ["Ячеек по z",r.g.nz],["Колец вещества",r.g.nr],["Шагов времени",r.signal.length-1],
     ["Максимум итераций",it.maxIterations],["Шагов вне допуска",it.failed],
     ["Пиковая невязка поправки",it.residual],["Заданный допуск",p.pumpTol]
   ])+note("На каждом шаге поле и нелинейный показатель согласуются в плоских радиальных столбцах. Материальный профиль на шаге фиксирован. Временная форма встречной накачки и её поперечная дифракция требуют отдельного решения.")):"";
   const fore=d.upstream?card("Распространение от поверхности",rows([
     ["Поглощено до окна",d.upstreamAbs*1e9,"нДж"],
     ["Вошло в окно A",d.upstream.port[0]*1e9,"нДж"],["Вошло в окно B",d.upstream.port[1]*1e9,"нДж"],
     ["Двухфотонное поглощение до окна",d.upstream.two*1e9,"нДж"],
     ["Максимум дозы до окна",d.upstream.peakDose,"Дж/см³"],["Координата максимума дозы",d.upstream.doseZ_um,"мкм"],
     ["Ячеек до окна",d.upstream.planes],["Пиковая фаза слоя",d.upstream.phase,"рад"],
     ["Доля мощности у радиального края",100*d.upstream.edge,"%"]
   ])+note("В двунаправленное окно передаётся комплексное поле. Поглощение до порта входит в общий оптический баланс. Тепло и фазовые изменения показаны для локального окна.")):"";
   make(neck+flag+solver+fore+twin(chart("frontPower","Обратная мощность",btn("savePhase","Ход · CSV"),"Внутреннее отражение от неоднородной области. Внешняя поверхность учтена отдельно."),
     h?chart("frontMelt","Объём расплава",btn("frontMap","Карта фаз"),"Интеграл жидкой доли по объёму в каждый момент времени. На оси времени показано также остывание."):card("Переходы в Si",details))+
     twin(card("Оптический баланс",rows([["Отражено A",d.A.reflected*1e12,"пДж"],["Отражено B",d.B.reflected*1e12,"пДж"],["Поглощено в жидкости",d.liquidAbs*1e9,"нДж"],["Прошло",r.transmitted*1e9,"нДж"],["Невязка",r.check.optical]])+note(causal?"Поле проходит слои в обоих направлениях. Радиальный поглотитель входит в баланс отдельным потоком.":"В каждом радиальном столбце используется матрица рассеяния плоских слоёв. Обратная волна учтена в поглощении.") ,summaryLink),
       card(h?"Плавление и затвердевание":"Сценарии",(h?details:"")+'<div class="yactions">'+btn("cycleExample","Цикл Si")+btn("strongExample","Опыт Wang")+'</div>'))+
     (h?chart("frontH","Максимальная энтальпия на оси",btn("saveH","Профиль · CSV"),"Горизонтали показывают начало и завершение плавления. Указана максимальная энтальпия каждой ячейки за весь опыт."):""));
   const backEnd=causal?.full?Math.min(cycle.at(-1).t_ps,b.pair.right+2*causal.right_um*b.n*1e6/L.c):b.pair.right;
   plot("frontPower",cycle,"t_ps",[graph("RA_W","От A"),graph("RB_W","От B","orange")],{x:"t, пс",y:"Вт",height:214,max:backEnd});
   $("savePhase").onclick=()=>downloadSheet(cycle,"phase-time");
   if(h){
     plot("frontMelt",cycle,"t_ps",[graph("volume_um3","Жидкая фаза","orange")],{x:"t, пс",y:"мкм³",height:214});
     const center=X.axial(r,0).map(v=>({z_um:v.z,x_um:v.x,H_J_cm3:v.enthalpy,start:h.onset,full:h.full,melt:v.melt,end:v.liquid,resolid:v.resolid,exposure_ps:v.liquidTime}));
     plot("frontH",center,"z_um",[graph("H_J_cm3","H"),graph("start","Начало","orange",null,"5 3"),graph("full","Полное","violet",null,"5 3")],{x:"z, мкм",y:"Дж/см³",height:220});
     $("saveH").onclick=()=>downloadSheet(center,"phase-axis");
     $("frontMap").onclick=()=>{view.map="melt";view.r=r.peaks.enthalpy.r??0;view.z=r.peaks.enthalpy.z??p.focus;tab="map";draw();$("main").scrollTop=0};
   }
   $("cycleExample").onclick=()=>{side="laser";openParams(L.preset("meltCycle"),"meltCycle")};
   $("strongExample").onclick=()=>{side="laser";pairMode="split";openParams(L.preset("wangFront"),"wangFront")};
 }else if(pairMode==="split"){
   const z=SiFront.split(p),w=SiFront.windowOf(p),limits=SiFront.bounds(p,[-4,-2]),scale=Math.hypot(p.width,p.widthB);
   const full=Array.from({length:161},(_,i)=>({...SiFront.split(p,(i-80)*scale/40),limit:1}));
   const sample=Array.from({length:11},(_,i)=>{const u=SiFront.split(p,i*2-10);return {...u,cross:[-4,-2].includes(u.delayB_ps)?"×":"·",model:u.below?"Ниже":"Достигнут"}});
   const ref=p.energy===140&&p.lambda===1550&&p.width===.2&&p.widthB===10&&p.focus===p.focusB;
   view.beam=full;
   mk(["Задержка B − A",p.delayB,"пс"],["B до A",z.pre_nJ,"нДж"],["B после A",z.post_nJ,"нДж"],["Индекс порога",z.score]);
   make('<div class="statusLine">'+(ref?"Проверка двух областей по рис. 2b.":"Проверка гипотезы вне исходных условий рис. 2b.")+' Пороговый расчёт независим от карты расплава и ВАХ. '+(w?"Окно ниже обоих порогов от "+fmt(w.lo,4)+" до "+fmt(w.hi,4)+" пс.":"Двустороннего окна нет.")+'</div>'+
    twin(chart("splitDose","Две области выделения энергии",btn("saveSplit","Кривая · CSV"),"Деление B определяется интегралом гауссовых огибающих. Обе кривые должны быть ниже 1."),
      card("Проверка гипотезы",rows([["B без затравки",p.thBare,"нДж"],["B с затравкой",p.thSeed,"нДж"],["Взаимный вклад χ",p.siteMix],["Критерий в фокусе",z.bare],["Критерий у фронта",z.front]])+
      note("Энергии порога по рис. 2b приближённые. На рис. 3e энергия B не подписана. 700 нДж взяты для проверки из соседнего опыта 3c. Параметры слева в группе «Проверка порога».")+
      '<div class="yactions">'+btn("splitRef","Пример Wang")+btn("openFront","Фронт и фазы")+'</div>'))+
    card("Сопоставление с рис. 3e",note("На рисунке × при +2 и +4 пс по шкале tфс − tпс. В программе это −2 и −4 пс. Текст даёт обратный знак и интервал около 0…+4 пс в программе. Точка означает отсутствие крестика.")+
     tableRows(sample,{delayB_ps:"B − A, пс",figAxis_ps:"Ось 3e, пс",cross:"Рис. 3e",bare:"Фокус",front:"Фронт",score:"Макс.",model:"Порог"}),btn("savePoints","Точки · CSV"))+
     note(limits.possible?"По 11 точкам рис. 3e только два крестика получаются при "+fmt(limits.lower,5)+" ≤ E_B < "+fmt(limits.upper,5)+" нДж. Это обратная оценка для заданных порогов.":"При этих порогах и χ нет энергии B, которая даёт только два крестика рис. 3e.")+
     note("Проверка для неперекрывающихся областей при χ = 0. Расчёт чувствителен к порогам и энергии. Изменение энергии A при A > 0 и сдвиг фокусов требуют новых порогов. Значения из таблицы не управляют тепловой моделью."));
   plot("splitDose",full,"delayB_ps",[graph("bare","Фокус"),graph("front","Фронт","orange"),graph("limit","Порог","gray",null,"4 4")],{x:"B − A, пс",y:"Доля порога",height:245,mark:Math.abs(p.delayB)<=scale*2?p.delayB:null});
   $("saveSplit").onclick=()=>downloadSheet(full,"split-curve");$("savePoints").onclick=()=>downloadSheet(sample,"split-samples");
   $("splitRef").onclick=()=>{side="laser";openParams(L.preset("wangFront"),"wangFront")};
   $("openFront").onclick=()=>{pairMode="front";draw()};
 }else if(pairMode==="balance"){
   mk(["Вошло",(d.A.entered+d.B.entered)*1e9,"нДж"],["Свободные носители",s.plasmaAbs_pJ,"пДж"],["Смешанное ТПП",s.mixedTPA_pJ,"пДж"],["Невязка",r.check.budgetAB]);
   view.beam=axis;
   make(twin(chart("pairHeat","Перекрёстное поглощение",marker,"B ← A означает, что энергию отдаёт B носителям, отнесённым к A. Оценка по происхождению пар включена в полную дозу."),
     chart("pairCloud","Носители в объёме",badge(choices.pairLaw[p.pairLaw]),"Численность после переноса и рекомбинации. Во время перекрытия источник разделён в отношении локальных интенсивностей."))+
    twin(card("Разделение энергии",tableRows([d.A,d.B].map((v,i)=>({arm:i?"B":"A",in:v.entered*1e12,loss:v.absorbed*1e12,back:v.reflected*1e12,out:v.transmitted*1e12,radial:(v.radial||0)*1e12,stored:(v.stored||0)*1e12,err:v.error})),{arm:"",in:"Вход, пДж",loss:"Погл., пДж",back:"Отр., пДж",out:"Выход, пДж",...(d.causal?{radial:"Радиально, пДж",stored:"В области, пДж"}:{}),err:"Невязка"})+note("Вход в Si после пропускания и отражения. Смешанный вклад ТПП включён в поглощение обоих каналов. Двойного суммирования нет."),summaryLink),
    card("След первого пучка",rows([["B ← A",s.BA_pJ,"пДж"],["A ← B",s.AB_pJ,"пДж"],["Глубина пика B ← A",s.zCrossBA_um,"мкм"],["Пар от вторичной ионизации",s.secondary_pairs],["Шаг нелинейной фазы",r.phase.wave?.maxPhaseStep??null,"рад"]])+note("Длительности и задержка относятся к интенсивностям. Фазовая интерференция не учитывается."))));
   plot("pairHeat",axis,"z_um",[graph("BA_Jcm3","B ← A","orange"),graph("AB_Jcm3","A ← B","blue")],{x:"z, мкм",y:"U, Дж/см³",height:220});
   plot("pairCloud",r.signal,"t",[graph("pairsA","От A"),graph("pairsB","От B","orange")],{x:"t, пс",y:"Пар",max:b.pair.right+Math.max(p.width,p.widthB),height:220});
 }else{
   const pts=SiData.focusSeries;
   $("conditions").textContent="Данные статьи · рис. 3b и приложение S4 · отдельно от рассчитанных величин";
   mk(["Волна",1550,"нм"],["NA",.85],["Минимум ≈",67,"нДж"],["При сдвиге ≈",5,"мкм"]);
   view.beam=pts;
   make(twin(chart("focusEvidence","Порог пишущего импульса",badge("Рис. 3b ≈"),"Координаты маркеров считаны с графика. В тексте приведено 220 нДж при совмещении. По первому маркеру получается около 202 нДж."),
    card("Два способа сравнения",note("Ось Δz = zA − zB совпадает с рис. 3b для A = фс. В программе Δt = tB − tA. На рис. 3e время отложено с обратным знаком. Крестики и описание дают разные знаки. См. вкладку «Подавление».")+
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
