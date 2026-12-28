"use strict";
let siliconMode="mos",siliconRows=[],yieldText="",satChoice="post";
function siliconPanel(r){
 const {p,mos:m,collection:c,electrical:e}=r,A=SiData;
 const labels={mos:"Канал",charge:"Фотосбор",bulk:"1550 нм · опыт",contrast:"Спутник",seed:"Плазма · 2025",fit:"Подбор Y"};
 const bar='<div class="labbar"><div class="seg">'+Object.entries(labels).map(([k,t])=>'<button class="'+(k===siliconMode?"active":"")+'" data-si="'+k+'">'+t+'</button>').join("")+'</div>'+btn("goSoi","КНИ · 430 фс","primary")+btn("goInt","Граница SiO₂")+'</div>';
 const make=body=>{
    panel(bar+body);
    document.querySelectorAll("[data-si]").forEach(b=>b.onclick=()=>{siliconMode=b.dataset.si;draw();$("main").scrollTop=0});
    const open=key=>{side="device";siliconMode="mos";openParams(L.preset(key),key)};
    $("goSoi").onclick=()=>open("mos1550");$("goInt").onclick=()=>open("mosInterface");
 };
 const show=(a,b,c,d)=>metrics([["chip",...a],["layers",...b],["curve",...c],["charge",...d]]);
 const fixed=title=>{$("conditions").textContent=title+" · справочные данные вне проекта"};
 siliconRows=[];
 if(siliconMode==="bulk"){
   fixed("Кремний · 6,6 мкДж · 30 кГц · 0,5 с · NA 0,45");
   const [lo,hi]=A.wilson(4,10);
   show(["Номинальная ширина",800,"фс"],["На точку",15000,"имп."],["Есть след","4 из 10"],["Интервал 95 %",fmt(100*lo,3)+" – "+fmt(100*hi,3),"%"]);
   siliconRows=A.sites.map(v=>({...v,energy_uJ:6.6,pulses:15000,observed_pct:100*v.probability,low:v.sites?lo:null,high:v.sites?hi:null}));
   make(twin(chart("sitePlot","Доля точек с видимым изменением",badge("ИК-микроскопия"),"Номинальные длительности по паспорту. Границы для 800 фс рассчитаны по формуле Уилсона и приведены над графиком."),
    card("Стационарная экспозиция",tableRows(siliconRows,{width_ps:"τ, пс",observed_pct:"Доля, %",hits:"Следы",sites:"Точки"})+note("В центре пластины толщиной 1 мм. Для 0,8 пс известен счёт, остальные доли считаны с рис. 5.9. Пустая ячейка означает отсутствие счёта в выборке. "+pubLink("https://theses.fr/2017AIXM0488.pdf#page=135","Chanal, с. 111")+" · "+pubLink("https://doi.org/10.1007/s00339-018-1715-1","Kämmer и др., рис. 4"))))+
    twin(card("Сканирование · 1552 нм",rows([["Длительность",800,"фс"],["Энергия | частота","110 нДж · 400 кГц"],["Скорость",20,"мкм/с"],["Амплитуда линии 520 см⁻¹","до 58 %"],["Кристаллическая доля","до 91 %"]])+note(pubLink("https://doi.org/10.1002/lpor.201800268","Kämmer и др., 2019")+" · Область волновода. Доля оценена из рамановских спектров.")),
    card("Что можно перенести в модель",note("Доля видимых следов характеризует повторяемость записи. Спектр показывает локальное изменение порядка. Для ΔNₜ нужны электрические данные и объём зондирования. Коэффициент Y подбирается отдельно.")+note("Для проверки обратимой генерации используйте "+pubLink("https://doi.org/10.1016/j.nima.2023.168387","TPA-TCT · 430 фс")+". В примере КНИ взяты только масштаб перетяжки и длительность."))));
   plot("sitePlot",siliconRows,"width_ps",[labDot("observed_pct","Опыт","teal")],{x:"τ, пс",y:"Доля, %",height:223});
   return;
 }
 if(siliconMode==="seed"){
   fixed("Wang и др. · 2025 · 1550 нм · 300 мкм · NA 0,85");
   show(["Ионизация",200,"фс"],["Запись",10,"пс"],["Задержка",20,"пс"],["Снижение порога",220/67,"раза"]);
   siliconRows=A.seeds;
   make(twin(card("Смещение двух фокусов",tableRows(A.seeds,{shift_um:"zфс − zпс, мкм",threshold_ps_nJ:"Eпс порог ≈, нДж"})+note("Рис. 3b. Энергия только пишущего импульса. Предымпульс создаёт плазму перед перетяжкой. При zфс − zпс ≈ 5 мкм плазма полнее перекрывается со вторым пучком.")),
   card("Видимый след · рис. 2а",rows([["Воздействий на точку",100],["Один тип · 200 фс","след не выявлен"],["Затравка + запись","след выявлен"],["Фемтосекундная часть",140,"нДж"]])+note("Параметры подписей к рисункам. При сильной ионизации уравнения программы неприменимы.")))+
   twin(card("Микроструктура · рис. 4",rows([["Эффективное число пар импульсов","> 100"],["Аморфные области","около 100 нм"],["Период полос","280 ± 50 нм"]])+note("Просвечивающая электронная микроскопия на ламели после сканирования. Рамановская спектроскопия подтверждает наличие аморфной фазы.")),
   card("Граница сравнения",note("При энергии порядка 100 нДж и выше в фемтосекундной части наблюдается почти непрозрачная плазма. Отражение на её фронте и фазовые превращения не моделируются. Для двух фокусов откройте пример «МОП · два фокуса A + B» и вкладку «Пучок».")+note(pubLink("https://doi.org/10.1038/s41467-025-61983-9","Nature Communications · 2025")))));
   return;
 }
 if(siliconMode==="contrast"){
   fixed("Wang и др. · 1550 нм · 190 фс + 11 пс · 2000 импульсов");
   const ratio=.017;
   show(["Пиковое C",ratio],["Энергия спутника",100*A.fraction(ratio,.19,11),"%"],["До · порог ≈",.118,"мкДж"],["После · порог ≈",.053,"мкДж"]);
   siliconRows=A.contrast.map(v=>({...v,lgC:Math.log10(v.ratio)}));
   const control='<div class="labinputs">'+boxNum("ratio","I спутника / I главного",p.satContrast)+wrap("Задержка",ctl("delayS",{pre:"−20 пс",same:"0 пс",post:"+20 пс"},satChoice))+'</div><div class="labcalc" id="partS"></div>';
   make(twin(chart("satPlot","Порог видимого изменения",badge("Рис. 7 ≈"),"Показаны только зарегистрированные пороги. В области малых C для двух серий известен лишь предел испытания."),
    card("Проверить форму в текущем проекте",control+btn("applySat","Применить форму и рассчитать","primary")+note("Сохраняются длительность главного пика и способ задания мощности. При заданной энергии сохраняется полная энергия. Исходные 190 фс за пределами диапазона ПО. Порог не переносится.")))+
    card("Оценки по маркерам · мкДж",tableRows(siliconRows,{ratio:"C",pre_uJ:"−20 пс",post_uJ:"+20 пс",coincident_uJ:"0 пс",limit_ratio:"C предела",no_mark_up_to_uJ:"Нет следа до"})+note("Последние два столбца относятся к +20 и 0 пс. Абсцисса границы отличается от C для −20 пс. "+pubLink("https://doi.org/10.1103/PhysRevResearch.2.033023","Wang, Das, Grojo, 2020"))));
   plot("satPlot",siliconRows,"lgC",[labDot("pre_uJ","До","teal"),labDot("post_uJ","После","orange"),labDot("coincident_uJ","Вместе","violet")],{x:"lg C",y:"E, мкДж",height:228,log:true});
   const update=()=>{
     const k=parseNum($("ratio").value);satChoice=$("delayS").value;
     $("applySat").disabled=!(k>=0&&k<=1);
     $("partS").textContent=$("applySat").disabled?"Задайте C от 0 до 1.":"При τ = "+fmt(draft.width)+" пс доля спутника в энергии составит "+fmt(100*A.fraction(k,draft.width,11),4)+" %.";
   };
   $("ratio").oninput=$("delayS").onchange=update;update();
   $("applySat").onclick=()=>{
     const q={...draft,pulse:"satellite",satWidth:11,satContrast:parseNum($("ratio").value),satDelay:({pre:-20,same:0,post:20})[satChoice]};
     try{L.validate(q);side="laser";tab="beam";openParams(q)}catch(err){fail(err)}
   };
   return;
 }
 if(siliconMode==="fit"){
   show(["Насыщение Nₛ",p.ceiling,"см⁻³"],["Y в проекте",p.stableYield],["Импульсов",p.pulses],["Сохранение",p.retention]);
   make(twin(card("Пары G и добавочные центры ΔNₜ",note("Вставьте два столбца в см⁻³ с одинаковым пространственным усреднением. Один импульс или суммарная генерация при полном сохранении. Разделитель — табуляция, запятая или точка с запятой.")+'<textarea id="xyY" class="yfit" aria-label="Данные G и Nt" placeholder="G_cm3;Nt_cm3"></textarea><div class="yactions">'+btn("fitY","Подобрать Y","primary")+btn("demoY","Учебные числа")+'</div>'),
   card("ΔNₜ = Nₛ [1 − exp(−Y G / Nₛ)]",'<div class="labcalc" id="fitOut"></div>'+btn("useY","Перенести Y в проект Si")+note("Задайте Nₛ в настройках дефектов и выполните расчёт. МНК без свободного члена для −Nₛ ln(1 − ΔNₜ/Nₛ). При переносе меняются только Y и механизм. Данные остаются в текущей вкладке до закрытия страницы.")))+'<div id="fitTable"></div>');
   const reset=()=>{
     yieldText=$("xyY").value;$("fitOut").textContent="Подбор ожидает данные. Учебная серия синтетическая.";
     $("useY").disabled=true;$("fitTable").innerHTML="";siliconRows=[];
   };
   $("xyY").value=yieldText;$("xyY").oninput=reset;reset();
   $("fitY").onclick=()=>{
     reset();
     try{
       const fit=A.fit(X.parsePairs(yieldText),p.ceiling);siliconRows=fit.points;
       $("fitOut").textContent="Y = "+fmt(fit.y,6)+" · RMSE = "+fmt(fit.rms,4)+" см⁻³ · "+fit.points.length+" точек";
       $("fitTable").innerHTML=card("Проверка в исходных единицах",tableRows(fit.points,{G_cm3:"G",Nt_cm3:"ΔNₜ",fit_cm3:"Расчёт",error_cm3:"Отклонение"}));
       $("useY").disabled=dirty||!["mos","igbt"].includes(p.type);
       $("useY").onclick=()=>{try{openParams({...p,damage:"yield",stableYield:fit.y})}catch(err){fail(err)}};
     }catch(err){$("fitOut").textContent=err.message}
   };
   $("demoY").onclick=()=>{$("xyY").value="# Синтетика, Y = 0.0002\n"+[.1,.3,.8,1.3].map(x=>[p.ceiling*x/2e-4,-p.ceiling*Math.expm1(-x)].join(";")).join("\n");$("fitY").click()};
   return;
 }
 if(!m){
   ivMetrics(r);make(card("Включите расчёт МОП по уравнению Пуассона",note("Откройте один из двух примеров выше. Для своего nМОП выберите «Прибор → Пуассон и ток канала» и выполните расчёт. Справочные серии доступны для любого проекта.")));return;
 }
 if(siliconMode==="charge"){
   const a=r.signal;
   show(["Поступило",c.feed,"пар"],["Первичный Q",m.charge_fC,"фКл"],["Биполярный Q",m.bipolar_fC,"фКл"],["Полный пик ΔI",e.peak.delta,"мА"]);
   siliconRows=a.map(v=>({t_ps:v.t,primary_mA:v.primary,bipolar_mA:v.bipolar,channel_mA:v.channel,total_mA:v.delta,feed:v.feedPairs,electrons:v.fastPairs,holes:v.bodyHoles,released:v.releasedHoles,out:v.collectedPairs,dead:v.recombinedPairs,filtered_mA:v.filtered}));
   make(twin(chart("collect","Ток стока на фронте",badge("мА"),"Отсчёт от главного максимума. Вычтен рабочий ток."),chart("reservoir","Релаксация после максимума",badge("лог. шкала"),"Показано число частиц в двух резервуарах. Нулевые значения скрыты."))+
    twin(card("Баланс за окно",rows([["Во всём образце",r.generated,"пар"],["В геометрии сбора",c.feed],["Вышло | рекомбинировало",fmt(c.out,5)+" | "+fmt(c.dead,5)],["Остаток электронов",c.fast],["Остаток дырок тела",c.holes],["Невязка",c.err]])+note("Оценка на заданном оптическом поле. Избыточный биполярный ток обеспечивается цепью питания.")),
    card("В момент пика ΔI",rows([["Время",e.peak.t,"пс"],["Первичный ток",m.primary,"мА"],["Плавающее тело",m.bipolar,"мА"],["Изменение порога",m.trap,"мА"],["Нагрев канала",m.thermal,"мА"],["По окончании окна ∫ ΔI dt",e.integral,"фКл"]])+note("Импульсный отклик рассчитан до внесения постоянных изменений."))));
   plot("collect",a,"t",[graph("delta","Сумма"),graph("primary","Сбор","orange"),graph("bipolar","Тело","violet"),graph("channel","Канал","blue")],{x:"t, пс",y:"ΔI, мА",min:a[0].t,max:Math.min(a.at(-1).t,Math.max(3*p.width,5*p.collectionTime,p.pulse==="satellite"?p.satDelay+3*p.satWidth:0)),height:225});
   plot("reservoir",a,"t",[graph("fastPairs","Электроны","blue"),graph("bodyHoles","Дырки","violet")],{x:"t, пс",y:"Частиц",min:0,height:225,log:true});return;
 }
 const {pre:a,post:b}=m,v=r.dev.initial.point,f=r.dev.final.point;
 show(["Изменение Vₜ",1000*(b.Vt-a.Vt),"мВ"],["SS после",b.swing,"мВ/дек"],["μ после",b.mu,"см²/(В·с)"],["I после",e.after,"мА"]);
 siliconRows=v.nodes.map((t,i)=>({x_nm:t.x_nm,psi0_V:t.psi_V,psi1_V:f.nodes[i].psi_V,n0_cm3:t.n_cm3,n1_cm3:f.nodes[i].n_cm3,p0_cm3:t.p_cm3,p1_cm3:f.nodes[i].p_cm3,Nt_cm3:f.nodes[i].Nt_cm3,E0_Vcm:t.E_Vcm,E1_Vcm:f.nodes[i].E_Vcm}));
 const max=Math.min(f.nodes.at(-1).x_nm,Math.max(40,1.8*r.dev.base.wdep*1e9));
 make(twin(chart("psiY","Потенциал у истока",badge("VGS = "+fmt(p.vg)+" В"),"x отсчитывается от границы Si/SiO₂ независимо от стороны ввода света."),
  chart("densityY","Концентрации после воздействия",badge("лог. шкала"),"CSV содержит обе сеточные зависимости до и после, включая нормальную компоненту поля."))+
  twin(card("До → после",rows([["Порог по 2φF",both(a.Vt,b.Vt,"В")],["SS у Vₜ − 150 мВ",both(a.swing,b.swing,"мВ/дек")],["Крутизна",both(a.gm,b.gm,"мСм")],["I при VGS = 0",both(a.Ioff,b.Ioff,"мА")],["I при "+fmt(p.vgMax)+" В",both(a.Ion,b.Ion,"мА")],["Подвижность",both(a.mu,b.mu,"см²/(В·с)")]])),
   card("Электростатика",rows([["Электроны у истока",both(a.ns,b.ns,"см⁻²")],["Эффективное поле",both(a.field,b.field,"МВ/см")],["Qᵢₜ",both(a.it,b.it,"Кл/м²")],["Nₒₓ с весом",both(a.oxide,b.oxide,"см⁻²")],["Невязка Гаусса",Math.max(a.worst,b.worst),"Кл/м²"],["Узлы | итерации ≤",f.nodes.length+" | "+Math.max(a.iterations,b.iterations)]])))+
   card("Нелинейная оптика",rows([["Фаза Керра | плазмы, модули",fmt(r.phase.kerr)+" | "+fmt(r.phase.drude),"рад"],...(r.phase.wave?[["Наибольший шаг фазы",r.phase.wave.maxPhaseStep,"рад"],["Доля мощности у края",r.phase.wave.edgeFraction]]:[])])+note("Фазовые оценки вдоль оси. Параксиальная волна доступна для гауссова пучка в ИК-диапазоне.")));
 plot("psiY",siliconRows,"x_nm",[graph("psi0_V","До","gray"),graph("psi1_V","После","teal",null,"5 3")],{x:"x, нм",y:"ψ, В",max,height:217});
 plot("densityY",siliconRows,"x_nm",[graph("n1_cm3","n"),graph("p1_cm3","p","orange"),graph("Nt_cm3","ΔNₜ","violet")],{x:"x, нм",y:"см⁻³",max,height:217,log:true});
}
