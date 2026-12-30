"use strict";
let customData=null;
let labMode="ma",labRows=[],maCache,labJ=100;
const labInputs={fluence:[1.5,null],pits:[.72,null],life:[4,null],direct:[1e9,null]};
const labDot=(k,name,color="orange")=>({...graph(k,name,color),dots:true});
const pubLink=(url,name)=>'<a href="'+url+'" target="_blank" rel="noopener">'+name+' ↗</a>';
const maSource=()=>pubLink("https://doi.org/10.1587/elex.21.20240296","Ma и др. · 2024");
function labPanel(r){
 const {p,dev:d,electrical:e}=r,A=Research,active=p.type==="igbt"&&p.solver==="fv";
 const tabs={ma:"3300 В",profile:"База IGBT",pits:"Дислокации Si",life:"Циклы",fluence:"Флюенс и τ",direct:"Глубина",custom:"Свои данные",wang:"Wang · сетки"};
 const bar='<div class="labbar"><div class="seg">'+Object.entries(tabs).map(([k,t])=>'<button class="'+(k===labMode?"active":"")+'" data-lab="'+k+'">'+t+'</button>').join("")+'</div>'+btn("labPower","Открыть IGBT 3300 В","primary")+'</div>';
 const make=body=>{
    panel(bar+body);
    document.querySelectorAll("[data-lab]").forEach(b=>b.onclick=()=>{labMode=b.dataset.lab;draw();$("main").scrollTop=0});
    $("labPower").onclick=()=>{labMode="profile";side="device";openParams(L.preset("power"),"power")};
 };
 const mk=(a,b,c,d)=>metrics([["curve",...a],["layers",...b],["charge",...c],["clock",...d]]);
 if(labMode==="wang")return strongStudyPanel(make);
 if(labMode==="ma"){
    maCache??={...A.compare(),cross:A.crossCheck()};
    const {scores:s,rows:a,cross}=maCache;
    labRows=labJ===100?a.map(v=>({...v,inverse_us:1000/v.tau_ns})):cross.filter(v=>v.J_Acm2===labJ).map(v=>({...v,tcad_V:v.TCAD_approx_V,calibrated_V:v.calc_V,error_V:v.delta_V,inverse_us:1000/v.tau_ns}));
    const pts=labRows.slice().reverse(),ref=labJ===100;
    const err=A.rms((ref?pts.slice(1,4):pts).map(v=>v.error_V));
    mk(["RMSE · "+labJ+" А/см²",err,"В"],["Точки проверки",ref?"3 из 5":"5 из 5"],["τₙ / τₚ",maCache.fit.srhRatio],["Переход при J = 100",maCache.fit.vJ,"В"]);
    $("conditions").textContent="Фиксированная серия · Si IGBT · TCAD · 315 мкм + 35 мкм · вне текущего проекта";
    make(twin(chart("maChart","Прямое напряжение",ctl("maCurrent",{100:"100 А/см²",200:"200 А/см²",300:"300 А/см²"},labJ),ref?"Две крайние точки задают параметры. Средние три проверяют интерполяцию.":"Рис. 2а, приблизительное считывание с графика. Параметры те же, что при 100 А/см²."),
      card("Ошибка в контрольных точках",rows([["2.0 при 100 А/см²",s.v20_V,"В"],["2.1 при 100 А/см²",s.calibrated_V,"В"],["a + b / τ при 100 А/см²",s.reduced_V,"В"],...[200,300].map(J=>["2.1 при "+J+" А/см² ≈",A.rms(cross.filter(t=>t.J_Acm2===J).map(t=>t.delta_V)),"В"])] )+note("RMSE по напряжению. При 200 и 300 А/см² использованы все пять точек. Форма ошибки меняется с током. "+maSource()),badge("TCAD")))+
      card("Сопоставление при "+labJ+" А/см²",tableRows(labRows,{tau_ns:"τₚ, нс",tcad_V:ref?"TCAD, В":"TCAD ≈, В",...(ref?{v20_V:"2.0, В",reduced_V:"a + b / τ, В"}:{}),calibrated_V:"2.1, В",error_V:"ΔU, В",...(ref?{drift_V:"База, В",FS_V:"FS, В",q_uCcm2:"Q, мкКл/см²"}:{})})+note("ΔU = расчёт − TCAD. Литературный пример не меняется вместе с проектом. Для разбора текущей структуры откройте «База IGBT». При открытии примера 3300 В параметры будут заменены."),btn("saveLab","CSV")));
    $("maCurrent").onchange=v=>{labJ=+v.target.value;draw()};
    plot("maChart",pts,"inverse_us",[graph("calibrated_V","2.1"),...(ref?[graph("reduced_V","a + b / τ","gray",null,"5 4")]:[]),labDot("tcad_V","TCAD")],{height:218,x:"1 / τₚ, мкс⁻¹",y:"UКЭ, В",tight:true});
 }else if(labMode==="custom"){
    customLab(r,active,make,mk);
 }else if(labMode==="profile"){
    if(!active){
      labRows=[];ivMetrics(r);
      make(card("Выберите нелинейную базу",note("Откройте пример 3300 В кнопкой выше. В другом IGBT выберите «Прибор → База и инжекция → Нелинейная · SRH + FS» и выполните расчёт.")));
      return;
    }
    const a=d.initial.bulk,b=d.final.bulk,t=b.test,u=e.post.Vce,valid=Number.isFinite(u);
    mk(["UКЭ после",valid?u:"—","В"],["N⁻ + FS",fmt(p.depth-p.driftStart-p.fsWidth)+" + "+fmt(p.fsWidth),"мкм"],["Q после",valid?1e6*t.Q:"—","мкКл/см²"],["До 10 % Q",valid?e.post.tail.t10/1e3:"—","мкс"]);
    let acc=0;
    labRows=b.profileAt.map((v,i)=>({...v,cumulative_V:acc+=v.dV,pBefore:a.profileAt[i].holes_cm3,tauBefore_ns:a.profileAt[i].tauEffective_ns,dVBefore:a.profileAt[i].dV}));
    const h=p.damage==="addedRate"?"Слой x = "+fmt(p.layerStart)+" мкм, δ = "+fmt(p.layerThickness)+" мкм, Δ(1/τ) = "+fmt(p.layerRate)+" с⁻¹. ":"";
    const fitCard=card("Идентификация по двум точкам Ma",note("Пробный расчёт для текущей геометрии, до воздействия. Решение при 100 А/см² и двух временах жизни 300 и 10 000 нс. Проверьте согласие с тремя промежуточными точками и диапазон параметров. "+maSource())+'<div id="fitResult"></div>',btn("tryFit","Оценить τₙ / τₚ и Vⱼ"));
    make(twin(chart("carriers","Модуляция проводимости",btn("saveLab","CSV базы"),"Координата x идёт от затвора. Вертикаль отмечает переход в буфер. "+h),
       card("Падение напряжения",rows([["Дрейфовая область",both(a.test.vd,t.vd,"В")],["Буфер FS",both(a.test.vf,t.vf,"В")],["Канал, переход и R",valid?u-t.v:"—","В"],["Итого UКЭ",both(e.pre.Vce,u,"В")],["Доля N⁻ при p < Nᴅ",100*t.lowFraction,"%"],["Невязка баланса",b.check]])+note(valid?"До → после. При 3300 В указан класс прибора. Обратная ВАХ здесь не рассчитывается.":"Тестовый ток выше предела канала. Ниже показано лишь формальное решение для изолированной базы."),badge("J = "+fmt(p.jTest)+" А/см²")))+
       twin(chart("currents","Состав тока после воздействия",badge("η = "+fmt(p.inj)),"Вход дырок "+fmt(t.inj)+", удаление у эмиттера "+fmt(t.front)+", рекомбинация "+fmt(t.loss)+" А/см²."),
            chart("voltage","Падение от начала базы",badge("После"),"Интеграл градиента электронного квазиуровня. Значения по ячейкам доступны в CSV."))+
       chart("localLife","Локальное время рекомбинации",badge(p.recombBase==="abc"?"SRH + B + C":"SRH"),"Величина p / R при заданном токе. При высокой инжекции время может существенно превышать τₚ.")+fitCard);
    $("tryFit").onclick=()=>{
      const el=$("fitResult");
      if(dirty){el.textContent="Выполните текущий расчёт перед подбором.";return}
      try{
        const {vJ,srhRatio}=A.fitMa(p),trial=L.validate({...p,vJ,srhRatio});
        const data=A.maTau.map((t,i)=>({tau:t,U:A.runAt(trial,t,100).V,ref:A.maV[i]}));
        const score=A.rms(data.slice(1,4).map(v=>v.U-v.ref));
        el.innerHTML='<div class="labcalc">τₙ / τₚ = '+fmt(srhRatio,6)+' · Vⱼ = '+fmt(vJ,6)+' В · RMSE = '+fmt(score,4)+' В</div>'+tableRows(data,{tau:"τₚ, нс",U:"Расчёт, В",ref:"TCAD, В"})+btn("acceptFit","Применить два параметра");
        $("acceptFit").onclick=()=>{if(!dirty){side="device";openParams(trial)}};
      }catch(e){el.textContent=e.message}
    };
    const op={x:"x, мкм",height:220,mark:p.depth-p.fsWidth};
    plot("carriers",labRows,"x",[graph("pBefore","p до","gray",null,"4 4"),graph("holes_cm3","p после"),graph("ND_cm3","Nᴅ","orange",null,"3 3")],{...op,y:"p, Nᴅ, см⁻³",log:true});
    plot("currents",labRows,"x",[graph("electron_Acm2","Электроны","blue"),graph("hole_Acm2","Дырки","orange")],{...op,y:"J, А/см²"});
    plot("voltage",labRows,"x",[graph("cumulative_V","База + FS")],{...op,y:"U, В"});
    plot("localLife",labRows,"x",[graph("tauBefore_ns","До","gray",null,"4 4"),graph("tauEffective_ns","После","violet")],{...op,y:"τ, нс",log:true});
 }else{
    $("conditions").textContent="Опубликованные данные · кремний · отдельные эксперименты вне оптического расчёта";
    const pits=labMode==="pits",life=labMode==="life",fluence=labMode==="fluence",fit=fluence?A.fitFluence():pits?A.fitPits():life?A.fitLife():null;
    const inp=labInputs[labMode];
    const transfer=card("Условный перенос в базу IGBT",'<div class="labinputs">'+boxNum("obsInput",pits||fluence?"F, Дж/см²":life?"Циклы плавления":"Δ(1/τ), с⁻¹",inp[0])+(pits?boxNum("kappa","Центров на ямку κ",inp[1]??""):"")+boxNum("rateX","Начало x, мкм",p.damage==="addedRate"?p.layerStart:active?p.driftStart:1)+boxNum("rateD","Толщина δ, мкм",p.damage==="addedRate"?p.layerThickness:.18)+'</div><div class="labcalc" id="prediction"></div>'+
      (active?btn("applyRate","Рассчитать слой","ratebtn"):note("Для переноса сначала откройте IGBT 3300 В. Выбранный пример заменит текущий проект."))+
      note((pits?"Нужна независимая оценка κ. Для оценки Δ(1/τ) используются σ и vₜₕ проекта. ":fluence?"Одна грань. Принято ΔS = 0,03 см × Δ(1/τэфф). Случай испарения исключён. ":life?"Обе грани пластины считаются одинаковыми. Принято ΔS = 0,015 см × Δ(1/τэфф). ":"1 нс — оценка сверху для повреждённого слоя при 515 нм. ")+
        "Толщина и координата слоя задаются вручную. Перенос заменит механизм дефектов. Изменится рекомбинация, подвижность останется прежней."),badge("Гипотеза","caution"));
    if(pits){
      labRows=fit.table;
      mk(["Коэффициент A",fit.A,"10⁶ см⁻²"],["Показатель b",fit.b],["RMSE",fit.rmse,"10⁶ см⁻²"],["С исключением",fit.cv,"10⁶ см⁻²"]);
      make(twin(chart("labFit","Поверхностная плотность",badge("УФ · пс"),pubLink("https://doi.org/10.1016/j.egypro.2014.08.040","Dang и др. · табл. 1")+" · 3 пластины на точку. Кремний с диэлектрическим покрытием после абляции."),transfer)+
       card("Измерения и аппроксимация",tableRows(labRows,{F_J_cm2:"F, Дж/см²",measured_Mcm2:"Опыт",plusminus_Mcm2:"± статьи",fit_Mcm2:"A Fᵇ",residual_Mcm2:"Остаток",withoutPoint:"С исключением"})+note("Единица плотности — 10⁶ см⁻². Веса пропорциональны 1 / (±)². Последняя колонка получена повторным подбором без соответствующей строки. Перенос на объёмные дефекты фс-импульса этим опытом не подтверждён."),btn("saveLab","CSV")));
      plot("labFit",labRows,"F_J_cm2",[graph("fit_Mcm2","Степенная модель"),labDot("measured_Mcm2","Измерено"),labDot("withoutPoint","Без точки","gray")],{x:"F, Дж/см²",y:"D, 10⁶ см⁻²",height:238});
    }else if(fluence){
      labRows=fit.table;
      mk(["Коэффициент A",fit.A,"с⁻¹"],["Показатель b",fit.b],["RMSE τ",fit.rmse,"мкс"],["С исключением",fit.cv,"мкс"]);
      make(twin(chart("labFit","Время жизни при Δn ≈ 5·10¹⁵ см⁻³",badge("2 расплава"),pubLink("https://elib.uni-stuttgart.de/server/api/core/bitstreams/04b4d1d8-f634-48ba-8651-571fe26e4f11/content#page=81","Ametowobla · рис. 6.1")+" · серия F, p-Si, FZ, 300 мкм. Приближённое считывание в одном сечении кривых QSSPC."),transfer)+
       card("Нагрев и разрушение поверхности",tableRows(labRows,{F_J_cm2:"F, Дж/см²",tau_us:"Опыт ≈, мкс",excess_s:"ΔR, с⁻¹",fit_s:"A Fᵇ, с⁻¹",fit_us:"Модель, мкс",LOO_us:"Без точки, мкс"})+note("Выделены четыре точки с F = 0,9…2,4 Дж/см². Контроль без обработки используется для вычитания фона. При 2,8 Дж/см² автор отмечает испарение. Эту точку нельзя переносить в расчёт слоя."),btn("saveLab","CSV")));
      plot("labFit",labRows,"F_J_cm2",[{...graph("fit_us","Модель"),data:labRows.slice(1,-1)},labDot("tau_us","Измерено ≈"),labDot("LOO_us","Без точки","gray")],{x:"F, Дж/см²",y:"τэфф, мкс",height:235});
    }else if(life){
      labRows=fit.table;
      mk(["Коэффициент A",fit.A,"с⁻¹"],["Показатель b",fit.b],["RMSE τ",fit.rmse,"мкс"],["С исключением",fit.cv,"мкс"]);
      make(twin(chart("labFit","Время жизни по QSSPC",badge("1,5 Дж/см²"),pubLink("https://elib.uni-stuttgart.de/server/api/core/bitstreams/04b4d1d8-f634-48ba-8651-571fe26e4f11/content#page=84","Ametowobla · рис. 6.5")+" · серия A, оцифровка максимумов. Наносекундное плавление, p-Si, 300 мкм."),transfer)+
       card("Добавочная скорость и время жизни",tableRows(labRows,{N:"Число циклов",tau_us:"Опыт ≈, мкс",excess_s:"ΔR, с⁻¹",fit_s:"A Nᵇ, с⁻¹",fit_us:"Модель, мкс",LOO_us:"Без точки, мкс"})+note("Подбор по логарифмам ΔR. Контроль без расплава сохраняется при каждом исключении. Снижение τ может включать изменение поверхностной пассивации."),btn("saveLab","CSV")));
      plot("labFit",labRows,"N",[graph("fit_us","Модель"),labDot("tau_us","Измерено ≈"),labDot("LOO_us","Без точки","gray")],{x:"Циклы",y:"τэфф, мкс",height:238});
    }else{
      labRows=A.etch;
      mk(["Импульс",3,"пс"],["343 нм","70–130","нм"],["515 нм","120–240","нм"],["1030 нм","≤ 210","нм"]);
      make(twin(card("Глубина повреждения Si",tableRows(labRows,{lambda_nm:"λ, нм",width_ps:"пс",F_J_cm2:"Дж/см²",lower_nm:"от, нм",upper_nm:"до, нм"})+note(pubLink("https://doi.org/10.1016/j.egypro.2013.07.348","Thorstensen и Foss · § 4.1")+" · послойное травление и фотолюминесценция. Для 1030 нм известна верхняя граница. Строка при 100 нс приведена для сопоставления за пределами оптического модуля."),btn("saveLab","CSV")),transfer)+card("Как интерпретировать толщину",note("После снятия SiNₓ изменённый слой отсчитывают от поверхности Si. Перемещение такого слоя в глубину IGBT — численный опыт. При 515 нм величина δ = 0,18 мкм равна середине интервала. Локальное время порядка 1 нс или менее получено авторами моделированием.")));
    }
    function refresh(){
      let val=readN("obsInput"),κ=pits?readN("kappa"):null,x=readN("rateX"),thick=readN("rateD"),result="",q=null,err="";
      try{
        if(pits)result="D = "+fmt(fit.predict(val))+" см⁻². ";
        if(fluence)result="Δ(1/τэфф) = "+fmt(fit.rate(val))+" с⁻¹. ";
        if(life){if(!Number.isInteger(val))throw Error("Число циклов должно быть целым.");result="Δ(1/τэфф) = "+fmt(fit.rate(val))+" с⁻¹. "}
        if(!life&&!pits&&!(val>=0&&val<=1e13))throw Error("Проверьте скорость.");
        inp[0]=val;if(pits)inp[1]=Number.isFinite(κ)?κ:null;
        if(active){
          q=A.layer(p,labMode,x,thick,val,κ);
          result+="В слое Δ(1/τ) = "+fmt(q.layerRate)+" с⁻¹.";
        }else if(!result)result="Заданный слой применяется только к нелинейной базе IGBT.";
      }catch(e){err=e.message}
      $("prediction").textContent=result+err;
      $("prediction").classList.toggle("error",!!err);
      if($("applyRate")){$("applyRate").disabled=!q||dirty||!!worker;$("applyRate").onclick=()=>{if(q&&!dirty){labMode="profile";side="damage";openParams(q)}}}
    }
    document.querySelectorAll(".labinputs input").forEach(i=>i.oninput=refresh);refresh();
 }
 if($("saveLab"))$("saveLab").onclick=()=>downloadSheet(labRows,labMode+(labMode==="ma"?"-"+labJ:""));
}

function customLab(r,active,make,mk){
 const {p}=r,raw=customData||p.calibData;
 const tools='<input hidden type="file" id="ownFile" accept=".csv,.txt">'+btn("ownOpen","Загрузить CSV");
 const help=card("Своя серия измерений",note("Два столбца — F в Дж/см² и τэфф в мкс. Первая контрольная точка с F = 0, затем минимум три различных флюенса в одном режиме, до 200 строк. Для всех точек используйте одинаковые температуру, уровень инжекции и пассивацию.")+note("Подбор Δr = A Fᵇ проводится по логарифмам дополнительной скорости 1/τ − 1/τ₀. Допускаются только положительные Δr. Проверьте наличие порога и изменение механизма. Точки с испарением исключайте до загрузки. "+pubLink("examples/qsspc-F-fit.csv","Пример CSV по рис. 6.1")),tools);
 const bind=()=>{
   $("ownOpen").onclick=()=>$("ownFile").click();
   $("ownFile").onchange=async e=>{
     const file=e.target.files[0];if(!file)return;e.target.value="";
     try{
       if(file.size>500000)throw Error("Файл больше 500 кБ.");
       const fit=Research.ownSeries(X.parsePairs(await file.text()));
       customData=fit.rows;
       if(tab==="lab"&&labMode==="custom")draw();
     }catch(err){modal("Проверьте исходную серию",note(err.message))}
   };
 };
 $("conditions").textContent="Собственные данные · эффективное время жизни и флюенс · исходное значение при F = 0";
 labRows=[];
 let a=null,err="";
 try{if(raw.length)a=Research.ownSeries(raw)}catch(e){err=e.message}
 if(!a){
   mk(["A","—","с⁻¹"],["Показатель b","—"],["RMSE","—","мкс"],["С исключением","—","мкс"]);
   make(help+card("Формат файла",note(err||"Разделители столбцов — точка с запятой, табуляция или запятая. Для десятичной запятой используйте точку с запятой между столбцами. Допускаются строка заголовка и комментарии с #.")+'<pre>F_J_cm2;tau_us\n0;511\n0,9;445\n1,5;400\n1,9;333\n2,4;241</pre>'+note("Пример — четыре отсчёта и контроль из серии F. Если несколько образцов имеют одинаковый флюенс, подготовьте оценку среднего отдельно.")));
   bind();return;
 }
 mk(["A",a.A,"с⁻¹"],["Показатель b",a.b],["RMSE τ",a.rmse,"мкс"],["С исключением",a.cv,"мкс"]);
 labRows=a.table;
 const input=customData?(a.rows[2][0]):p.calibF;
 const transfer=card("Оценка эквивалентного стока",'<div class="labinputs">'+boxNum("ownF","F, Дж/см²",input)+boxNum("ownW","Пластина W, мкм",p.calibW)+wrap("Обработано сторон",ctl("ownM",{"1":"Одна","2":"Две"},p.calibSides))+boxNum("ownX","Начало x, мкм",p.damage==="addedRate"?p.layerStart:active?p.driftStart:1)+boxNum("ownT","Слой δ, мкм",p.layerThickness)+'</div><div class="labcalc" id="ownValue"></div>'+
 (active?btn("ownApply","Рассчитать слой","ratebtn"):note("Для расчёта слоя откройте нелинейный IGBT."))+note("Предполагается почти равномерная концентрация в пластине. Расчёт заменит текущий механизм дефектов. После переноса в проект сохраняются таблица и параметры образца. Ввод другой толщины непосредственно в панели «Дефекты» оставляет скорость фиксированной."),badge("Гипотеза","caution"));
 make(help+twin(chart("ownPlot","Измерения и расчёт",badge((a.table.length-1)+" + контроль"),"Серые маркеры получены подбором без соответствующей точки, при общем контроле."),transfer)+card("Результаты подбора",tableRows(labRows,{F_J_cm2:"F, Дж/см²",tau_us:"Опыт, мкс",excess_s:"Δr, с⁻¹",fit_s:"A Fᵇ, с⁻¹",fit_us:"Модель, мкс",LOO_us:"Без точки, мкс"}),btn("saveLab","CSV")));
 plot("ownPlot",labRows,"F_J_cm2",[{...graph("fit_us","Подбор"),data:a.table.slice(1)},labDot("tau_us","Опыт"),labDot("LOO_us","Без точки","gray")],{x:"F, Дж/см²",y:"τэфф, мкс"});
 bind();
 function update(){
   let trial=null,prompt="";
   try{
     const F=readN("ownF"),W=readN("ownW"),m=+$("ownM").value,d=readN("ownT");
     const rate=a.rate(F);
     if(!(W>=.1&&W<=5000&&d>=.005&&d<=500&&d*m<=W))throw Error("Проверьте толщины слоёв относительно пластины.");
     prompt="Δr = "+fmt(rate,5)+" с⁻¹. ΔS = "+fmt(rate*W*1e-4/m,5)+" см/с. В слое Δ(1/τ) = "+fmt(rate*W/(m*d),5)+" с⁻¹.";
     if(active)trial=Research.layer({...p,calibData:a.rows,calibSides:m,calibW:W},"custom",readN("ownX"),d,F);
     $("ownValue").classList.remove("error");
   }catch(e){prompt=e.message;$("ownValue").classList.add("error")}
   $("ownValue").textContent=prompt;
   if(active){
     $("ownApply").disabled=!trial||dirty||!!worker;
     $("ownApply").onclick=()=>{if(trial&&!dirty){customData=null;labMode="profile";side="damage";openParams(trial)}};
   }
 }
 document.querySelectorAll(".labinputs input,.labinputs select").forEach(i=>i.oninput=update);
 update();
}

