"use strict";
// This tab displays archived numerical experiments and never starts a long run.
let studyMode="positive";
function strongStudyPanel(make){
 const {strong,linear}=study32;
 const positive=strong.filter(v=>v.delay_ps===20);
 const delay=strong.filter(v=>v.delay_ps!==20);
 const point=positive.find(v=>v.name==="joint")||positive[0];
 $("conditions").textContent="Готовые расчёты · Si · 1550 нм · 300 мкм · NA 0,85";
 const names={positive:"Запись при +20 пс",delay:"Задержка",linear:"Линейный фокус"};
 const buttons='<div class="seg radTabs">'+Object.entries(names).map(([id,title])=>
   '<button data-study="'+id+'" class="'+(studyMode===id?"active":"")+'">'+title+'</button>').join("")+'</div>';
 const series=studyMode==="delay"?delay:studyMode==="positive"?positive:linear;
 const meta=card("Сходимость и локализация нагрева",buttons+
   (study32.status.pending.length?note("Нет результатов для "+study32.status.pending.join(", ")+". Показаны завершённые расчёты."):"")+
   note("Эта серия сохранена вместе с программой и не меняется при редактировании параметров слева. Для опыта A = 140 нДж, 200 фс. Длительность B равна 11 пс. Δt = tB − tA. "+
   "Верхняя кнопка CSV выгружает выбранную серию."),pubLink("https://doi.org/10.1038/s41467-025-61983-9","Wang и др. · 2025"));
 labRows=series;
 if(studyMode==="linear"){
   const sample=linear.filter(v=>v.gridZ===2&&v.gridR===4);
   const p=sample.find(v=>v.pade&&v.pumpDiffraction===2);
   metrics([["layers","Узлов по z",p.axial],["curve","Колец по r",p.radial],["bolt","Пик по оси",p.peakZ_um,"мкм"],["wave","Перекрытие",p.overlap]]);
   const cols={caseName:"Z–R–схема–шаги",axial:"Слои",radial:"Кольца",peakZ_um:"Пик, мкм",overlap:"Перекрытие",axisRelative:"I / I₀"};
   make(meta+card("Сравнение на сетке 162 × 512",tableRows(sample,cols)+
     note("cn — Кранк — Николсон, pade — Паде [2/2]. Сравнивается перенос поля без нелинейности. Перекрытие равно квадрату модуля скалярного произведения нормированных комплексных полей."))+
     card("Все линейные проверки",tableRows(linear,cols)));
 }else{
   const span=studyMode==="positive";
   const best=span?point:series.find(v=>v.delay_ps===0);
   metrics(best?[["charge","Поглощено",best.absorbed_nJ,"нДж"],["bolt","Tₘₐₓ",best.Tmax_K,"К"],
     ["layers","Медиана нагрева",best.heatQ50_um,"мкм"],["wave","Hₘₐₓ / H плавления",best.Hratio]]:[]);
   const display=series.map((v,i)=>({...v,order:i+1,T:v.Tmax_K-300,
     label:span?v.name:fmt(v.delay_ps)+" пс",grid:[v.gridZ,v.gridR,v.gridT,v.opticalTicks].join(" / ")}));
   const columns={label:span?"Опыт":"Задержка",grid:"Z / R / M / O",absorbed_nJ:"E, нДж",Tmax_K:"T, К",
     zT_um:"Пик, мкм",heatQ10_um:"10%",heatQ50_um:"50%",heatQ90_um:"90%",Hratio:"H / Hₘ",status:"Статус"};
   const description=span?"B = 400 нДж. Ось x соответствует строкам таблицы. Z и R — множители сетки, M и O — сгущение времени среды и поля.":
     "B = 700 нДж по соседней панели 3c. При чтении оси рис. 3e крестики соответствуют −4 и −2 пс в принятой здесь записи.";
   const diagnostics="В цилиндре r ≤ 1 мкм взвешены максимумы ΔT каждой ячейки. Границы 10–90 % даны по глубине в мкм. "+
     "При статусе «Вне модели» остаточный объём не определён. Для вывода о подавлении нужна подтверждённая запись при +20 пс и на флангах.";
   const plots=series.length>1?twin(chart("studyHeat","Максимальное превышение температуры"),
     chart("studyDepth","Положение нагретой области")):"";
   make(meta+note(description+(best?" Карточки сверху — "+(span?best.name:"0 пс")+".":""))+plots+
     card("Сильное поле",tableRows(display,columns)+note(diagnostics),
       '<select id="studyInput" aria-label="Опыт для сохранения">'+display.map((v,i)=>'<option value="'+i+'">'+v.label+'</option>').join("")+'</select>'+btn("saveStudy","Параметры · JSON"))+
     card("Причины ограничения точности",tableRows(display,{label:"Опыт",step_fs:"Шаг, фс",phase:"Фаза, рад",edge:"Доля у края",lag:"Запаздывание",balance:"Баланс"})+
       note("Энергетический баланс проверяется отдельно от локальной погрешности. Фазовый набег и изменение отклика среды контролируются на каждом шаге.")));
   $("saveStudy").disabled=!display.length;
   $("saveStudy").onclick=()=>{
     const v=series[Number($("studyInput").value)];
     const params={...L.preset("wangPupil"),pumpRadial4:true,pumpPade:v.name==="pade",
       gridR:v.gridR,gridT:v.gridT,gridZ:v.gridZ,opticalTicks:v.opticalTicks,pumpDiffraction:v.substeps,
       energy:v.A_nJ,energyB:v.B_nJ,delayB:v.delay_ps,pumpSpan:v.name==="window"?19.2:9.6};
     L.validate(params);
     exportBlob("Wang-"+v.name+".json",JSON.stringify({format:"MOS-Studio/2",version:"2.15",params},null,2),"application/json");
   };
   if(series.length>1){
     const key=span?"order":"delay_ps",axis=span?"№ опыта":"Задержка, пс";
     const points=span?(key,label,color="teal")=>labDot(key,label,color):graph;
     plot("studyHeat",display,key,[points("T","ΔT")],{x:axis,y:"К",tight:true});
     plot("studyDepth",display,key,[points("zT_um","Пик","orange"),points("heatQ50_um","Медиана"),points("heatCenter_um","Центр","blue")],{x:axis,y:"мкм",tight:true});
   }
 }
 $("heading").textContent="Wang 2025 · проверка модели";
 $("labPower").hidden=true;
 $("messages").innerHTML=studyMode==="linear"?"":'<div class="statusLine caution">'+icon("help")+
   'Количественная запись при +20 пс не подтверждена. Сравнение температур не определяет подавление записи.</div>';
 document.querySelectorAll("[data-study]").forEach(b=>b.onclick=()=>{studyMode=b.dataset.study;draw()});
}
