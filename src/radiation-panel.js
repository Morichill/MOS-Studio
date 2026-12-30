"use strict";
const incidentLabels={electron:"Электрон",proton:"Протон",alpha:"α-частица",photon:"Рентген / γ"};
const incidentEnergy={electron:1,proton:10,alpha:5,photon:.01};
let radAdvanced=false,radiationSettings={...Radiation.defaults},radiationRows=[],radiationMode="depth";
function radiationPanel(r){
 radiationRows=[];
 if(r.b.key!=="si"){
   metrics([]);
   panel(card("Торможение и фототок в кремнии",note("Выберите кремниевый МОП или IGBT. Таблицы поглощения и пробегов относятся к Si.")));
   return;
 }
 const settings=radiationSettings,source=incidentLabels[settings.species];
 const result=Radiation.compare(r,settings),s=result.summary;
 radiationRows=[s];
 const isPhoton=settings.species==="photon";
 const input=(key,label,unit)=>{
   const [min,max]=key==="energy"?Radiation.bounds(settings.species):Radiation.ranges[key];
   return '<label>'+label+'<div><input type="number" step="any" min="'+min+'" max="'+max+'" required data-rad="'+key+'" value="'+settings[key]+'"><span>'+unit+'</span></div></label>';
 };
 const buttons={depth:"Генерация",signal:"Наведённый ток",scan:"Сканирование",dose:"Флюенс и доза",emission:"Фотоэффект"};
 const modes=Object.entries(buttons).map(([id,title])=>'<button data-rad-mode="'+id+'" class="'+(id===radiationMode?"active":"")+'">'+title+'</button>').join("");
 const mos=r.p.type==="mos";
 const controls='<form id="radForm"><div class="radFields"><label>Источник<select id="radSpecies">'+opts(incidentLabels,settings.species)+'</select></label>'+
   input("energy","Энергия частицы","МэВ")+input("spread","СКО трека σ","мкм")+input("pairCost","Цена пары","эВ")+
   '<button class="primary">Сопоставить</button></div><details '+(radAdvanced?"open":"")+'><summary>Дрейф, флюенс, оксид и фотоэмиссия</summary><div class="radFields">'+
   input("velocityE","Скорость e⁻","мкм/пс")+input("velocityH","Скорость h⁺","мкм/пс")+
   input("work","Работа выхода","эВ")+input("barrier","Барьер Si → SiO₂","эВ")+input("vacuumField","Поле в вакууме","МВ/м")+input("fluence","Флюенс частиц","см⁻²")+
   input("referenceI","Опорный пик I₀","ГВт/см²")+input("referenceQE","Измеренный выход","e⁻/фот.")+
   input("spotA","Радиус на катоде A","мкм")+(r.b.pair?input("spotB","Радиус на катоде B","мкм"):"")+
   (mos?input("oxideDose","Доза в SiO₂","Гр")+input("retained","Доля захвата","0…1"):"")+
   (isPhoton?input("fano","Фактор Фано","0…1")+input("readNoise","Шум чтения RMS","e⁻"):"")+
   '</div></details><div role="alert" id="radError"></div></form>';
 const geometry="Один импульс или пара и одна падающая частица. Координата z отсчитана от освещаемой поверхности. "+
   (r.p.type==="mos"&&r.p.stack==="soi"?"В КНИ учитывается пробег в Si, потери в скрытом оксиде пропущены. Сбор ограничен плёнкой. ":"")+
   (isPhoton?"Среднее энерговыделение первичного пучка в приближении локального поглощения.":"Прямолинейный пробег CSDA. Для электронов рассеяние может заметно уменьшить глубину.");
 const intro=card("Частица в кремнии",controls+note(geometry),badge("NIST · Si"));
 const nav='<div class="seg radTabs">'+modes+'</div>';
 metrics([["charge","Лазер · генерация",s.laserGenerated_fC,"фКл"],["bolt",source+" · генерация",s.generated_fC,"фКл"],
   ["layers","По числу пар",s.byGeneration,"част./имп."],["wave","По каналу сбора",s.byFeed,"част./имп."]]);
 const label=source+" · "+fmt(settings.energy,4)+" МэВ";
 const series=[graph("laser_pairs_um","Лазер"),graph("particle_pairs_um",label,"orange")];
 if(radiationMode==="depth"){
   const energy=card("Потери энергии",rows([
     [isPhoton?"Длина ослабления":"Пробег CSDA",isPhoton?s.attenuation_um:s.range_um,"мкм"],
     ...(!isPhoton?[["Электронная ЛПЭ на входе",s.LET_MeV_cm2_mg,"МэВ·см²/мг"]]:[]),
     ["В ионизацию Si",s.ion_MeV*1000,"кэВ"],
     [isPhoton?"Вне локального поглощения":settings.species==="electron"?"Радиационные потери":"Ядерное торможение",s.other_MeV*1000,"кэВ"],
     ["Остаток на выходе",s.exit_MeV*1000,"кэВ"],["Невязка",s.energyError]]));
   const collected=card("Отклик области сбора",rows([
     ["Область L × W",fmt(r.p.L)+" × "+fmt(r.p.W),"мкм"],["Лазер · вход в канал",s.laserFeed_fC,"фКл"],
     ["Частица · вход в канал",s.feed_fC,"фКл"],["Лазер · первичный Q∞",s.laserTerminal_fC,"фКл"],
     ["Частица · первичный Q∞",s.terminal_fC,"фКл"]])+note("Q∞ использует время жизни и смещение стока модели МОП с уравнением Пуассона. Сопоставление по заряду не определяет число остаточных дефектов."));
   panel(intro+nav+twin(chart("radZ","Пары вдоль траектории",btn("radCSV","Профиль · CSV")),
     chart("radFeed","Отбор областью сбора"))+twin(energy,collected)+
     (isPhoton?card("Пик полного поглощения",rows([
        ["Вероятность первого взаимодействия",100*s.interaction,"%"],["Число пар при полной передаче энергии",s.photopeakPairs],
        ["Заряд при полном сборе",s.photopeak_fC,"фКл"],["Стандартное отклонение",s.sigma_e,"e⁻"],
        ["Ширина пика на полувысоте",s.FWHM_eV,"эВ"]])+
        note("Ширина условного пика учитывает фактор Фано и шум чтения. Вероятность взаимодействия включает рассеяние. Долю событий в фотопике эта модель не вычисляет.")):""));
   plot("radZ",result.profile,"z_um",series,{x:"z, мкм",y:"пар/мкм",log:true});
   const focus=result.profile.filter(v=>v.x_um<Math.min(r.g.back*1e6,6*r.p.photoDepth)).sort((a,b)=>a.x_um-b.x_um);
   const collectionProfile=focus.length>1?focus:[...result.profile].sort((a,b)=>a.x_um-b.x_um);
   plot("radFeed",collectionProfile,"x_um",[graph("laser_feed_um","Лазер"),graph("particle_feed_um",label,"orange")],{x:"От затвора, мкм",y:"пар/мкм"});
   $("radCSV").onclick=()=>downloadSheet(result.profile,"track");
 }else if(radiationMode==="signal"){
   panel(intro+nav+twin(chart("ramoTrace","Ток по Шокли — Рамо",btn("radCSV","Ток · CSV")),
     card("Плоский чувствительный слой",rows([
       ["Толщина",s.depth_um,"мкм"],["Лазер · начальный заряд",s.laserSlab_fC,"фКл"],
       ["Частица · начальный заряд",s.slab_fC,"фКл"],["Лазер · наведено",s.laserRamo_fC,"фКл"],
       ["Частица · наведено",s.ramo_fC,"фКл"],["Эквивалент по интегралу",s.byRamo,"част./имп."]])+
       note("Импульсный отклик идеального плоского датчика с заданными скоростями дрейфа. Генерация считается мгновенной. Ток стока с реальной длительностью лазера доступен во вкладке «Отклик»."))));
   plot("ramoTrace",result.trace,"t_ps",[graph("laser_mA","Лазер"),graph("particle_mA",label,"orange")],{x:"Время, пс",y:"I, мА"});
   $("radCSV").onclick=()=>downloadSheet(result.trace,"ramo");
 }else if(radiationMode==="dose"){
   panel(intro+nav+twin(card("Равномерное облучение",rows([
     ["Флюенс",s.fluence_cm2,"см⁻²"],["Путь в Si",s.silicon_um,"мкм"],
     ["Ионизационная доза в Si",s.meanIonDose_Gy,"Гр"],["Заряд на входе в канал",s.uniformFeed_fC,"фКл"]])+
     note("Однородный поток, нормальное падение и линейное сложение зарядов. Для фотонов принято локальное поглощение переданной энергии.")),
     card("Совпадение по заряду",rows([
       ["Толщина чувствительного слоя",s.depth_um,"мкм"],
       ["Лазер · эквивалентная ЛПЭ",s.laserLET_MeV_cm2_mg,"МэВ·см²/мг"],
       ["Лазер · вход в канал",s.laserFeed_fC,"фКл"],["Требуемый флюенс",s.matchingFluence_cm2,"см⁻²"],
       ["Соответствующая доза в Si",s.matchingDose_Gy,"Гр"],["Оптическая энергия под затвором",s.optical_J_kg,"Дж/кг"]])+
       note("Усреднение по столбику Si под площадкой L × W. Заряд в оксиде, смещения атомов и остаточные ловушки требуют отдельных измерений.")))+
     (mos?card("Заряд в оксиде · независимое задание дозы",rows([
       ["Доза в SiO₂",s.oxideDose_Gy,"Гр"],["Пар в оксиде",s.oxidePairs_cm2,"см⁻²"],
       ["Остаточные дырки",s.trapped_cm2,"см⁻²"],["Сдвиг плоских зон",s.oxideShift_mV,"мВ"]])+
       note("Задайте дозу и долю захвата в раскрывающемся блоке. Для SiO₂ принято 17 эВ/пару, 2,2 г/см³. Учитывается положение заряда в диэлектрике. Кнопка заменит ΔNox в параметрах МОП. Пересчитайте ВАХ, чтобы применить изменение.")+
       (r.p.mosModel==="poisson"?btn("oxideToMOS","Перенести ΔNox в МОП"):"")):""));
   if($("oxideToMOS"))$("oxideToMOS").onclick=()=>{
     if(dirty||s.trapped_cm2>L.limits.deltaOx[1]){
       $("radError").textContent=dirty?"Сначала рассчитайте изменённые параметры.":"Заряд превышает диапазон модели МОП.";
       return;
     }
     draft.deltaOx=s.trapped_cm2;fields(false);changed();
     $("oxideToMOS").textContent="Перенесено · пересчитайте ВАХ";
   };
 }else if(radiationMode==="emission"){
   const why={calibration:"Для абсолютного тока укажите измеренный выход на один падающий фотон при опорном пике I₀.",
     field:"Нижняя оценка параметра Келдыша меньше 3. Степенной закон не применяется.",
     shape:"Требуются гауссовы пучок и огибающие.",dark:"Нет падающей энергии.",
     saturation:"Степенная экстраполяция нарушила ограничение по энергии."};
   panel(intro+nav+twin(card("Внутренний фотоэффект",rows([
     ["Энергия фотона",s.photon_eV,"эВ"],["Минимум для щели Si",s.bandOrder,"фот."],
     ["Однофотонные пары",s.linearPairs],["Двухфотонные пары",s.twoPairs],
     ["Ударная ионизация",s.secondary],["Пар на падающий фотон",s.quantumYield],
     ["Первичный заряд / энергия",s.responsivity,"А/Вт"]])+note("Поглощение на свободных носителях нагревает электронную подсистему. Число пар учитывает выбранную в модели долю ударной ионизации.")),
     card("Пороговые оценки",rows([
       ["Si → SiO₂ из валентной зоны",s.oxideOrder,"фот."],["Снижение барьера в вакууме",s.lowering_eV,"эВ"],
       ["Выход в вакуум",s.vacuumOrder,"фот."],["Избыток энергии",s.photoelectron_eV,"эВ"],
       ["Масштаб a₀ в вакууме",s.a0],["Пондеромоторная энергия",s.ponderomotive_eV,"эВ"]])+
       note("Оценка a₀ дана для номинальной перетяжки в вакууме и более интенсивного плеча. Энергетическая граница задана барьерами. Ток эмиссии зависит от поверхности, локального поля и измеренного квантового выхода. Для закрытого затвора выход в вакуум служит отдельным контрольным примером.")))+
     card("Отдельный открытый фотокатод",rows([
       ["Нижняя оценка γ",s.surfaceGammaLower],["Отношение выходов η / η₀",s.emissionMoment],
       ["Выход при заданном импульсе",s.externalQE,"e⁻/фот."],["Электроны на импульс или пару",s.emittedElectrons],
       ["Заряд в вакууме",s.emitted_fC,"фКл"],["Средний ток",s.average_A,"А"]])+
       note((why[s.emissionLimit]||"Используется введённая калибровка.")+" Параметры катода задаются в раскрывающемся блоке. Для гауссовых импульсов учитывается перекрытие интенсивностей. Калибровка применима при той же длине волны, поверхности и вытягивающем поле.")));

 }else{
   panel(intro+nav+chart("chargeScan","Поперечное сканирование",btn("scanSource","Рассчитать · WebGPU / CPU"),
     "65 536 выборок на источник с диффузией до электрода. Здесь меняется смещение относительно центра затвора. По оси ординат отложен заряд, поступивший в канал сбора.")+
     '<div id="scanStatus" role="status"></div>');
   $("scanSource").onclick=async()=>{
     const button=$("scanSource"),info=$("scanStatus");
     button.disabled=true;info.textContent="Вычисление профиля…";
     try{
       const input=ChargeScan.sample(r,result,settings);
       const output=await ChargeScan.scan(input);
       if(!button.isConnected)return;
       info.textContent=output.backend+" · "+output.rows.length+" положений"+(output.reason?" · аппаратное ускорение недоступно":"");
       plot("chargeScan",output.rows,"offset_um",[graph("laser_fC","Лазер"),graph("particle_fC",label,"orange")],{x:"Смещение, мкм",y:"Q, фКл"});
       button.textContent="Скан · CSV";button.onclick=()=>downloadSheet(output.rows,"scan");
     }catch(error){info.textContent=error.message}
     finally{button.disabled=false}
   };
 }
 document.querySelectorAll("[data-rad-mode]").forEach(button=>{
   button.onclick=()=>{radiationMode=button.dataset.radMode;draw()};
 });
 $("radForm").querySelector("details").ontoggle=event=>{radAdvanced=event.target.open};
 $("radSpecies").onchange=event=>{
   const name=event.target.value,field=document.querySelector('[data-rad="energy"]');
   [field.min,field.max]=Radiation.bounds(name);
   field.value=incidentEnergy[name];
   $("radForm").requestSubmit();
 };
 $("radForm").onsubmit=event=>{
   event.preventDefault();
   const next={...radiationSettings,species:$("radSpecies").value};
   for(const field of document.querySelectorAll("[data-rad]"))next[field.dataset.rad]=field.valueAsNumber;
   try{radiationSettings=Radiation.validate(next);draw()}
   catch(error){$("radError").textContent=error.message}
 };
}
