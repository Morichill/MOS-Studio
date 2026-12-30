"use strict";
const L=Laser,D=Device,X=Experiment;
const examples={wangPupil:"Wang 2025 · зрачок и чирп, +20 пс",wangFull:"Wang 2025 · единая область от поверхности",wangSurface:"Wang 2025 · от поверхности до фокуса",wangCausal:"Wang 2025 · двунаправленная накачка",wangConverge:"Wang 2025 · сетка и встречное поле",fastFreeze:"Si · аморфизация и зонд",wangMotion:"Wang 2025 · кинетика Si",wangFront:"Wang 2025 · проверка провала",meltCycle:"Si · плавление и остывание",mosPair:"МОП · два фокуса A + B",wangPair:"Wang 2025 · граница модели",mos1550:"МОП · КНИ, 1550 нм",mosVolume:"МОП · объём Si, 800 фс",mosInterface:"МОП · дефекты границы",power:"IGBT · 3300 В, SRH + FS",buried:"IGBT · фокус в базе, 200 фс",mos:"МОП · КНИ, 532 нм",ring:"МОП · кольцо, 10 пс",nano:"МОП · нагрев, 10 нс",sheet:"МОП · заданный слой",gan:"GaN · УФ, 355 нм",tpa:"GaN · два фотона, 600 нм",gaas:"GaAs · ближний ИК, 800 нм",pulseTrain:"GaAs · 20 импульсов",igbt:"IGBT · без новых центров"};
const choices={shape:{gauss:"Гаусс",ring:"Кольцо LG₀¹",inverse:"Антигаусс · диск",flat:"Плоский диск",super:"Супергаусс"},pulse:{pair:"Два фокуса A + B",satellite:"Гаусс и спутник",gauss:"Гаусс",rect:"Прямоугольник",sech:"sech²",double:"Пара гауссовых"},
 input:{energy:"Энергия импульса",peak:"Пиковая мощность",average:"Средняя мощность",fluence:"Пиковый флюенс в перетяжке"},
 source:{front:"От затвора",back:"С тыла"},focusMode:{waist:"Радиус w₀",na:"Апертура NA"},stack:{soi:"Кремний на изоляторе",bulk:"Объёмный кремний"},
 recombBase:{srh:"SRH и слой",abc:"SRH, слой, B и Оже при p ≈ n"},
 pumpLaunch:{focus:"Из фокальной плоскости",surface:"Угловой спектр на поверхности"},
 pumpPade:{true:"Паде [2/2] · четвёртый порядок",false:"Кранк — Николсон · второй порядок"},
 pumpRadial4:{true:"Поправка дисперсии внешних колец",false:"Стандартная разность"},
 fullPump:{true:"Единая область от поверхности",false:"Двунаправленное окно вокруг фокусов"},
 surfacePump:{true:"От поверхности кремния",false:"Заданный угловой спектр на порте"},
 vectorPump:{true:"Круговая, три гармоники",false:"Скалярное поле"},pumpAdapt:{true:"Сгущение по предварительному полю",false:"Сгущение около фокусов"},
 epLaw:{fixed:"Постоянное τₑₚ",density:"Замедление τₑₚ(n)"},
 emWave:{causal:"Двунаправленная накачка во времени",iterated:"Самосогласованные E± по столбцам",two:"E± и нелинейное поле",linear:"E± только в линейной оптике",forward:"Без обратной волны"},
 frontModel:{kinetic:"Кинетика a-Si и волны",off:"Исходная модель 2.3",reflect:"Только отражение",heat:"Фазы без отражения",coupled:"Отражение и фазы"},
 meltOptics:{liquid:"С учётом расплава",solid:"Как у кристалла"},
 pairLaw:{wang:"Друде + распад по Wang",abc:"Коэффициенты A, B, C"},
 propagation:{rays:"Заданный пучок",wave:"Волна · Керр и плазма"},
 mosModel:{compact:"Компактная · 2.1",poisson:"Пуассон и ток канала"},
 bodyMode:{tied:"С контактом",floating:"Плавающее"},
 solver:{fv:"Нелинейная · SRH + FS",classic:"Линейная · версия 2.0"},
 damage:{yield:"Выход центров на пару",addedRate:"Слой Δ(1/τ) · IGBT",off:"Без новых центров",dose:"По поглощённой энергии",thermal:"Термическая активация",manual:"Заданный гауссов слой",measured:"Профиль из CSV"},
 quality:{1:"1 · обзор",2:"2 · стандарт",3:"3 · подробно"}};
let current=null,draft,worker,task,reference=null,scan=null,mc=null,gridTest=null,filePurpose,tab="silicon",side="device",example="mos1550",dirty=false,timeIdx=0,unitMode={},shownError=false;
const opts=(obj,value)=>Object.entries(obj).map(([v,t])=>'<option value="'+v+'" '+(String(value)===v?'selected':'')+'>'+t+'</option>').join("");
const units={width:{"фс":.001,"пс":1,"нс":1000},energy:{"пДж":.001,"нДж":1,"мкДж":1000}};
units.widthB=units.width;units.energyB=units.energy;
function autoUnits(){unitMode={widthB:draft.widthB<1?"фс":draft.widthB>=1000?"нс":"пс",energyB:draft.energyB<1?"пДж":draft.energyB>=1000?"мкДж":"нДж",width:draft.width<1?"фс":draft.width>=1000?"нс":"пс",energy:draft.energy<1?"пДж":draft.energy>=1000?"мкДж":"нДж"}}
const duration=t=>Math.abs(t)<1&&t!==0?fmt(t*1e3,4)+" фс":Math.abs(t)<1000?fmt(t,4)+" пс":fmt(t/1000,4)+" нс";
const unitFactor=k=>units[k]?.[unitMode[k]]??1;
function displayInput(x){return (Math.abs(x)>=1e6||Math.abs(x)>0&&Math.abs(x)<.0001)?Number(x.toPrecision(12)).toExponential().replace("e+","e"):Number(x.toPrecision(13))}
function fields(reset=false){
 const p=draft,pair=p.pulse==="pair",wang=pair&&p.pairLaw==="wang",is=p.type==="igbt",het=p.type==="gan"||p.type==="gaas",mu="см²/В·с",N="см⁻³",um="мкм",sig="см²",nm="нм",vol="Дж/см³";
 const old=Array.from($("fields").querySelectorAll("details[open]"),e=>e.dataset.title);
 const group=(name,i,fields,show=true)=>'<details data-title="'+name+'" '+((reset?show:old.includes(name))?'open':'')+'><summary>'+icon(i)+name+'</summary><div class="fields">'+fields+'</div></details>';
 const hint=s=>'<div class="wide hint">'+s+'</div>';
 const sel=(k,t,wide=true)=>'<label class="'+(wide?'wide':'')+'">'+t+'<select data-param="'+k+'">'+opts(k==="pulse"&&p.type!=="mos"?Object.fromEntries(Object.entries(choices.pulse).filter(([a])=>a!=="pair")):k==="damage"&&!(is&&p.solver==="fv")?Object.fromEntries(Object.entries(choices[k]).filter(([a])=>a!=="addedRate")):choices[k],p[k])+'</select></label>';
 const num=(k,t,u="",wide=false)=>{
  const f=unitFactor(k),[a,b]=L.limits[k];
  const unit=units[k]?'<select data-unit="'+k+'" aria-label="Единицы">'+opts(Object.fromEntries(Object.keys(units[k]).map(v=>[v,v])),unitMode[k])+'</select>':'<span>'+u+'</span>';
  return '<label title="'+k+' ∈ ['+a/f+' … '+b/f+']" class="'+(wide?'wide':'')+'"><span class="fTitle">'+t+'</span><div class="field"><input inputmode="decimal" autocomplete="off" type="text" data-param="'+k+'" value="'+(Number.isFinite(p[k])?displayInput(p[k]/f):'')+'">'+unit+'</div></label>';
 };
 let html="";
 if(side==="laser"){
  const power={energy:["energy","Энергия E"],peak:["peakPower","Пик P","Вт"],average:["avgPower","Средняя P","мВт"],fluence:["fluence","Флюенс F","Дж/см²"]}[p.input];
  html=(pair?group("Два фокуса","wave",sel("pulse","Во времени")+num("delayB","Задержка B − A","пс")+num("lambda","Длина волны",nm)+hint("Положительная задержка означает, что A приходит первым. Энергии задаются до входных потерь. Отдельный импульс можно выключить нулевой энергией."))+
   group("A · первый канал","sun",num("energy","Энергия A")+num("width","FWHM A")+num("focus","Фокус A",um)+sel("focusMode","Задать A через",false)+(p.focusMode==="na"?num("na","Апертура A"):num("waist","Радиус A",um)))+
   group("B · второй канал","sun",num("energyB","Энергия B")+num("widthB","FWHM B")+num("focusB","Фокус B",um)+num("waistB","Радиус B",um))+
   group("Общая оптика","layers",sel("source","Вход",false)+num("rep","Частота пар","МГц")+sel("shape","Профиль",false)+(p.shape==="super"?num("order","Порядок m"):"")+num("m2","Фактор M²")+sel("propagation","Распространение")+(p.propagation==="wave"?num("kerr","Керр n₂","см²/Вт",true):"")+num("trans","Пропускание","0…1")+hint("Оба фокуса отсчитываются от освещаемой поверхности. Волновой режим требует гауссовой формы, M² = 1 и λ ≥ 1200 нм."))+
   (p.fullPump&&p.frontModel==="kinetic"&&p.emWave==="causal"?group("Зрачок и чирп","wave",
     num("collarA","Компенсация границы A","доля")+num("collarB","Компенсация границы B","доля")+
     num("sphericalA","Остаток ρ⁴, A","волн")+num("sphericalB","Остаток ρ⁴, B","волн")+
     num("chirpA","Чирп C, A")+num("chirpB","Чирп C, B")+
     hint("Доля 1 полностью компенсирует сферическую аберрацию плоской границы. FWHM задаётся после растяжения. Отрицательный C соответствует отрицательной GDD.")):"")+
   group("Плазма между пиками","bolt",sel("pairLaw","Оптика и распад")+(wang?num("gammaPair","Распад γ","см³/с")+num("ionShare","Доля на ионизацию","0…1")+hint("γ по рис. S4-1. Эта модель заменяет оптические A, B, C и σ свободных носителей. Эффективность вторичной ионизации — параметр сценария."):""))+
   (wang?group("Фронт и фазы","layers",sel("frontModel","Расчёт в объёмном Si")+(["coupled","heat","kinetic"].includes(p.frontModel)?sel("meltOptics","Оптика при плавлении"):"")+hint("1200…1600 нм, T₀ ≥ 298 К. Для плавления используется энтальпия Si по NIST вместо заданной теплоёмкости.")):"")+
   (wang&&p.frontModel==="kinetic"?group("Энергия и волны","wave",sel("emWave","Поле накачки")+sel("epLaw","Обмен с решёткой")+(p.epLaw==="density"?hint("От τₑₚ до 3τₑₚ при n = 2…4·10²⁰ см⁻³. Для проверки по Swain задайте τₑₚ = 0,4 пс в расчёте."):"")+num("hotD","Перенос Dᴇ","см²/с")+num("hotV","Масштаб vᴇ","мкм/пс")+(p.emWave==="causal"?sel("fullPump","Оптическая область")+(p.fullPump?num("outerGridR","Доп. сгущение внешних колец","×")+num("pumpDiffraction","Подшаги дифракции длинного звена")+sel("pumpLaunch","Задание входного поля")+sel("pumpPade","Дифракция вдоль z")+sel("pumpRadial4","Радиальная дифракция")+hint("Внешний шаг делится на произведение множителей по r и для внешних колец."):"")+num("pumpSpan",p.fullPump?"Запас после фокуса":"Запас до портов",um)+num("pumpRadius",p.fullPump?"Запас радиуса за конусом":"Радиус области",um)+num("pupilNA","Апертура зрачка")+sel("vectorPump","Поляризация")+(!p.fullPump?sel("surfacePump","Входное поле")+(p.surfacePump?num("inletMesh","Сгущение до порта","×"):""):""):num("probeTime","Пик зонда","пс")+num("probeSpan","Длина окна",um)+hint("Зонд 80 фс. Положение z, r и время обмена τₑₚ задаются в настройках расчёта.")))+
    group("Рост и закалка","layers",num("vCrit","Скорость vс","м/с")+num("phasePower","Показатель m")+num("speLength","Длина роста",nm,true)+hint("Параметры кинетики заданы как сценарий. Изменение порогов ниже не влияет на фазовые доли.")):"")+
   group("Проверка порога","curve",num("thBare","Без A","нДж")+num("thSeed","С плазмой","нДж")+num("siteMix","Перекрытие χ","0…1",true)+hint("Только для вкладки «Подавление». Оптические пороги для B. Исходные оценки по рис. 2b Wang.")):
   group("Импульс","wave",num("lambda","Длина волны",nm)+num("width","Ширина FWHM")+
   sel("pulse","Во времени",false)+sel("shape","В пространстве",false)+(p.shape==="super"?num("order","Порядок m"):"")+(p.pulse==="double"?num("separation","Разнос","× FWHM"):"")+
   (p.pulse==="satellite"?num("satWidth","Спутник","пс")+num("satDelay","Сдвиг","пс")+num("satContrast","Пик спутника / основной","",true)+hint("Отрицательное время задаёт предымпульс. Энергия распределяется между двумя гауссовыми импульсами."): "")+
   sel("input","Способ задания энергии")+num(...power)+num("rep","Частота","МГц")+hint("200 фс — 10 нс. Энергия до потерь. Для пары задаётся ширина каждого пика и общая энергия."))+
   group("Фокусировка","sun",(!het?sel("propagation","Распространение")+(p.propagation==="wave"?num("kerr","Керр n₂","см²/Вт",true)+hint("Гаусс с M² = 1. Дифракция, эффект Керра и плазменная расфокусировка при λ ≥ 1200 нм."):""):"")+sel("source","Вход",false)+num("focus","Глубина z𝒇",um)+sel("focusMode","Задать через",false)+(p.focusMode==="na"?num("na","Апертура NA"):num("waist","Радиус w₀",um))+num("m2","Фактор M²")+num("trans","Пропускание","0…1")+hint("Глубина z отсчитывается от освещённой грани. Для гаусса w₀ соответствует уровню 1/e².")))+
   group("Поглощение и отражение","eye",num("reflect","Отражение R")+num("alpha","Межзонное α","см⁻¹")+num("beta","Два фотона β","см/ГВт")+num("parasitic","Потери αₚ","см⁻¹")+(wang?"":num("fca","Свободные носители σ",sig,true))+hint("−1 для R, α или β включает автоматический выбор. β задан приближённо. Значения и формулы приведены на вкладке «Пучок» и в отчёте."),false);
 }
 if(side==="device"){
  html=group("Геометрия","layers",(p.type==="mos"?sel("mosModel","Модель канала")+sel("stack","Структура")+(p.stack==="soi"?num("film","Плёнка Si",nm)+num("box","SiO₂ (BOX)",nm):""):"")+
   num("depth","Толщина",um)+num("activeR","Радиус сбора",um)+num("offset","Смещение",um)+num("gateDepth","Вес затвора",nm)+(is?"":num("L","Длина L",um)+num("W","Ширина W",um))+
   hint(p.type==="mos"&&p.mosModel==="poisson"?"Сбор и профиль Nₜ вычисляются под прямоугольником L × W. Смещение вдоль канала. Круг задаёт зонд температуры и заполнения ловушек.":"Радиус и смещение задают круг усреднения относительно оси пучка. Вес затвора убывает в e раз на указанной длине."))+
   group(het?"Барьер и 2DEG":"Электростатика МОП","charge",(het?num("barrier","Барьер",nm)+num("epsBar","ε барьера")+num("ns","Плотность nₛ","см⁻²")+num("quantum","Центроид",nm):
   num("tox","Оксид",nm)+num("kox","ε оксида")+num("NA","Акцепторы",N)+num("work","ΔΦₘₛ","В")+num("qox","Qₒₓ / q","см⁻²")+num("vsb","U подложки","В"))+num("vtTrim","Поправка Vₜ","В")+(p.type==="mos"&&p.mosModel==="poisson"?"":num("slope","Фактор n")))+
   (p.type==="mos"&&p.mosModel==="poisson"?group("Канал и фотосбор","curve",
     num("dit0","Dᵢₜ до","см⁻² эВ⁻¹",true)+num("fieldScale","Поле Eμ","МВ/см")+num("interfaceScale","Nμ","см⁻²")+
     num("collectionTime","Сбор τс","пс")+num("collectionBias","U сбора","В")+
     (p.stack==="soi"?num("backBias","Задний затвор","В",true)+sel("bodyMode","Тело КНИ")+(p.bodyMode==="floating"?num("bodyTime","Время дырок","пс")+num("bodyGain","Усиление"):""):"")+
     hint("Подвижность в разделе ниже задаётся при нулевом эффективном поле. Коэффициент сбора и глубина затухания определяют долю возбуждённых пар.")):"")+
   group("Смещение и развёртка","bolt",num("vg",is?"U ЗЭ":"U ЗИ","В")+num("vd",is?"U КЭ":"U СИ","В")+num("vgMin","Мин. затвор","В")+num("vgMax","Макс. затвор","В")+num("vdMax",is?"Макс. U КЭ":"Макс. U СИ","В"))+
   group("Проводимость","chip",num("mu","μ электронов",mu)+(is?"":num("mup","μ дырок",mu)+num("contact","Контакты","Ом·мм"))+num("vsat","Скорость vₛ","км/с")+num("tmob","Показатель T")+num("collection","Сбор","0…1")+num("photoDepth","Глубина сбора",um)+num("rc","Фильтр τRC","пс"),false)+
   (is?group("База и инжекция","grid",sel("solver","Перенос в базе")+num("driftStart","Начало x",um)+num("ND","Доноры",N)+num("bulkMu","μₙ базы",mu)+num("bulkMup","μₚ базы",mu)+num("jTest","Тест J","А/см²")+num("inj","Инжекция η")+(p.solver==="fv"?sel("recombBase","Рекомбинация в базе")+num("srhRatio","τₙ / τₚ")+num("fsWidth","Буфер FS",um)+num("fsDoping","Доноры FS",N)+num("fsTau","τₚ буфера","нс")+num("fsMob","μ в FS / μ базы","",true)+hint("При τₚ буфера = 0 время общее. Толщина базы равна толщине прибора без передней части и FS."):num("splitInj","Доля у эмиттера","0…1",true))+num("extract","S эмиттера","м/с")+num("offExtract","S при выкл.","м/с")+num("ron","Серия","мОм·см²")+num("vJ","Vⱼ при J=100","В")+num("gmArea","Коэффициент канала","А/(см²·В²)",true)):"");
 }
 if(side==="damage"){
  const active=["thermal","dose","yield"].includes(p.damage);
  html=group("Остаточные центры","layers",sel("damage","Механизм")+
   (p.damage==="addedRate"?num("layerStart","Начало x",um)+num("layerThickness","Толщина δ",um)+num("layerRate","Добавка Δ(1/τ)","с⁻¹",true)+hint("x от затвора. Меняется только рекомбинация в базе."):
    active?num("ceiling","Насыщение",N)+num("pulses","Импульсов")+num("retention","Сохранение")+num("rep","Частота","МГц")+
    (p.damage==="yield"?num("stableYield","Y · центров на пару","0…1",true)+hint("Условная эффективность сохранения активных центров. Ноль оставляет только обратимое возбуждение."):
    p.damage==="dose"?num("Us","Масштаб Uₛ",vol)+num("exponent","Степень m")+'<button class="wide smallbtn" type="button" id="fit">Подобрать Uₛ и m из CSV</button>'+hint("Колонки U (Дж/см³) и Nₜ (см⁻³) после одного импульса. Сначала задайте насыщение."):
    num("activation","Барьер Eₐ","эВ")+num("freq","Попытки ν","с⁻¹"))+hint("Модель требует калибровки. Между импульсами предполагается остывание."):
    p.damage==="manual"?num("manualZ","Центр x",um)+num("manualSigma","СКО σ",um)+num("manualN","Амплитуда",N,true)+hint("Координата x идёт от затвора. Профиль независим от света."):
    p.damage==="measured"?'<button type="button" class="wide smallbtn" id="profile">Загрузить CSV · '+p.profile.length+' точек</button>'+hint("Два столбца, x от затвора в мкм по возрастанию и Nₜ в см⁻³. Вне диапазона ноль."):hint("Остаётся только обратимый отклик и захват на существующих ловушках.")))+
   (p.type==="mos"&&p.mosModel==="poisson"?group("Граница Si / SiO₂","charge",num("deltaOx","ΔNₒₓ","см⁻²")+num("oxidePos","xₒₓ / tₒₓ","0…1")+num("deltaDit","ΔDᵢₜ","см⁻² эВ⁻¹",true)+hint("Независимые изменения после обработки. xₒₓ отсчитывается от Si к металлу. Знак ΔNₒₓ учитывается.")):"")+
   group("Связь с переносом","curve",num("scatter","N рассеяния",N)+num("charge","Заряд / q")+num("sigma","Сечение σᵣ",sig)+num("thvel","Тепловая v","см/с")+hint("При Nₜ = N рассеяния локальная подвижность уменьшается вдвое. Знак заряда определяет направление сдвига порога."))+
   group("Исходные ловушки","clock",num("trapSheet","Плотность","см⁻²")+num("capture","Захват σ",sig)+num("emit","Эмиссия τ","пс")+num("trapSign","Заряд / q")+hint("Заполнение изменяет потенциал затвора во время импульса. Центры этого раздела не добавляются к остаточным."));
 }
 if(side==="sim"){
  html=(p.pulse==="pair"&&p.frontModel==="kinetic"?group("Разрешение и полевое уравнение","grid",
    num("gridZ","Сгущение около фокусов по z","×")+num("gridR","Сгущение по r","×")+
    num("gridT","Сгущение времени среды","×")+(p.emWave==="causal"?num("opticalTicks","Сгущение времени поля","×"):"")+(p.propagation==="wave"?num("waveWindow","Радиус волновой области","×"):"")+
    (p.emWave==="causal"?sel("pumpAdapt","Адаптивная сетка")+(p.pumpAdapt?num("adaptPhase","Порог сгущения","рад"):"")+hint("По z доступны множители от 1 до 4. Для адаптивного режима выполняется предварительный расчёт. Нуль времени задан на входном порту."):"")+
    (p.emWave==="iterated"?num("pumpTol","Допуск итераций", "рад / опт. толщина",true):"")+
    hint("Для проверки сходимости меняйте один множитель за расчёт. Осевое сгущение делит исходные ячейки в пределах 12 Zᵣ от каждого фокуса.")):"")+
   group("Численный эксперимент","grid",sel("quality","Разрешение сетки")+num("probeZ","Зонд z",um)+num("probeR","Зонд r",um)+num("delay","Срез ВАХ","пс")+num("tail","После света","пс")+hint("Зонд задаёт, где измерять n(t) и T(t). Нуль времени соответствует центру импульса A для пары."))+
   group("Перенос и рекомбинация","wave",num("D","Диффузия D","см²/с")+num("tau","Время τ₀","нс")+(wang?hint("τ₀ применяется к фотосбору. Для оптической плазмы задан квадратичный распад в разделе «Лазер»."):num("B","Коэф. B","см³/с")+num("auger","Оже C","см⁶/с")+num("radEscape","Выход излучения B","0…1",true)))+
   group("Релаксация и тепло","sun",num("T0","Начальная T","К")+num("ep","Время τₑₚ","пс")+num("K","Проводимость","Вт/м·К")+num("Cvol","Теплоёмкость","Дж/см³·К")+num("heatSink","Теплоотвод на тыле","МВт/м²·К",true));
 }
 $("fields").innerHTML=html;
 document.querySelectorAll("[data-side]").forEach(v=>v.classList.toggle("active",v.dataset.side===side));
 if(reset)$("inputs").scrollTop=0;
}


let toastTimer;
function notify(msg){clearTimeout(toastTimer);$("toast").textContent=msg;toastTimer=setTimeout(()=>$("toast").textContent="",4500)}
function modal(title,html){$("modalTitle").textContent=title;$("modalBody").innerHTML=html;$("dialog").showModal()}
function fail(err){
 $("error").textContent=err.message||String(err);
 notify(err.message||String(err));
}
function exportBlob(name,text,mime){
 const a=document.createElement("a");a.download=name;a.href=URL.createObjectURL(new Blob([text],{type:mime}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);
}
function downloadSheet(rows,name){if(!rows?.length)return notify("Сначала выполните расчёт.");exportBlob("MOS2-"+current.p.type+"-"+name+".csv","\ufeff"+X.csv(rows,true),"text/csv;charset=utf-8")}
function workerLoop(){
 self.onmessage=({data:{kind,p,entries,count,seed}})=>{
  try{
   const X=Experiment;
   const report=(prefix="")=>(part,u)=>postMessage({progress:prefix+part+(u==null?" · остывание":" "+Math.floor(100*u)+" %")});
   if(kind==="run"){
     const r=X.run(p,report());
     delete r.b.radius;delete r.g.swap;delete r.dev;
     postMessage({result:r});
   }else if(kind==="pairControls")postMessage({result:X.pairControls(p,i=>postMessage({progress:i+" / 2"}))});
   else if(kind==="mc")postMessage({result:X.mcCheck(p,count,seed)});
   else{
     const rows=[];
     for(let v of entries){
       rows.push({value:v.value,...(v.second!=null?{second:v.second}:{}),...X.summary(X.run(v.p,report((rows.length+1)+" / "+entries.length+" · ")))});
       postMessage({progress:rows.length+" / "+entries.length});
     }
     postMessage({result:rows});
   }
  }catch(e){postMessage({error:e.message})}
 };
}
function stopWork(){
 worker?.terminate();worker=null;task=null;
 $("running").hidden=true;$("run").hidden=false;$("cancel").hidden=true;
 document.querySelectorAll("[data-job]").forEach(v=>v.disabled=false);
}
const workerURL=URL.createObjectURL(new Blob([$("engine").textContent,"\n("+workerLoop.toString()+")();"],{type:"text/javascript"}));
function runJob(job,done){
 stopWork();$("error").textContent="";
 const t0=performance.now(),pool=[];
 const group={terminate:()=>pool.forEach(w=>w.terminate())};
 worker=group;task=job.kind;
 const entries=job.entries;
 const heavy=entries?.some(v=>v.p.emWave==="causal"&&v.p.frontModel==="kinetic");
 const capacity=heavy?1:Math.min(4,Math.max(1,(navigator.hardwareConcurrency||2)-1));
 const lanes=entries?Math.min(capacity,entries.length):1;
 const results=[];
 let completed=0,next=0;
 function finish(result,error){
   if(worker!==group)return;
   stopWork();
   if(error)return fail(error);
   try{done(result,performance.now()-t0)}catch(e){console.error(e);fail(e)}
 }
 function dispatch(w){
   const index=next++;
   w.onmessage=({data})=>{
     if(worker!==group)return;
     if(data.error)return finish(null,Error(data.error));
     if(data.progress){
       const progress=lanes===1?data.progress:completed+" / "+entries.length;
       $("cancel").textContent="Остановить · "+progress;
       return;
     }
     if(lanes===1)return finish(data.result);
     results[index]=data.result[0];
     completed++;
     if(completed===entries.length)return finish(results);
     if(next<entries.length)dispatch(w);
   };
   w.postMessage(lanes===1?job:{kind:job.kind,entries:[entries[index]]});
 }
 $("running").hidden=false;$("run").hidden=true;$("cancel").hidden=false;$("cancel").textContent="Остановить";
 document.querySelectorAll("[data-job]").forEach(v=>v.disabled=true);
 if(!lanes)return finish([]);
 try{
   for(let i=0;i<lanes;i++){
     const w=new Worker(workerURL);
     pool.push(w);
     w.onerror=e=>finish(null,Error(e.message||"Не удалось запустить локальное вычисление."));
     dispatch(w);
   }
 }catch(error){finish(null,error)}
}
function calculate(keepScan=false){
 try{
   L.validate(draft);
   runJob({kind:"run",p:draft},(r,ms)=>{
     if(r.pair&&!current?.pair&&side==="laser")tab="beam";
     r.b=L.beam(r.p);r.dev=D.prepare(r);r.ms=ms;
     current=r;
     if(reference&&reference.p.type!==r.p.type)reference=null;
     if(!keepScan)scan=null;mc=null;gridTest=null;
     dirty=JSON.stringify(draft)!==JSON.stringify(r.p);
     timeIdx=r.tIndex;initView(r,keepScan);
     draw();$("main").scrollTop=0;
     if(innerWidth<=800&&!dirty)document.querySelector("aside").classList.add("folded");
   });
 }catch(e){fail(e)}
}
function openParams(p,ex="",keepScan=false){
 L.validate(p);
 draft=p;example=ex;autoUnits();
 $("device").value=p.type;$("example").value=ex;
 fields(true);changed();calculate(keepScan);
}
function changed(){
 dirty=true;$("error").textContent="";status();
}
function parseNum(str){return str.trim()===""?NaN:Number(str.trim().replace(",","."))}
function init(){
 document.querySelectorAll("[data-i]").forEach(v=>v.insertAdjacentHTML("afterbegin",icon(v.dataset.i)));
 $("device").innerHTML=opts(Object.fromEntries(Object.entries(L.devices).map(([k,v])=>[k,v.label])),"igbt");
 $("example").innerHTML='<option disabled value="">Свой набор параметров</option>'+opts(examples,example);
 $("device").onchange=e=>openParams(L.preset(e.target.value),e.target.value);
 $("example").onchange=e=>{if(["wangMotion","fastFreeze","wangConverge","wangCausal","wangSurface","wangFull","wangPupil"].includes(e.target.value)){side="laser";tab="beam";pairMode="motion"}if(["wangFront","meltCycle"].includes(e.target.value)){side="laser";tab="beam";pairMode=e.target.value==="wangFront"?"split":"front"}if(["mosPair","wangPair"].includes(e.target.value)){side="laser";tab="beam";pairMode="pulses"}if(["mos1550","mosInterface","mosVolume"].includes(e.target.value)){side="device";tab="silicon";siliconMode="mos"}if(e.target.value==="buried"){side="laser";tab="map"}if(e.target.value==="power"){side="device";labMode="profile";tab="lab"}openParams(L.preset(e.target.value),e.target.value)};
 $("reset").onclick=()=>openParams(L.preset(example||draft.type),example||draft.type);
 document.querySelector(".sectionhead").insertAdjacentHTML("afterbegin",'<button type="button" class="link" id="mobileparam">'+icon("sliders")+'Параметры</button>');
 $("mobileparam").onclick=()=>document.querySelector("aside").classList.toggle("folded");
 document.querySelectorAll("[data-side]").forEach(b=>b.onclick=()=>{side=b.dataset.side;fields(true)});
 document.querySelectorAll("[data-tab]").forEach(b=>b.onclick=()=>{if(current){tab=b.dataset.tab;draw();$("main").scrollTop=0}});
 $("fields").oninput=({target:v})=>{
   const k=v.dataset.param;if(!k||v.tagName!=="INPUT")return;
   const val=parseNum(v.value)*unitFactor(k);
   draft[k]=val;const [a,b]=L.limits[k];
   v.parentElement.classList.toggle("invalid",!(val>=a&&val<=b));
   changed();
 };
 $("fields").onchange=({target:v})=>{
   if(v.tagName!=="SELECT")return;
   const k=v.dataset.param,u=v.dataset.unit;
   if(u){unitMode[u]=v.value;fields();return}
   if(k==="pulse"&&v.value==="pair"){
     if(draft.input!=="energy")draft.energy=L.beam(draft).energy*1e9;
     draft.input="energy";side="laser";pairMode="pulses";draft.pulse="pair";autoUnits();fields(true);changed();return;
   }
   if(k){if((k==="pairLaw"&&v.value!=="wang")||(k==="stack"&&v.value!=="bulk"))draft.frontModel="off";if(k==="shape"&&v.value!=="gauss")draft.propagation="rays";if(k==="solver"&&v.value==="classic"&&draft.damage==="addedRate")draft.damage="off";draft[k]=k==="quality"?+v.value:["pumpAdapt","vectorPump","surfacePump","fullPump","pumpRadial4","pumpPade"].includes(k)?v.value==="true":v.value;fields();changed()}
 };
 $("fields").onclick=e=>{
   if(e.target.id==="profile"||e.target.id==="fit"){filePurpose=e.target.id;$("csvFile").click()}
 };
 $("form").onsubmit=e=>{e.preventDefault();calculate()};
 $("cancel").onclick=()=>{stopWork();notify("Вычисление остановлено.")};
 document.addEventListener("keydown",e=>{if(e.ctrlKey&&e.key==="Enter"&&!worker){e.preventDefault();calculate()}});
 $("pin").onclick=()=>{
  if(!current)return;
  reference=reference?null:current;
  notify(reference?"Расчёт закреплён. Измените условия и снова нажмите «Рассчитать».":"Сравнение отключено.");
  draw();
 };
 $("save").onclick=()=>{
  try{L.validate(draft);exportBlob("MOS2-"+draft.type+".json",JSON.stringify({format:"MOS-Studio/2",version:"2.16",params:draft,radiation:radiationSettings},null,2),"application/json")}
  catch(e){fail(e)}
 };
 $("download").onclick=()=>{if(current)downloadSheet(exportRows(),tab)};
 $("open").onclick=()=>$("openFile").click();
 for(let id of ["csvFile","openFile"])$(id).onchange=async e=>{
   const file=e.target.files[0];if(!file)return;e.target.value="";
   try{
    if(file.size>2e6)throw Error("Файл больше 2 МБ.");
    const str=await file.text();
    if(id==="openFile"){
     const v=JSON.parse(str);
     if(v.format!=="MOS-Studio/2"||!v.params||Object.keys(v.params).some(k=>!Object.hasOwn(L.defaults,k)))throw Error("Ожидается проект MOS Studio 2.");
     const imported=L.validate({...L.defaults,...v.params});
     radiationSettings=Radiation.validate({...Radiation.defaults,...v.radiation});
     customData=null;
     if(imported.pulse==="pair"){side="laser";tab="beam";pairMode=imported.frontModel==="kinetic"?"motion":"pulses"}
     openParams(imported);
    }else{
     const pairs=X.parsePairs(str);
     if(filePurpose==="fit"){
       const fit=X.fitDose(pairs,draft.ceiling);draft.Us=fit.Us;draft.exponent=fit.exponent;
       modal("Калибровка по "+pairs.length+" точкам",rows([["Uₛ",fit.Us,"Дж/см³"],["Степень m",fit.exponent],["СКО по Nₜ",fit.rmse,"см⁻³"]])+"<p>Метод наименьших квадратов в логарифмических координатах. Новые значения внесены в поля ввода. Для обновления графиков нажмите «Рассчитать».</p>");
     }else{
       L.validate({...draft,profile:pairs});draft.profile=pairs;notify("Принято точек профиля · "+pairs.length);
     }
     changed();fields();
    }
   }catch(e){fail(e)}
 };
 $("close").onclick=()=>$("dialog").close();
 $("help").onclick=()=>modal("MOS Studio 2 · краткая справка",[
   "Выберите прибор в верхней строке или готовый пример слева. Выбор заменит параметры целиком. Сохраните свой набор в JSON до переключения.",
   "Задайте лазер, размеры, смещения и режим дефектов. Наведите мышь на подпись для диапазона. Доступны точка, запятая и запись 1e17.",
   "Нажмите «Рассчитать». Цветная карта показывает осевое сечение. Щёлкните в точке для двух профилей. Зонд во времени задаётся отдельно на вкладке «Расчёт».",
   "Выберите момент в «Отклике» или в «ВАХ». «После» означает отдельное измерение после остывания при заданном распределении новых центров.",
   "Для модели 3300 В откройте «Калибровка». Там же доступны измерения на кремнии и перенос в заданный слой IGBT.",
   "«Сравнить» закрепляет предыдущую кривую для того же прибора. «Серии» исследуют один параметр, «Проверка» сверяет балансы, сетки и случайные траектории.",
   "CSV выгружает данные текущей вкладки. JSON хранит входные параметры, включая профиль. Весь расчёт выполняется на вашем компьютере."
 ].map((v,i)=>'<div class="step"><b>'+(i+1)+'</b><span>'+v+'</span></div>').join("")+'<div class="notice">Параметры дефектов в примерах иллюстративные. Прогноз изменения реального прибора требует калибровки.</div><a href="docs/Tutorial.pdf" target="_blank">Учебник</a> · <a href="docs/Physics.pdf" target="_blank">Физика и проверка модели</a>');
 openParams(L.preset(example),example);
}
init();

