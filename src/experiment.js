/* Experiments, error estimates, checks and exports. No external dependencies. */
(function(root){
"use strict";
const L=root.Laser||require("./physics.js"),D=root.Device||require("./device.js");
const {q,pi,vec,clip,sq}=L;
const localization=root.Localization||require("./localization.js");
// Finite-thickness, undepleted Gaussian limit. Integrate only active Si
// slabs (a transparent BOX contributes neither pairs nor optical path change).
function weakTPA({p,b,g,generated}){
 if(b.key!=="si"||!b.beta||b.alpha||p.shape!=="gauss"||p.pulse!=="gauss"||!b.eff||!b.energy)return null;
 const theta=z=>Math.atan((z-p.focus*1e-6)/b.zr);
 let length=0;
 for(let i=0;i<g.nz;i++)if(g.active[i])length+=b.zr*(theta(g.Z[i+1])-theta(g.Z[i]));
 const pairs=b.beta*(b.energy*b.eff)**2*Math.sqrt(2*Math.log(2)/pi)*length/(2*b.photon*pi*b.waist**2*p.width*1e-12);
 return {pairs,relative:generated/pairs-1,effective_um:1e6*length};
}
function warnings(r){
 const {p,b,peaks,g,electrical:e,check}=r,a=[];
 const warn=(code,text,severity=1)=>a.push({code,text,severity});
 if(Object.values(check).some(v=>v>1e-6))warn("balance","Невязка баланса выше 10⁻⁶. Не интерпретируйте этот расчёт.",3);
 if(p.type==="igbt"&&(!Number.isFinite(e.pre.Vce)||!Number.isFinite(e.post.Vce)))warn("vce","Заданный J выше предела канала при выбранном напряжении затвора. Падение напряжения, заряд и время спада для этой точки недоступны.",2);
 if(p.type==="igbt"){
  const low=Math.max(r.dev.initial.bulk.lowFraction,r.dev.final.bulk.lowFraction);
  if(p.solver==="fv"){
    const b=[r.dev.initial.bulk,r.dev.final.bulk];
    if(b.some(v=>v.check>1e-6||v.test.err>1e-6))warn("fv","Нарушен баланс дырочного тока в базе.",3);
    if(b.some(v=>v.nonmonotone))warn("branch","Немонотонная табличная ветвь базы. При неоднозначной ВАХ выбирается первое пересечение со стороны малых токов.",2);
    if(b.some(v=>v.test.maxField>5e3))warn("field","Градиент электронного квазиуровня выше 5 кВ/см. Проверьте насыщение скорости и квазинейтральность.",2);
    if(p.damage==="addedRate")warn("layer","Слой меняет только рекомбинацию в базе после воздействия. Его положение и локальная скорость заданы как сценарий.",1);
    warn("fvClass","Прямой режим IGBT. Класс 3300 В не означает расчёт пробоя. Проверка при J = 100 А/см² доступна во вкладке «Калибровка».");
  }else{
  if(low>.01)warn("injection","В "+(100*low).toFixed(1)+" % толщины базы или менее при тестовом J избыточная концентрация ниже легирования. Нарушено допущение высокой инжекции. Оценка UКЭ ненадёжна.",2);
  if(p.depth-p.driftStart>200)warn("thick","В толстой базе упрощённый перенос может сильно завысить падение напряжения. Сопоставьте с разделом о 3300 В в отчёте.",2);
  }
 }
 if(r.mos){
   const {pre:a,post:b}=r.mos;
   if(Math.max(a.worst,b.worst)>1e-7)warn("poisson","Нарушена нейтральность зарядов затвора, границы и Si.",3);
   if(r.collection.feed>0&&r.collection.feed<100)warn("count","В область сбора попадает в среднем менее 100 пар. Детерминированный ответ описывает среднее, флуктуации одного импульса могут быть велики.");
   if(p.L<.25)warn("short","Для малых длин канала становятся существенными DIBL, продольное поле и баллистический перенос.",2);
   if(p.stack==="bulk"&&p.depth*1e-6<2*r.dev.base.wdep)warn("substrate","Нижняя граница проходит вблизи области обеднения. Увеличьте толщину Si.",2);
   if(Math.max(a.peakN,b.peakN)>2.8e19)warn("degenerate","У верхнего предела развёртки проверьте вырождение и квантовое ограничение. Для n и p использована статистика Больцмана.");
   if(p.deltaDit||p.deltaOx)warn("interface","ΔNₒₓ и ΔDᵢₜ задают отдельный опыт после воздействия. Их значения не следуют из флюенса.");
   if(p.bodyMode==="floating"&&p.stack==="soi")warn("floating","Вклад плавающего тела оценён по временам и усилению из настроек. Сбор фотозаряда связан с оптическим расчётом в одном направлении.");
   if(r.collection.fast+r.collection.holes>Math.max(1,.02*r.collection.feed))warn("unsettled","К концу окна не весь сигнальный заряд релаксировал. Увеличьте время наблюдения.",2);
 }
 if(r.pair){
   const z=b.pair.B;
   if(z.na>b.n)warn("angleB","У пучка B апертура превышает показатель преломления.",3);
   else if(z.na>.65*b.n)warn("paraxialB","Проверьте параксиальное приближение для B.",2);
   if(p.focusB<0||p.focusB>p.depth)warn("outsideB","Фокус B вне образца. Учитывается распространение в пределах расчётной толщины.");
   if(Math.min(p.width,p.widthB)<=1&&p.width>1)warn("shortB","Для кратковременного отклика B существенна неравновесная кинетика носителей.");
   if(p.energy*p.energyB>0&&Math.abs(p.delayB)<Math.hypot(p.width,p.widthB))warn("coincident","Пики перекрываются. Складываются интенсивности, фаза и поляризация пары не моделируются. Граница записи по рис. 3e независимо проверяется в разделе «Подавление».",2);
   if(p.rep*1e-6*(b.pair.right-b.pair.left)>=1&&p.pulses>1)warn("pairPeriod","Следующая пара перекрывает текущее временное окно возбуждения.",3);
   if(p.pairLaw==="wang"&&p.frontModel==="off")warn("wang","Оптическая плазма следует квадратичному закону распада с эффективным γ. Друде и приближённая ионизация не описывают движущуюся отражающую границу. Применимость проверяйте по сеткам.");
   if(["manual","measured"].includes(p.damage))warn("fixedLayer","Заданный профиль Nₜ сохраняется при изменении пучков. Для зависимости от энергии выберите в «Дефектах» закон образования центров.");
 }
 if(r.phase.wave){
   if(r.phase.wave.edgeFraction>.005||r.phase.wave.maxPhaseStep>.4)warn("wave-grid","Волновой расчёт недоразрешён по радиусу или нелинейной фазе. Сравните сетки и уменьшите энергию.",3);
   if(p.type==="mos"&&p.stack==="soi")warn("box-optics","Для волны принята однородная дифракционная длина в Si. В BOX выключено поглощение, многолучевая интерференция не рассчитана.");
 }else if(Math.max(r.phase.kerr,r.phase.drude)>.5)warn("phase-path","Набег нелинейной фазы существенен. Для гауссова пучка в Si сравните с волновой моделью.",2);
 if(p.damage==="yield")warn("yield","Коэффициент Y требует независимых данных по активным центрам. Вероятность структурного изменения по микроскопии не задаёт Y.");
 if(b.alpha>0&&b.ev<b.m.gap)warn("tail","При подзонном однофотонном поглощении энергия пары ограничена энергией одного фотона для обоих каналов. Проверьте долю паразитного поглощения.",2);
 if(r.pair&&p.frontModel!=="off"&&!r.pair.causal)warn("front","Оптический профиль заморожен на шаге. Плоские слои не учитывают поперечное рассеяние обратной волны. Пороговая оценка выделена в отдельный опыт.",2);
 if(r.pair?.upstream){
   const u=r.pair.upstream;
   warn("surface-window","До левого порта используется однонаправленное распространение. Встречное поле регистрируется на порте.");
   if(u.phase>.4||u.edge>.02||u.maxDensity>1e26)warn("surface-grid","Предфокальный этап вышел за пределы по локальной фазе, краю или плотности. Сравните сетки и положение порта.",3);
 }
 if(r.pair?.causal){
   const m=r.pair.causal;
   m.window=localization.windowCheck(r.g,r.field.tMax);
   if(m.window.truncated)warn("heat-window","На выходе оптического окна осталось более 80 % пикового нагрева. Увеличьте размер окна и повторите расчёт. Положение пика и критерий записи ненадёжны.",3);
   warn("causal-window",m.full?"Двунаправленная накачка начинается у поверхности Si. Порты согласованы, повторное внутреннее отражение от поверхности отсутствует.":"Двунаправленная накачка рассчитана в локальном окне. Ввод задан угловым спектром, оптика за портами заменена согласованным Si.",2);
   if(m.iteration>.003)warn("causal-iteration","Изменение нелинейной фазы или оптической толщины за шаг материала выше 0,003. Проверьте сгущение по времени.",3);
   if(m.stored>1e-5*r.b.eff*r.b.energy&&m.stored>1e-20)warn("causal-tail","Оптическое поле осталось внутри окна к концу расчёта.",2);
   if(m.radial>.005*r.b.eff*r.b.energy&&m.radial>1e-20)warn("causal-edge","Более 0,5 % входной энергии ушло в радиальный поглотитель. Проверьте размер окна.",3);
 }
 if(r.pair?.iteration?.failed)warn("pump-iteration","Согласование встречного поля накачки не сошлось на части шагов. Числа формальны.",3);
 if(r.motion){
   if(p.epLaw==="density")warn("ep-range","Время обмена растёт от τₑₚ до 3τₑₚ в пределах 2…4·10²⁰ см⁻³. Вне интервала значение ограничено. Зависимость проверяется как гипотеза для объёмного Si.");
   warn("kinetics","Оценка a-Si зависит от кинетики фронта и времени охлаждения. Это отдельный структурный расчёт. В Nₜ и ВАХ доля a-Si автоматически не переносится.",2);
   if(r.signal.at(-1).liquidPeak>1e-6)warn("unfinished","В конце окна есть расплав. Увеличьте время наблюдения.",2);
   if(r.signal.at(-1).unresolved_um3>1e-12)warn("unresolved","Часть затвердевшего вещества осталась без классификации из-за нулевого градиента.",2);
   if(!r.em&&!r.pair?.causal)warn("probe-window","Зонд вне образца или вне окна наблюдения. Проверьте r, z, время и длительность наблюдения.",2);
 }
 if(r.fusion&&r.fusion.limitTime!==null)warn("hot-limit","Достигнут предел жидкой фазы (3505 К). Испарение, кавитация и движение вещества не решены. Числа после этого момента — диагностика.",3);
 else if(r.fusion&&r.fusion.maxVolume>0)warn("fusion","Достигнуто плавление. Доля затвердевшего вещества не даёт долю аморфной фазы или число ловушек. Электрический отклик требует калибровки.",2);
 else if(peaks.tMax.peak+p.T0>=b.m.warn)warn("phase",b.key==="gan"?"Температура вышла за выбранную область модели GaN. Декомпозиция не рассчитывается.":"Температура достигла области плавления. Фазовый переход и абляция не описаны. Результаты после нагрева недостоверны.",3);
 else if(peaks.tMax.peak>150)warn("heating","Нагрев выше 150 К. Нужны температурные зависимости оптики, теплопроводности и запрещённой зоны.",2);
 if(b.key==="si"&&p.lambda>=1200&&peaks.nMax.peak>=1e20)warn("critical",r.pair&&p.frontModel!=="off"?"Сильная ионизация Si. Локальная оптика, равновесные свойства и параксиальное приближение требуют независимой проверки.":"Сильная ионизация Si. Возмущительная поправка Друде, постоянные оптические параметры и отсутствие отражения от плазмы исключают количественный прогноз.",3);
 if(peaks.nMax.peak>1e19)warn("plasma","Плотность пар превышает 10¹⁹ см⁻³. Вырождение, экранирование, изменение отражения и плазменная расфокусировка могут изменить результат.",2);
 if(b.na>b.n)warn("angle","Указанная перетяжка требует NA выше показателя преломления. Параксиальная модель неприменима.",3);
 else if(b.na>.65*b.n)warn("paraxial","Велик угол сходимости. Уточните векторную дифракцию, рефракцию и сферическую аберрацию.",2);
 if(p.width<=1)warn("early","В начале субпикосекундного отклика существенна кинетика носителей. Температура решётки запаздывает, скорость дрейфа здесь квазистационарна.");
 if(p.focus>p.depth||p.focus<0)warn("outside","Геометрическая перетяжка вне расчётной области. Свет в области учитывается с расходимостью пучка.");
 if(p.beta>0&&2*b.ev<b.m.gap)warn("gap","Для межзонного перехода двух фотонов не хватает. Введённое β отключено.");
 if(b.energy>0&&b.eff>0&&!b.alpha&&!b.beta)warn("transparent","Нет межзонного источника в этом спектральном режиме. Многофотонные процессы порядка выше двух и оптическая ионизация ловушек исключены.",2);
 if((p.type==="gan"||p.type==="gaas")&&b.ev>b.m.gap)warn("barrier","Потери в барьере и металле заданы общим пропусканием. В оптическом расчёте сам барьер прозрачен.");
 if(b.key==="gan"&&p.lambda>990)warn("ganIndex","Вне таблицы GaN показатель преломления удерживается на последнем значении. Нужны собственные данные.");
 if(p.probeR*1e-6>g.rmax)warn("probe","Датчик расположен за радиальной границей. Выберите меньший r.",2);
 if(p.delay<r.signal[0].t||p.delay>r.signal.at(-1).t)warn("delay","Задержка вне расчётного окна. Для ВАХ взята ближайшая доступная точка.");
 if(p.pulses>1&&["dose","thermal","yield"].includes(p.damage)){
    if(1e6/p.rep<(b.pair?b.pair.right-b.pair.left:2*b.extent*p.width)+p.tail||r.signal.at(-1).Tmax>p.T0+2)
       warn("repetition","Для серии может быть значим накопленный нагрев. Расчёт серии переносит только центры между идентичными остывшими состояниями.",2);
 }
 if((p.input==="average"||p.pulses>1)&&p.width*p.rep>1e6)warn("overlap","Заданная ширина превышает период следования. Не применяйте расчёт изолированных импульсов.",3);
 if(["dose","thermal","yield"].includes(p.damage))warn("surrogate","Концентрация созданных центров зависит от заданной калибровки. Это сценарная оценка. Фокус не определяет глубину дефекта однозначно.");
 if(p.damage==="thermal"&&peaks.tMax.peak>0&&r.signal.at(-1).Tmax>p.T0+.05*peaks.tMax.peak)warn("cooling","Тепловой интеграл обрывается до остывания. Увеличьте время наблюдения и проверьте теплоотвод.",2);
 if(peaks.Nt.peak&&peaks.Nt.span>p.depth*.7)warn("broad","Полуширина охватывает большую часть области. Выделить локальный слой по позиции максимума нельзя.");
 if(p.damage==="measured"&&(p.profile[0][0]>0||p.profile.at(-1)[0]<p.depth))warn("profile","За диапазоном загруженного профиля добавочные центры приняты равными нулю.");
 if(p.type==="igbt"&&Math.abs(e.peak.delta)>Math.max(3*e.before,100))warn("photocurrent","Фототок сравним с возможностями внешней цепи. При фиксированном напряжении здесь дана оценка без обратного влияния нагрузки.",2);
 if(Math.abs(r.dev.shift)>1)warn("largeShift","Большой сдвиг порога. Проверьте долю заряженных центров и самосогласованную электростатику.",2);
 if(p.type==="mos"&&p.stack==="soi"&&r.dev.base.wdep>p.film*1e-9)warn("soi","Толщина плёнки ограничила обеднение. Изменение порога через задний затвор отдельно не рассчитывается.");
 return a;
}
function run(p,onProgress){
 let optical;
 if(p.pulse==="pair"&&p.frontModel==="kinetic"&&p.emWave==="causal"&&p.pumpAdapt){
   const coarse=Math.max(1,Math.floor(p.gridZ/2));
   const pilot=L.simulate({...p,gridZ:coarse},undefined,onProgress?u=>onProgress("предварительная сетка",u):undefined);
   const marks=root.CausalPump.refine(p,pilot);
   optical=!marks.length&&coarse===p.gridZ?pilot:L.simulate(p,marks,onProgress?u=>onProgress("уточнённая сетка",u):undefined);
 }else optical=L.simulate(p,undefined,onProgress?u=>onProgress("поле",u):undefined);
 const r=D.evaluate(optical);r.issues=warnings(r);
 r.status=r.issues.reduce((m,w)=>Math.max(m,w.severity),0);
 return r;
}
function summary(r){
 const {p,b,electrical:e,peaks:k,check}=r;
 const s={type:p.type,side:p.source,shape:p.shape,lambda_nm:p.lambda,width_ps:p.width,energy_nJ:b.energy*1e9,peak_W:b.peak,
    avg_mW:b.avg*1e3,waist_um:b.waist*1e6,zR_um:b.zr*1e6,focus_um:p.focus,fluence_J_cm2:b.F/1e4,
    alpha_cm:b.alpha/100,beta_cm_GW:b.beta*1e11,absorbed_nJ:r.absorbed*1e9,SPA_nJ:r.one*1e9,TPA_nJ:r.two*1e9,
    pairs:r.generated,nMax_cm3:k.nMax.peak,Tmax_K:p.T0+k.tMax.peak,Um_J_cm3:k.absorbed.peak,zU_um:k.absorbed.z,
    NtMax_cm3:k.Nt.peak,zNt_um:k.Nt.z,rNt_um:k.Nt.r,widthNt_um:k.Nt.span,Nt_channel_cm3:r.dev.def,
    mu0_cm2_Vs:e.pre.mu,mu1_cm2_Vs:e.post.mu,VT0_V:e.pre.vt,VT1_V:e.post.vt,
    signal_unit:r.unit,initial:e.before,post:e.after,delta_pct:e.delta,transient:e.peak.delta,peak_ps:e.peak.t,
    gm_initial:e.pre.gm,gm_post:e.post.gm,monitored_z_um:p.probeZ,monitored_r_um:p.probeR,energy_error:check.optical,
    heat_error:check.thermal,pair_error:check.carriers,quality:p.quality,damage:p.damage,status:r.status,flags:r.issues.map(a=>a.code).join("|")};
 if(r.mos){
   const {pre,post,charge_fC,bipolar_fC}=r.mos;
   Object.assign(s,{mosModel:p.mosModel,propagation:p.propagation,bodyMode:p.bodyMode,
     dVT_mV:1e3*(post.Vt-pre.Vt),SS0_mV:pre.swing,SS1_mV:post.swing,Ioff0_mA:pre.Ioff,Ioff1_mA:post.Ioff,
     Ion0_mA:pre.Ion,Ion1_mA:post.Ion,primary_fC:charge_fC,bipolar_fC,feed:r.collection.feed,
     psi0_V:pre.psi,psi1_V:post.psi,deltaOx:p.deltaOx,deltaDit:p.deltaDit,stableYield:p.stableYield,
     kerr_rad:r.phase.kerr,drude_rad:r.phase.drude,gauss_res_Cm2:Math.max(pre.worst,post.worst)});
 }
 if(p.type==="igbt")for(const [i,v] of [e.pre,e.post].entries()){
   s.solver=p.solver;s.recomb_base=p.solver==="fv"?p.recombBase:"linear";
   const bulk=(i?r.dev.final:r.dev.initial).bulk;
   if(bulk.test){
     Object.assign(s,{tau_p_ns:p.tau,tau_ratio:p.srhRatio,fs_um:p.fsWidth,fs_tau_ns:p.fsTau||p.tau,J_Acm2:p.jTest,eta:p.inj});
     if(p.damage==="addedRate")Object.assign(s,{layer_x_um:p.layerStart,layer_um:p.layerThickness,layer_rate_s:p.layerRate});
     s["Udrift"+i+"_V"]=bulk.test.vd;s["Ufs"+i+"_V"]=bulk.test.vf;s["balance"+i]=bulk.check;
   }
   s["VCE"+i+"_V"]=Number.isFinite(v.Vce)?v.Vce:null;
   s["Q"+i+"_uC_cm2"]=Number.isFinite(v.Vce)?v.stored:null;
   s["t10_"+i+"_ns"]=Number.isFinite(v.Vce)?v.tail.t10:null;
   s["tauEff"+i+"_ns"]=v.tau;s["low"+i+"_pct"]=100*(i?r.dev.final:r.dev.initial).bulk.lowFraction;
 }
 if(p.type==="igbt"&&p.solver==="fv"){
  s.delta_U_V=s.VCE0_V!=null&&s.VCE1_V!=null?s.VCE1_V-s.VCE0_V:null;
  s.delta_Q_uCcm2=s.Q0_uC_cm2!=null&&s.Q1_uC_cm2!=null?s.Q1_uC_cm2-s.Q0_uC_cm2:null;
  s.Jrec_Acm2=r.dev.final.bulk.test.loss;
  s.grad_max_Vcm=r.dev.final.bulk.test.maxField;
 }
 if(r.pair){
   const {pair:a}=r,pk=k.Nt,gate=pk.z==null?null:p.source==="front"?pk.z:p.depth-pk.z;
   Object.assign(s,{fluence_J_cm2:null,energyA_nJ:p.energy,energyB_nJ:p.energyB,widthA_ps:p.width,widthB_ps:p.widthB,
     zA_um:p.focus,zB_um:p.focusB,focusDelta_um:p.focus-p.focusB,delayB_ps:p.delayB,waistB_um:p.waistB,
     peakA_W:b.pair.A.peak,peakB_W:b.pair.B.peak,fluenceA_J_cm2:b.pair.A.F/1e4,fluenceB_J_cm2:b.pair.B.F/1e4,
     xNt_um:gate,centroidNt_um:pk.centroid,zDoseA_um:a.zA,zDoseB_um:a.zB,zCrossBA_um:a.zBA,
     absorbedA_pJ:1e12*a.A.absorbed,absorbedB_pJ:1e12*a.B.absorbed,BA_pJ:1e12*a.writeOnSeed,AB_pJ:1e12*a.seedOnWrite,
     mixedTPA_pJ:1e12*a.crossTPA,plasmaAbs_pJ:1e12*a.plasmaAbs,secondary_pairs:a.impactPairs,
     law:p.pairLaw,gamma_cm3_s:p.pairLaw==="wang"?p.gammaPair:null,impact_fraction:p.pairLaw==="wang"?p.ionShare:null,
     balanceA:a.A.error,balanceB:a.B.error,splitError:check.budgetAB});
 }
 if(r.pair&&p.frontModel!=="off"){
   const f=r.fusion,d=r.pair;
   Object.assign(s,{frontModel:p.frontModel,meltOptics:f?p.meltOptics:null,
    reflectedA_pJ:d.A.reflected*1e12,reflectedB_pJ:d.B.reflected*1e12,reflected_pJ:d.reflected*1e12,
    liquidAbs_nJ:d.liquidAbs*1e9,enz_cm3:d.enz*1e-6,
    hPeak_J_cm3:k.enthalpy?.peak??null,zH_um:k.enthalpy?.z??null,
    meltMax:k.melt?.peak??null,meltEnd:k.liquid?.peak??null,volume_um3:f?.maxVolume??null,
    tMelt_ps:f?.meltStart??null,tLimit_ps:f?.limitTime??null,liquidTime_ps:k.liquidTime?.peak??null});
 }
 if(r.pair?.causal){
   const m=r.pair.causal;
   if(m.full){
     const heat=localization.localize(r.g,r.field.tMax);
     const dose=localization.localize(r.g,r.field.absorbed);
     Object.assign(s,{opticalTicks:p.opticalTicks,drudeZero_cm3:m.drudeZero_cm3,
       drudeFraction:k.nMax.peak/m.drudeZero_cm3,heatCenter_um:heat.center_um,heatQ10_um:heat.q10_um,
       heatQ50_um:heat.q50_um,heatQ90_um:heat.q90_um,coreAbs_nJ:dose.integral*1e15,
       coreCenter_um:dose.center_um,coreQ50_um:dose.q50_um,Hratio:k.enthalpy.peak/r.fusion.onset});
   }
   Object.assign(s,{pumpFull:m.full,pumpInput:m.inputModel,pumpDiffraction:p.pumpDiffraction,pumpRadial4:p.pumpRadial4,pumpPade:p.pumpPade,pumpRadius_um:m.radius_um,...(m.radialMesh||{}),pumpMinDz_nm:m.minDz_nm,pumpMaxDz_nm:m.maxDz_nm,pumpAdaptive:p.pumpAdapt,pumpMarked:m.marked,pumpVector:p.vectorPump,pumpZCells:m.nz,
     pumpRCells:m.nr,pumpStep_fs:m.dt_fs,pumpLeft_um:m.left_um,pumpRight_um:m.right_um,
     ...(m.source?{chirpA:p.chirpA,chirpB:p.chirpB,collarA:p.collarA,collarB:p.collarB,
       sphericalA:p.sphericalA,sphericalB:p.sphericalB,transformA_ps:m.source.A.width0,transformB_ps:m.source.B.width0,
       gddA_ps2:m.source.A.gdd,gddB_ps2:m.source.B.gdd}:{}),
     pumpRadial_nJ:m.radial*1e9,pumpStored_nJ:m.stored*1e9,pumpLag:m.iteration,pumpLongitudinalA:m.A[1],
     heatPortFraction:m.window?.fraction,heatMargin_um:m.window?.margin_um});
 }
 if(r.pair?.upstream){
   const u=r.pair.upstream;
   Object.assign(s,{inletA_nJ:u.port[0]*1e9,inletB_nJ:u.port[1]*1e9,
     foreAbs_nJ:r.pair.upstreamAbs*1e9,foreTPA_nJ:u.two*1e9,foreDensity_cm3:u.maxDensity*1e-6,
     forePhase:u.phase,foreEdge:u.edge,foreCells:u.planes,foreDose_Jcm3:u.peakDose,foreDoseZ_um:u.doseZ_um});
 }
 if(r.pair?.iteration){
   const it=r.pair.iteration;
   Object.assign(s,{pumpResidual:it.residual,pumpIterations:it.maxIterations,pumpFailed:it.failed,pumpSteps:it.steps});
 }
 if(r.motion){
   const u=r.signal.at(-1),m=r.motion,w=r.em,ready=r.status<3&&u.liquidPeak<=1e-6&&u.unresolved_um3<=1e-12;
   Object.assign(s,{emWave:p.emWave,epLaw:p.epLaw,gridZ:p.gridZ,gridR:p.gridR,gridT:p.gridT,waveWindow:p.waveWindow,hotD_cm2s:p.hotD,hotV_um_ps:p.hotV,ep_ps:p.ep,vCrit_ms:p.vCrit,phasePower:p.phasePower,speLength_nm:p.speLength,
     aFormal_um3:u.amorphous_um3,aResidual_um3:ready?u.amorphous_um3:null,aPeak_um3:m.peakA,
     aMade_um3:m.formed,aSPE_um3:m.annealed,aRemelt_um3:m.remelt,unclassified_um3:u.unresolved_um3,
     zAformal_um:k.amorphous.z,phaseError:check.structure,hotPeak_J_cm3:k.hotPeak.peak,backRatio:k.backWave?.peak??null,
     probeTime_ps:p.probeTime,probeR_formal:w?.R??null,probeT_formal:w?.T??null,probeWork:w?.work??null,
     probeStored:w?.stored??null,probeError:w?.residual??null,probeOverLimit:w?+(r.fusion.limitTime!==null&&w.end>=r.fusion.limitTime):null});
 }
 return s;
}
// A and B controls keep the very same spatial/time grids, including the dark beam.
function pairCase(r,label="A+B"){
 const s=summary(r),p=r.p,e=r.electrical;
 const out=[],transfer=[];
 for(let i=0;i<=40;i++){
   const vd=p.vdMax*i/40,vg=p.vgMin+(p.vgMax-p.vgMin)*i/40;
   const point=(x,g,d)=>{
     const before=D.current(p,r.dev.initial,g,d),after=D.current(p,r.dev.final,g,d);
     return {x,before,after,delta:after-before};
   };
   out.push(point(vd,p.vg,vd));transfer.push(point(vg,vg,p.vd));
 }
 return {summary:{label,...s},out,transfer,profile:Array.from(r.g.z,(v,i)=>({
    z:v*1e6,Nt:r.field.Nt[i*r.g.nr],underGate:r.depth[i],U:r.field.absorbed[i*r.g.nr]
 })),before:e.before,after:e.after};
}
function pairControls(p,report=()=>{}){
 if(p.pulse!=="pair")throw Error("Для сравнения выберите два независимых пучка.");
 const a=pairCase(run({...p,energyB:0}),"A");report(1);
 const b=pairCase(run({...p,energy:0}),"B");report(2);
 return [a,b];
}
function axial(r,radial){
 const {field,g,p}=r,j=L.locate(g.R,radial*1e-6);
 return r.profiles.map((v,i)=>{
   const a=i*g.nr+j;
   const val={...v,r:g.radius[j]*1e6};
   for(const name of Object.keys(field))val[name==="Nt"?"localNt":name]=field[name][a];
   val.Tmax=p.T0+val.tMax;
   return val;
 });
}
function crossSection(r,z){
 const {g,field,p}=r,iz=L.locate(g.Z,z*1e-6);
 return Array.from(g.radius,(v,j)=>{
   const out={r:v*1e6,z:g.z[iz]*1e6};
   for(const name in field)out[name]=field[name][iz*g.nr+j];
   out.Tmax=out.tMax+p.T0;return out;
 });
}
function parsePairs(text){
 const a=[];
 for(let s of text.trim().split(/\r?\n/)){
   s=s.trim();if(s.startsWith("#")||s==="")continue;
   const cols=s.split(s.includes(";")?";":s.includes("\t")?"\t":",");
   const v=cols.map(x=>!x.trim()?NaN:Number(x.trim().replace(",",".")));
   if(!a.length&&v.every(x=>!Number.isFinite(x))&&/[a-zа-я]/i.test(s))continue;
   if(v.length!==2||!v.every(x=>Number.isFinite(x)&&x>=0)||v[1]>1e22)throw Error("Нужны два неотрицательных числа в строке.");
   a.push(v);
 }
 if(a.length<2||a.length>4000)throw Error("Нужно от 2 до 4000 строк.");
 return a;
}
// A single-pulse, fixed-ceiling sensitivity fit, independent of the optical model.
function fitDose(data,ceiling){
 if(!(ceiling>0)||data.length<3)throw Error("Задайте Nнас > 0 и не менее трёх точек.");
 const pairs=data.map(([U,N])=>{
   if(!(U>0&&N>0&&N<ceiling))throw Error("Каждое U должно быть положительным, N — строго между нулём и насыщением.");
   return [Math.log(U),Math.log(-Math.log1p(-N/ceiling))];
 });
 const n=pairs.length,mean=i=>pairs.reduce((s,v)=>s+v[i],0)/n,x=mean(0),y=mean(1);
 const xx=pairs.reduce((s,v)=>s+sq(v[0]-x),0);
 if(xx<1e-12)throw Error("Для подбора нужны различные значения U.");
 const exponent=pairs.reduce((s,v)=>s+(v[0]-x)*(v[1]-y),0)/xx;
 const Us=Math.exp(x-y/exponent);
 if(!(exponent>=.5&&exponent<=8&&Us>=1e-8&&Us<=1e7))throw Error("Оценка вне допустимой области. Проверьте монотонность, единицы и Nнас.");
 const rmse=Math.sqrt(data.reduce((s,[u,v])=>s+sq(ceiling*(-Math.expm1(-((u/Us)**exponent)))-v),0)/n);
 return {Us,exponent,rmse};
}
// Photon histories for fixed passive optics. The inhomogeneous path law is
// inverted analytically in each cell. Each history represents equal incident energy.
function photons(p,count=30000,seed=421){
 if(p.pulse==="pair")throw Error("Монте-Карло предназначен для одного оптического пути.");
 if(p.propagation==="wave")throw Error("Трассировка пакетов не проверяет интерференцию волн.");
 L.validate(p);
 if(!Number.isInteger(count)||count<100||count>300000||!Number.isInteger(seed)||seed<0||seed>4294967295)throw Error("Число историй 100…300 000, целое начальное число 0…4294967295.");
 const b=L.beam(p),g=L.mesh(p,b),{ts,pulse,integral}=L.timeline(p,b);
 if(!b.energy||!b.eff)throw Error("Для проверки Монте-Карло задайте ненулевую энергию на входе.");
 const bins=vec(g.nz),tCdf=vec(ts.length),rad=vec(1500);
 let S=seed>>>0;
 function rand(){let v=S=(S+0x6d2b79f5)>>>0;v=Math.imul(v^(v>>>15),v|1);v^=v+Math.imul(v^(v>>>7),v|61);return ((v^(v>>>14))>>>0)/4294967296+.5/4294967296}
 let cdf=0;
 for(let j=0;j<rad.length;j++){
    const u=b.uMax*(j+.5)/rad.length;cdf+=u*L.spatial(p,u);rad[j]=cdf;
 }
 for(let s=1;s<ts.length;s++)tCdf[s]=tCdf[s-1]+pulse[s]*(ts[s]-ts[s-1])*1e-12/integral;
 const pick=a=>{let i=0,k=a.length-1,val=rand()*a[k];while(i<k){let m=(i+k)>>1;if(a[m]<val)i=m+1;else k=m}return i};
 const inv=Float64Array.from(g.z,z=>1/(b.area*sq(b.radius(z))));
 let hit=0,one=0,two=0,loss=0,pass=0,meanDepth=0;
 for(let n=0;n<count;n++){
   const u=(pick(rad)+rand())/rad.length*b.uMax,tt=pick(tCdf);
   let P=b.energy*b.eff*pulse[tt]/integral*L.spatial(p,u);
   if(!P)continue;
   const target=rand()*P;
   for(let i=0;i<g.nz;i++){
     if(!g.active[i])continue;
     const alpha=b.alpha+p.parasitic*100,B=b.beta*inv[i],dz=g.dz[i];
     const decay=Math.exp(-alpha*dz),ell=alpha>0?-Math.expm1(-alpha*dz)/alpha:dz;
     const Q=P*decay/(1+B*P*ell);
     if(Q<target){
       const w=P/target-1,d=alpha>0?Math.log1p(w*alpha/(alpha+B*P))/alpha:w/(B*P);
       hit++;bins[i]++;meanDepth+=g.Z[i]+d;
       const interaction=rand()*(alpha+B*target);
       if(interaction<b.alpha)one++;else if(interaction<alpha)loss++;else two++;
       P=0;break;
     }
     P=Q;
   }
   if(P>0)pass++;
 }
 const a=hit/count,incident=b.energy*b.eff,per=incident/count;
 return {seed,count,hit,one,two,loss,pass,bins,energy:hit*per*1e9,meanDepth:hit?meanDepth*1e6/hit:null,
    stderr:Math.sqrt(a*(1-a)/count)*incident*1e9,pairs:(one+.5*two)*per/b.photon,
    caution:hit<30||count-hit<30,fcaDisabled:p.fca>0};
}
function mcCheck(p,count,seed){
 if(p.pulse==="pair")throw Error("Проверяйте пару балансами A и B и раздельными опытами.");
 if(p.propagation==="wave")throw Error("Пакетная проверка относится к заданным лучам. Выберите этот способ на вкладке «Лазер».");
 const test={...p,fca:0},r=run(test),mc=photons(test,count,seed);
 const reference=r.absorbed*1e9,energy=r.b.energy*r.b.eff;
 const bins=Array.from(r.g.z,(v,i)=>{
    let loss=0;for(let j=0;j<r.g.nr;j++){const a=i*r.g.nr+j;loss+=r.field.absorbed[a]*1e6*r.g.volume[a]}
    return {z:v*1e6,mc:mc.bins[i]/count*energy*1e9,grid:loss*1e9};
 });
 return {...mc,reference,gridPairs:r.generated,bins};
}
function plan(p,key,start,stop,n,log=false,quality=p.quality){
 const valid=["energy","width","focus","waist","lambda","na","manualZ","manualN","pulses","Us","tau","mu","vg","tox","barrier","ns","charge","sigma","offset","alpha","beta","quality","trans","peakPower","avgPower"];
 if(p.pulse==="pair"){
   valid.push("energyB","widthB","delayB","focusB","waistB","focusDelta");
   if(p.frontModel==="kinetic")valid.push("hotD","hotV","ep","vCrit","phasePower","speLength","probeTime","probeSpan");
   if(p.pairLaw==="wang")valid.push("gammaPair","ionShare");
   if(["avgPower","peakPower"].includes(key))throw Error("Энергии пары задаются по отдельности.");
 }
 if(p.pulse==="satellite")valid.push("satContrast","satWidth","satDelay");
 if(p.damage==="yield")valid.push("stableYield");
 if(p.type==="mos"&&p.mosModel==="poisson")valid.push("dit0","deltaDit","deltaOx","oxidePos","backBias","fieldScale","bodyGain","bodyTime","collectionTime","L","W","NA","vsb","film","box");
 if(p.type==="igbt"&&p.solver==="fv")valid.push("fsWidth","fsDoping","fsTau","fsMob","srhRatio","inj","jTest","extract","ND","bulkMu","bulkMup");
 if(p.damage==="addedRate")valid.push("layerStart","layerThickness","layerRate");
 if(!valid.includes(key))throw Error("Выберите параметр серии.");
 if(!Number.isInteger(n)||n<2||n>61||!Number.isFinite(start)||!Number.isFinite(stop)||start>=stop||log&&start<=0)throw Error("Введите возрастающий диапазон и 2…61 точку. Для логарифма начало должно быть положительным.");
 if(key==="quality"&&(start!==1||stop!==3||n!==3||log))throw Error("Проверка сетки использует диапазон 1…3 с тремя точками.");
 if(["manualZ","manualN"].includes(key)&&p.damage!=="manual")throw Error("Сначала выберите заданный гауссов слой.");
 if(key==="Us"&&p.damage!=="dose")throw Error("Выберите режим дефектов по энергии.");
 if(key==="pulses"&&!["thermal","dose","yield"].includes(p.damage))throw Error("Число импульсов используется в энергетическом и термическом режимах.");
 const values=[];
 for(let i=0;i<n;i++){
   let x=i===0?start:i===n-1?stop:log?start*(stop/start)**(i/(n-1)):start+(stop-start)*i/(n-1);
   if(key==="pulses")x=Math.round(x);
   if(i&&x===values.at(-1).value)continue;
   const v=key==="focusDelta"?{...p,quality,focusB:p.focus-x}:{...p,quality,[key]:x};
   if(["energy","avgPower","peakPower"].includes(key))v.input=({energy:"energy",avgPower:"average",peakPower:"peak"})[key];
   if(["waist","na"].includes(key))v.focusMode=key;
   values.push({value:x,p:L.validate(v)});
 }
 if(values.length<2)throw Error("Укажите несколько разных значений.");
 return values;
}
function matrixPlan(p,ka,A,kb,B){
 const exclusive=[["focus","focusDelta"],["focusB","focusDelta"],["energy","peakPower","avgPower"],["waist","na"]];
 if(ka===kb||exclusive.some(s=>s.includes(ka)&&s.includes(kb)))throw Error("Оси серии должны быть независимы. Нельзя совместить w₀ и NA или разные способы задания одной энергии.");
 if(A[2]*B[2]>144)throw Error("Для двумерной серии доступно до 144 точек всего.");
 const xa=plan(p,ka,...A),yb=plan(p,kb,...B);
 return yb.flatMap(v=>plan(v.p,ka,...A).map(t=>({...t,second:v.value})));
}
function best(rows,goal,minN){
 if(!Number.isFinite(goal)||goal<0||!Number.isFinite(minN)||minN<0)throw Error("Проверьте цель по z и Nₜ.");
 const ok=rows.filter(a=>a.status<3&&a.zNt_um!==null&&a.NtMax_cm3>0&&a.NtMax_cm3>=minN);
 if(!ok.length)return null;
 return ok.reduce((a,b)=>Math.abs(a.zNt_um-goal)<=Math.abs(b.zNt_um-goal)?a:b);
}
function csv(rows,ru=false){
 if(!rows.length)return "";
 const sep=ru?";":",",keys=Object.keys(rows[0]);
 return [keys.join(sep),...rows.map(a=>keys.map(k=>{
   const v=a[k];
   if(typeof v==="number")return Number.isFinite(v)?(ru?String(v).replace(".",","):String(v)):"";
   if(v==null)return "";
   const t=String(v).replaceAll('"','""');return '"'+t+'"';
 }).join(sep))].join("\r\n");
}
root.Experiment={run,pairCase,pairControls,weakTPA,summary,axial,crossSection,parsePairs,fitDose,photons,mcCheck,plan,matrixPlan,best,csv,warnings};
if(typeof module!=="undefined")module.exports=root.Experiment;
})(globalThis);
