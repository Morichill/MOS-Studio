// Seven treatment histories, one target layer and a common thermal control.
// Physics and transport live in MOS-Solve. The viewer only selects samples,
// subtracts the requested control and converts display units.
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Windows.Forms;
using Options=System.Collections.Generic.Dictionary<string,object>;
using Data=MosStudio.AnnealChart.Data;
using Line=MosStudio.AnnealChart.Line;
using Table=MosStudio.PassivationLab.Table;
using Lab=MosStudio.PassivationLab;

namespace MosStudio {
sealed class CompareLab : TreatmentLab<CompareLab.Results> {
    static readonly string[] States={"before","dark","laser","electron","proton","eLaser","pLaser"};
    static readonly string[] Names={"Исходный","Темновой","Лазер","Электроны","Протоны","e⁻ + лазер","p + лазер"};
    static readonly string[] Keys={"До","Темн.","Лазер","e⁻","p","e⁻ + Л","p + Л"};
    static readonly Color[] Colors={Slate,Ink,Rust,MosPlot.Blue,Teal,Color.FromArgb(132,70,163),Color.FromArgb(161,110,15)};
    static readonly DashStyle[] Styles={DashStyle.Dot,DashStyle.Dash,DashStyle.Solid,DashStyle.Solid,
        DashStyle.Solid,DashStyle.DashDot,DashStyle.DashDot};
    static readonly string[] Hydrogen={"bulk","surface","layer","none"};
    static readonly string[][] Headings={
        new[]{"Удалено, %","Пик, мкм","Доля, %","ΔUкэ, мВ","Δμₙ, ppm","Δμₚ, ppm","Отбор"},
        new[]{"Uкэ, В","Q, мкКл/см²","τ, нс","μₙ","μₚ","В слое, К","Пик, К"},
        new[]{"Осн. n","Осн. p","Волна n","Волна p","Контакт n","Контакт p","Гран."},
        new[]{"Исходно","Ушло, шт.","Эмиттер","Пик, мкм","Доля, %","Удалено, %","Отбор"},
        new[]{"Центр n","Слой n","Мин. n","Макс. n","Рост n, %","Центр p","Слой p"}
    };
    static readonly string[][] Fields={
        new[]{"removed_pct","peak_um","share_pct","delta_mV","ppmN","ppmP","selective"},
        new[]{"Vce_V","Q_uCcm2","tauLocal_ns","muN","muP","target_K","Tmax_K"},
        new[]{"ppmN","ppmP","wavePpmN","wavePpmP","contactPpmN","contactPpmP","waveExtrapolated"},
        new[]{"initialCount","targetCount","emitterCount","peak_um","share_pct","removed_pct","selective"},
        new[]{"ppmN","layerNppm","minNppm","maxNppm","positiveN_pct","ppmP","layerPppm"}
    };
    static readonly string[][] Hints={
        new[]{"Чистое удаление активных центров в целевом слое. Увеличение плотности даёт отрицательное значение.",
            "Глубина наибольшего положительного удаления в базе. Прочерк означает отсутствие такого пика.",
            "Доля целевого слоя во всём положительном удалении по базе.",
            "Изменение Uкэ при рабочем токе относительно исходного состояния.",
            "Изменение μₙ при исходных n и p, миллионные доли.","Изменение μₚ при исходных n и p, миллионные доли.",
            "Расчётный критерий селективности. Не подтверждает достижение эффекта на образце."},
        new[]{"Напряжение коллектор–эмиттер при рабочем токе.","Запасённый заряд на единицу площади.",
            "Время жизни в центре слоя.","Подвижность электронов, см²/(В·с).","Подвижность дырок, см²/(В·с).",
            "Максимум температуры в центре слоя.","Наибольшая температура в кремнии."},
        new[]{"Основная модель, Δμₙ в ppm.","Основная модель, Δμₚ в ppm.",
            "Волновая поправка к рассеянию электронов, ppm.","Волновая поправка к рассеянию дырок, ppm.",
            "Контактный потенциал нейтральных центров, электроны, ppm.",
            "Контактный потенциал нейтральных центров, дырки, ppm.",
            "Для волнового расчёта достигнута граница табличной модели."},
        new[]{"Ожидаемое начальное число активных центров в целевом объёме.",
            "Чистое изменение числа активных центров в слое (до − после).",
            "Число удалённых центров в первом микрометре (до − после).",
            "Глубина максимума положительного удаления в базе.","Доля целевого слоя в полном положительном удалении по базе.",
            "Чистое удаление в долях начального числа активных центров в слое.",
            "Требуется не менее одного удалённого центра, не менее 50 % удаления и 50 % вклада слоя, пик внутри слоя."},
        new[]{"Изменение μₙ в центре, ppm.","Среднее локальных изменений μₙ по толщине 1 мкм, ppm.",
            "Минимальное локальное изменение μₙ в слое, ppm.","Максимальное локальное изменение μₙ в слое, ppm.",
            "Доля толщины слоя с ростом μₙ, %.","Изменение μₚ в центре, ppm.",
            "Среднее локальных изменений μₚ по толщине 1 мкм, ppm."}
    };
    internal enum Kind { Removed, Active, VO, VOH, VOH2, VO2, H, Nppm, Pppm, IV, Shift, Damage, Dose, Hydrogen, Heat, Temperature }
    static readonly string[] Titles={
        "Чистое удаление центров","Активные центры","Вакансия–кислород   ·   VO",
        "Комплексы VOH","Комплексы VOH₂","Комплексы VO₂","Свободный водород","Подвижность   ·   Δμₙ",
        "Подвижность   ·   Δμₚ","ВАХ   ·   напряжение","ВАХ   ·   сдвиг напряжения",
        "Новые дефекты от частиц","Энергия по глубине","Водород до обработки",
        "Нагрев по глубине","Температура во времени"
    };
    static bool IsIV(Kind k){return k==Kind.IV||k==Kind.Shift;}
    static bool UsesSelection(Kind k){return k<=Kind.Shift;}
    static bool CanSubtract(Kind k){return UsesSelection(k)&&k!=Kind.IV;}
    internal sealed class Results : Treatment {
        public readonly Table Micro;
        public Results(Options input,string path=null) : base(input,path,"compare42",States,
            Fields[0].Concat(Fields[1]).Concat(Fields[3]).Concat(Fields[4]).Concat(new[]{"surface_K"}),
            "x_um initial_cm3 H0_cm3 Tmax_K eDamage_cm3 pDamage_cm3 implant_cm3 eDose_Jcm3 pDose_Jcm3 laserDose_Jcm3",
            new[]{"Active","VO","VOH","VOH2","VO2","H","Removed"},"Active"){
            bool builtIn=path==null;
            string source=path??"compare42";
            if(builtIn||File.Exists(Path.Combine(path,"micro.csv"))){
                var micro=Lab.Rows(source,builtIn,"micro");
                if(micro.Count!=States.Length||States.Any(s=>micro.Count(r=>r["state"]==s)!=1))
                    throw new InvalidDataException("Проверьте семь режимов в micro.csv.");
                micro=States.Select(s=>micro.First(r=>r["state"]==s)).ToList();
                foreach(var row in micro){
                    bool extrapolated;
                    if(!Boolean.TryParse(row["waveExtrapolated"],out extrapolated))
                        throw new InvalidDataException("Проверьте признак экстраполяции в micro.csv.");
                    row["waveExtrapolated"]=extrapolated?"1":"0";
                }
                Micro=new Table(micro,String.Join(" ",Fields[2].Skip(2)));
            }
        }
        Line Profile(string column,string label,int i){
            return new Line(column,label,Colors[i],Depth[column],Styles[i]);
        }
        Table Samples(Kind kind){
            return IsIV(kind)?Iv:kind==Kind.Nppm||kind==Kind.Pppm?Transport:Depth;
        }
        Line Curve(Kind kind,int i,bool dark){
            bool shift=kind==Kind.Shift,iv=IsIV(kind);
            var table=Samples(kind);
            string suffix=iv?"_V":kind.ToString();
            string key=States[i]+suffix;
            double[] values=table[key];
            if(dark||shift){
                string reference=States[dark?1:0];
                values=values.Zip(table[reference+suffix],(a,b)=>(a-b)*(shift?1000:1)).ToArray();
                key=States[i]+(shift?"_mV":suffix)+"_minus_"+reference;
            }
            return new Line(key,Keys[i],Colors[i],values,Styles[i]);
        }
        public Data Plot(Kind kind,int[] active,bool zoom,bool dark){
            if(kind==Kind.Temperature)return TimeSeries(zoom);
            dark=dark&&CanSubtract(kind);
            bool iv=IsIV(kind);
            string axis=iv?"J_Acm2":"x_um",title=iv?"Плотность тока, А/см²":"Глубина от эмиттера, мкм";
            string unit="см⁻³",note="";
            Line[] lines;
            if(kind==Kind.Damage){
                lines=new[]{Profile("eDamage_cm3","Электроны",3),Profile("pDamage_cm3","Протоны",4)};
                note="Концентрация новых центров до последующего отжига.";
            }else if(kind==Kind.Dose){
                unit="Дж/см³";
                lines=new[]{Profile("laserDose_Jcm3","Лазер",2),Profile("eDose_Jcm3","Электроны",3),Profile("pDose_Jcm3","Протоны",4)};
                note="Энергия на единицу объёма за всю серию или весь заданный флюенс.";
            }else if(kind==Kind.Hydrogen){
                lines=new[]{Profile("H0_cm3","Исходный H",1),Profile("implant_cm3","Имплантация",4)};
                note="Имплантация — полная плотность остановившихся протонов до учёта подвижной доли.";
            }else if(kind==Kind.Heat){
                unit="К";lines=new[]{Profile("Tmax_K","Пик температуры",2)};
                note="Максимальная температура по глубине при лазерном воздействии.";
            }else{
                lines=active.Select(i=>Curve(kind,i,dark)).ToArray();
                if(kind==Kind.IV)unit="В";
                if(kind==Kind.Shift)unit="мВ";
                if(kind==Kind.Nppm||kind==Kind.Pppm)unit="ppm";
                if(kind==Kind.Removed)note="Положительные значения означают удаление, отрицательные — рост концентрации.";
                if(kind==Kind.Nppm||kind==Kind.Pppm)note="При фиксированных исходных n и p. Одна миллионная доля равна 0,0001 %.";
                if(kind==Kind.IV)note="Вертикальный пунктир обозначает рабочий ток.";
                if(kind==Kind.Shift)note="Изменение Uкэ при той же плотности тока.";
                if(dark)note="Вычтен темновой контроль. "+note;
                if(note.Length==0)note="Пунктир по вертикали обозначает центр слоя на глубине "+Num(Center)+" мкм.";
            }
            var data=new Data(axis,title,unit,Samples(kind)[axis],lines){Marker=iv?Current:Center,MarkerRadius=iv?0:.5,Note=note};
            return zoom&&!iv?data.Window(Center,Math.Max(6,Math.Min(26,3*Number(Input,"sigma_um")))):data;
        }
    }

    readonly ComboBox hydrogen=new ComboBox();
    readonly CheckBox subtract=new CheckBox();
    Label layerInfo;
    Kind Selected {get{return (Kind)chart.SelectedIndex;}set{chart.SelectedIndex=(int)value;}}
    protected override string Stem {get{return "compare-"+Selected.ToString().ToLowerInvariant()+(subtract.Enabled&&subtract.Checked?"-dark":"");}}
    public CompareLab() : base("compare","Сравнение пучков в IGBT","СРАВНЕНИЕ ПУЧКОВ","compare42",States.Length){
        Initialize();
        hydrogen.SelectedIndexChanged+=Changed;
        subtract.CheckedChanged+=delegate{Redraw();};
    }
    protected override Results CreateResults(Options p,string path){return new Results(p,path);}
    protected override void Workspace(){
        Choice(this,chart,400,80,254,"График",Titles);chart.MaxDropDownItems=Titles.Length;
        Choice(this,range,666,80,146,"Окно глубины","Вблизи слоя","Слой 1 мкм","Весь профиль");
        early.Text="Начало нагрева";early.SetBounds(669,77,147,31);early.Checked=true;early.Visible=false;Controls.Add(early);
        subtract.Text="Вычесть темновой";subtract.SetBounds(826,77,170,31);Controls.Add(subtract);
        help.SetToolTip(subtract,"Вычесть темновую ветвь на графике и в его CSV. В таблице сохраняется сравнение с исходным состоянием.");
        Choice(this,table,1001,80,213,"Показатели таблицы","Эффект обработки","Параметры IGBT","Микромодели Δμ, ppm","Число центров","Слой 1 мкм · Δμ, ppm");
        table.Anchor=TR;
        Grid(Names,Colors);
    }
    protected override void Editor(TabPage layer){
        LabelAt(layer,"Водород",10,145,86,26,regular,Ink);
        Choice(layer,hydrogen,102,146,214,"Профиль водорода","Равномерно","У эмиттера до 0,2 мкм","Гауссов слой","Без исходного H");
        Field(layer,"hydrogen_cm3","Концентрация H, см⁻³",5,0,1e18);
        Field(layer,"hCenter_um","Центр H, мкм",6,0,30);
        Field(layer,"hSigma_um","Ширина σ для H, мкм",7,.1,20);
        layerInfo=LabelAt(layer,"",10,282,308,113,small,Slate);
        LaserPage("Новых центров на пару");
        var beam=Page("Частицы");
        Field(beam,"electron_MeV","Энергия e⁻, МэВ",0,.1,10);
        Field(beam,"electron_cm2","Флюенс e⁻, см⁻²",1,0,1e16);
        Field(beam,"proton_MeV","Энергия протонов, МэВ",3,.1,15);
        Field(beam,"proton_cm2","Флюенс протонов, см⁻²",4,0,1e16);
        Field(beam,"survival","Смещения в VO, доля",6,0,1);
        Field(beam,"mobile","Подвижный H, доля",7,0,1);
        LabelAt(beam,"Протоны создают дефекты и вносят водород. Доля выживших смещений и подвижная доля имплантированного H требуют калибровки.",10,283,308,100,regular,Slate);
        var device=DevicePage();
        Field(device,"vohN_cm2","Сечение VOH для e⁻, см²",6,1e-18,1e-12);
        Field(device,"vohP_cm2","Сечение VOH для h⁺, см²",7,1e-18,1e-12);
        var model=Page("Справка");
        LabelAt(model,"Как читать результат",10,7,310,30,bold,Teal);
        LabelAt(model,"В исходной ветви обработки нет. Темновой контроль проходит ту же выдержку без пучков. В комбинированных опытах частицы действуют до лазера.\r\n\r\n"+
            "Флажки в таблице меняют состав графика. Пункт «Вычесть темновой» показывает добавочный эффект пучка. Таблица всегда отсчитывает изменения от исходного состояния.\r\n\r\n"+
            "Пик — глубина максимума положительного удаления по базе. Доля — вклад целевого слоя в это удаление. Отбор отражает только критерий модели.\r\n\r\n"+
            "Подвижность дана в см²/(В·с). Для Δμ фиксируются исходные n и p.",10,41,306,354,regular,Ink);
    }
    protected override void CheckOptions(Options p){
        if(!Hydrogen.Contains(p["hMode"] as string))throw new InvalidDataException("Проверьте профиль водорода.");
    }
    protected override void ReadOptions(Options p){hydrogen.SelectedIndex=Array.IndexOf(Hydrogen,(string)p["hMode"]);}
    protected override void FillOptions(Options p){p.Add("hMode",Hydrogen[hydrogen.SelectedIndex]);}
    protected override void UpdateFields(){
        base.UpdateFields();
        fields["hydrogen_cm3"].Enabled=hydrogen.SelectedIndex!=3;
        fields["hCenter_um"].Enabled=fields["hSigma_um"].Enabled=hydrogen.SelectedIndex==2;
        layerInfo.Text="Заливка на графике показывает слой толщиной 1 мкм. «Удалено» учитывает и вновь созданные активные центры. Отрицательный знак указывает на рост их числа.";
    }
    protected override void Readout(){
        if(current==null||updating)return;
        int mode=table.SelectedIndex;
        RenderGrid(Names,Headings[mode],Fields[mode],Hints[mode],(j)=>mode==2&&j>=2?current.Micro:current.Metrics);
        for(int i=0;i<7;i++){
            string note="Изменение числа активных центров в целевом объёме (до − после)   "+Num(current.Metrics.At("targetCount",i));
            if(!String.IsNullOrEmpty(current.Flags[i]))note+="\r\n"+current.Flags[i].Replace("|","  ·  ");
            help.SetToolTip(branches[i],note);
        }
        switch(mode){
            case 0:description.Text="Изменения в таблице отсчитаны от исходного состояния. Δμ рассчитано при исходных n и p.";break;
            case 1:description.Text="Подвижность в см²/(В·с). Время жизни и подвижности даны в центре целевого слоя.";break;
            case 2:description.Text=current.Micro==null?"Файл micro.csv отсутствует. Доступна основная модель.":
                "Δμ в центре слоя, ppm относительно исходного состояния. «Гран.» означает выход за пределы таблицы волн.";break;
            case 3:description.Text="Числа центров — математические ожидания в диске радиуса "+Num(Number(current.Input,"radius_um"))+
                " мкм. Эмиттер занимает первый микрометр.";break;
            case 4:description.Text="Центр, среднее, минимум и максимум Δμ в ppm. «Рост n» — доля толщины с положительным Δμₙ.";break;
        }
    }
    protected override void Diagnostics(Results data){
        var flags=new HashSet<string>(data.Flags.SelectMany(s=>s.Split('|')));
        var notes=new List<string>();
        if(flags.Contains("STRONG_EXCITATION"))notes.Add("Сильное возбуждение. Чувствительность к оптике и плотности плазмы требует проверки.");
        if(flags.Contains("HOT_EXTRAPOLATION"))notes.Add("При высокой температуре кинетика экстраполирована за диапазон измерений.");
        if(flags.Contains("FAST_PER_PULSE"))notes.Add("Реакция за один импульс значительна. Нужно проверить усреднение по периоду.");
        if(flags.Contains("COOLING_LIMIT"))notes.Add("К следующему импульсу возможно неполное охлаждение.");
        if(flags.Contains("REFINE_FIELD"))notes.Add("Проверьте размер окна и сходимость по шагу распространения поля.");
        if(flags.Contains("REFINE_LOOKUP"))notes.Add("Нужно уточнить сетку табличного расчёта переноса.");
        if(flags.Contains("WAVE_LOOKUP_LIMIT"))notes.Add("В волновой модели рассеяния использован край таблицы. Сравните с основной моделью и контактным потенциалом.");
        if(flags.Contains("HIGH_FIELD"))notes.Add("В базе присутствует сильное электрическое поле.");
        if(flags.Contains("UNCALIBRATED_YIELD"))notes.Add("Выход новых центров на пару в лазерной ветви требует калибровки.");
        if(flags.Contains("BEAM_ISOTHERMAL"))notes.Add("Нагрев от частиц не учтён. Для электронов взята прямая траектория. Доля выживших смещений и подвижность имплантированного водорода задаются параметрами.");
        notes.Add("Сечения захвата VOH заданы как гипотеза. Канал фиксирован. Электрические параметры после обработки сравниваются при 300 К.");
        notes.Add("Отбор требует удалить не менее 50 % активных центров в целевом слое и не менее одного центра в среднем. Пик должен попасть в слой, его вклад в положительное удаление должен быть не меньше 50 %.");
        details.Text=String.Join("\r\n\r\n",notes);details.Select(0,0);
        string caution=flags.Contains("STRONG_EXCITATION")?"Сильное возбуждение. ":"";
        if(flags.Contains("HOT_EXTRAPOLATION"))caution+="Кинетика экстраполирована. ";
        warning.Text=caution+"Отбор по критерию модели требует проверки на образце. Ограничения перечислены на вкладке «Проверки».";
    }
    protected override void Redraw(){
        if(updating||current==null)return;
        Kind k=Selected;
        bool series=UsesSelection(k);
        foreach(var b in branches)b.Enabled=series;
        early.Visible=k==Kind.Temperature;
        range.Visible=k!=Kind.Temperature;range.Enabled=!IsIV(k);
        subtract.Enabled=CanSubtract(k);
        int[] active=Enumerable.Range(0,7).Where(i=>branches[i].Checked).ToArray();
        bool zoom=k==Kind.Temperature?early.Checked:range.SelectedIndex==0;
        var data=current.Plot(k,active,zoom,subtract.Enabled&&subtract.Checked);
        if(data.Axis=="x_um"&&range.SelectedIndex==1)data=data.Window(current.Center,.5);
        graph.ShowData(data);
    }
    protected override void Example(){
        tabs.SelectedIndex=0;
        Choose(1,2,3,4);Selected=Kind.Removed;table.SelectedIndex=0;range.SelectedIndex=0;early.Checked=true;subtract.Checked=false;
        Display(new Results(Normalize(defaults)),"Показан встроенный расчёт. Для сравнения кривых снимите или установите флажки в таблице.");
    }
    void Snapshot(string directory,string id,Kind kind){SavePlot(directory,id,(int)kind);}
    void VerifyReadout(string directory,string id){ReadGrid(directory,id,States,Fields);}
    void VerifyEdits(){
        Lab.CheckSame(current.Input,Input());
        var original=graph.Current;
        fields["fca_cm2"].Text="1,45E-17";fields["width_ps"].Text="0.2";
        if(Number(Input(),"fca_cm2")!=1.45e-17||Number(Input(),"width_ps")!=.2||!Object.ReferenceEquals(original,graph.Current))
            throw new InvalidDataException("Проверьте ввод малых чисел.");
        hydrogen.SelectedIndex=2;
        if(!fields["hCenter_um"].Enabled||!fields["hSigma_um"].Enabled)throw new InvalidDataException("Профиль H недоступен.");
        hydrogen.SelectedIndex=3;
        if(fields["hydrogen_cm3"].Enabled)throw new InvalidDataException("Плотность H должна быть недоступна.");
        Example();
        foreach(string key in new[]{"pulses","mobile","density_cm3","vohP_cm2","extraField","seconds","wavelength_nm"}){
            var invalid=Input();
            invalid[key]=key=="pulses"?1.5:key=="seconds"?.001:key=="wavelength_nm"?808:-1;
            if(key=="seconds")invalid["pulses"]=1000000;
            if(key=="wavelength_nm")invalid["propagation"]="wave";
            try{Normalize(invalid);throw new InvalidOperationException("Принято некорректное поле "+key);}
            catch(InvalidDataException){}
        }
        Choose(2);branches[2].Checked=false;
        if(!branches[2].Checked)throw new InvalidDataException("Пустой набор кривых.");
    }
    void VerifyLive(string directory,bool reject){
        Example();
        string id=reject?"hot":"zero";
        if(reject){
            fields["energy_nJ"].Text="200";
            fields["fca_cm2"].Text="1.45e-17";
        }else{
            hydrogen.SelectedIndex=3;
            foreach(var key in new[]{"hydrogen_cm3","electron_cm2","proton_cm2","energy_nJ"})fields[key].Text="0";
            fields["bath_K"].Text="300";
        }
        if(!VerifyLiveRun(directory,id,reject,States))return;
        Snapshot(directory,"zero",Kind.Removed);VerifyReadout(directory,"zero");
    }
    public void Verify(string path,bool runSolver){
        path=Path.GetFullPath(path);Directory.CreateDirectory(path);
        ShowInTaskbar=false;StartPosition=FormStartPosition.Manual;Location=new Point(-8100,-8100);
        Show();Application.DoEvents();
        VerifyEdits();Example();
        for(int i=0;i<Titles.Length;i++){
            current.Plot((Kind)i,new[]{0,1,2,3,4,5,6},false,false);
            current.Plot((Kind)i,new[]{0,1,2,3,4,5,6},true,true);
        }
        Snapshot(path,"removed",Kind.Removed);
        if(runSolver){
            File.WriteAllText(Path.Combine(path,"compare-input.json"),json.Serialize(Input()),Utf8);
            VerifyReadout(path,"example");
            tabs.SelectedIndex=1;
            Snapshot(path,"heat",Kind.Heat);Snapshot(path,"temperature",Kind.Temperature);
            tabs.SelectedIndex=2;
            Snapshot(path,"damage",Kind.Damage);
            Snapshot(path,"dose",Kind.Dose);
            Snapshot(path,"hydrogen",Kind.Hydrogen);
            Choose(1,2,4,6);
            Snapshot(path,"active",Kind.Active);
            Choose(1,3,4);subtract.Checked=true;table.SelectedIndex=3;
            Snapshot(path,"dark",Kind.Removed);
            Choose(1,2,4,6);subtract.Checked=false;table.SelectedIndex=2;
            Snapshot(path,"electrons",Kind.Nppm);
            Snapshot(path,"holes",Kind.Pppm);
            range.SelectedIndex=1;table.SelectedIndex=4;Snapshot(path,"layer",Kind.Nppm);
            range.SelectedIndex=0;
            tabs.SelectedIndex=3;table.SelectedIndex=1;
            Choose(0,1,2,3,4,5,6);subtract.Checked=false;
            Snapshot(path,"iv",Kind.IV);
            Snapshot(path,"shift",Kind.Shift);
            Choose(1,2,5,6);subtract.Checked=true;
            Snapshot(path,"delta",Kind.Shift);
            tabs.SelectedIndex=4;subtract.Checked=false;range.SelectedIndex=2;
            Snapshot(path,"voh",Kind.VOH);
            Snapshot(path,"vo",Kind.VO);
            Snapshot(path,"voh2",Kind.VOH2);
            Snapshot(path,"vo2",Kind.VO2);
            tabs.SelectedIndex=5;
            Snapshot(path,"h",Kind.H);
            VerifyLive(path,false);VerifyLive(path,true);
        }
        Close();
    }
}
}
