// Compare source terms under the same pulse history. Only the local solver
// evolves defects. Subtractions below operate on the exported sample grid.
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.IO;
using System.Linq;
using System.Windows.Forms;
using Options=System.Collections.Generic.Dictionary<string,object>;
using Data=MosStudio.AnnealChart.Data;
using Line=MosStudio.AnnealChart.Line;
using Lab=MosStudio.PassivationLab;

namespace MosStudio {
sealed partial class OxygenLab : TreatmentLab<OxygenLab.Results> {
    static readonly string[] States={"before","dark","ideal","thermal","photo","both"};
    static readonly string[] Names={"Исходный","Темновой","Без рождения","Тепловой","Фотоисточник","Оба источника"};
    static readonly string[] Keys={"До","Темн.","Без новых","Тепло","Фото","Оба"};
    static readonly Color[] Colors={Slate,Ink,Teal,MosPlot.Blue,Color.FromArgb(132,70,163),Rust};
    static readonly DashStyle[] Styles={DashStyle.Dot,DashStyle.Dash,DashStyle.Solid,DashStyle.DashDot,DashStyle.Dash,DashStyle.Solid};
    static readonly string[][] Headings={
        new[]{"Удалено, %","Пик, мкм","Доля, %","ΔUкэ, мВ","Δμₙ, ppm","Δμₚ, ppm","Отбор"},
        new[]{"VO","Из старых","Из новых","VO₂","Своб. O","Создано","Ловушки"},
        new[]{"Центр n","Слой n","Мин. n","Макс. n","Рост n, %","Центр p","Слой p"},
        new[]{"Осн. n","Волна n","Ядро n","Осн. p","Волна p","Ядро p","Заряд, см⁻³"},
        new[]{"Множ. n","Множ. p","Исходно","Ушло, шт.","Доля, %","Пик, мкм","Отбор"},
        new[]{"Уцелело","Аннигиляц.","Димеры O₂","VO₂ стар.","VO₂ нов.","Своб. O","VO₂* зар."},
        new[]{"Uкэ, В","τ, нс","μₙ","μₚ","Поверх., К","В слое, К","Пик, К"},
        new[]{"Борн n","Ядро n","DFT n","Борн p","Ядро p","DFT p","ΔUкэ, мВ"},
        new[]{"μₙ до","μₙ после","Δμₙ, O₀","μₚ до","μₚ после","Δμₚ, O₀","Oᵢ, см⁻³"},
        new[]{"Борн n","DFT n","DFT s · n","Борн p","DFT p","DFT s · p","ΔUкэ, мВ"}
    };
    static readonly string[][] Fields={
        new[]{"removed_pct","peak_um","share_pct","delta_mV","ppmN","ppmP","selective"},
        new[]{"VO","oldVO","newVO","VO2","O","created","Nt_cm3"},
        new[]{"ppmN","layerNppm","minNppm","maxNppm","positiveN_pct","ppmP","layerPppm"},
        new[]{"ppmN","wavePpmN","corePpmN","ppmP","wavePpmP","corePpmP","charged_cm3"},
        new[]{"criticalScaleN","criticalScaleP","initialCount","targetCount","share_pct","peak_um","selective"},
        new[]{"created","annihilated","O2i","oldVO2","newVO2","O","vo2StarIons_cm3"},
        new[]{"Vce_V","tauLocal_ns","muN","muP","surface_K","target_K","Tmax_K"}
    };
    static readonly string[] AtomTitles={"DFT кластера · Δμ, ppm","DFT · до и после","DFT · s-канал SZV"};
    static readonly string[][] AtomKeys={
        new[]{"ppmN","corePpmN","atomPpmN","ppmP","corePpmP","atomPpmP","delta_mV"},
        new[]{"atomInitialN","atomFinalN","atomFixedON","atomInitialP","atomFinalP","atomFixedOP","O"},
        new[]{"ppmN","atomPpmN","atomSPpmN","ppmP","atomPpmP","atomSPpmP","delta_mV"}
    };
    const string Peak="Глубина пика положительного удаления в базе. Прочерк означает отсутствие пика.";
    const string Share="Вклад слоя в суммарное положительное удаление в базе.";
    const string Selection="Критерий селективности модели. Подтверждение на образце требует измерений.";
    static readonly string[][] Hints={
        new[]{"Удаление в целевом слое с учётом рождения новых дефектов. Отрицательный знак указывает на рост концентрации.",
            Peak,Share,"Сдвиг напряжения коллектор–эмиттер при рабочем токе.",
            "Изменение подвижности электронов при исходных n и p, ppm.","Изменение подвижности дырок при исходных n и p, ppm.",Selection},
        new[]{"Концентрация VO после обработки.","VO, оставшиеся от исходной популяции.","VO, появившиеся при обработке и сохранившиеся до конца опыта.",
            "Комплексы вакансия–два атома кислорода.","Оставшийся свободный кислород.","Накопленный источник дефектов.","Плотность активных ловушек."},
        new[]{"Изменение μₙ в центре, ppm.","Среднее локальных изменений μₙ по слою 1 мкм, ppm.",
            "Минимальное локальное изменение μₙ в слое, ppm.","Максимальное локальное изменение μₙ в слое, ppm.",
            "Доля толщины с ростом μₙ, %.","Изменение μₚ в центре, ppm.","Среднее локальных изменений μₚ по слою 1 мкм, ppm."},
        new[]{"Электроны, основная модель.","Электроны, волновая модель.","Электроны, волны с потенциалом нейтрального центра.",
            "Дырки, основная модель.","Дырки, волновая модель.","Дырки, волны с потенциалом нейтрального центра.","Плотность заряженных центров."},
        new[]{"Множитель длины рассеяния VO₂, при котором обнуляется Δμₙ.","Множитель длины рассеяния VO₂, при котором обнуляется Δμₚ.",
            "Начальное число активных центров в целевом объёме.","Чистое уменьшение числа активных центров в слое.",Share,Peak,Selection},
        new[]{"Накопленное число выживших пар на единицу объёма до реакции с межузельными Si.",
            "Вакансии, аннигилировавшие с межузельными Si.","Межузельные димеры кислорода.",
            "VO₂ из исходных вакансий.","VO₂ из новых вакансий.","Оставшийся свободный кислород.","Заряженные комплексы VO₂*."},
        new[]{"Напряжение коллектор–эмиттер при рабочем токе.","Время жизни в центре слоя.","Подвижность электронов, см²/(В·с).",
            "Подвижность дырок, см²/(В·с).","Максимум температуры на поверхности.","Максимум температуры в центре слоя.","Максимум температуры в образце."},
        new[]{"Электроны, приборная модель.","Электроны, модельное ядро.","Электроны, DFT кластера и приближение эффективной массы.",
            "Дырки, приборная модель.","Дырки, модельное ядро.","Дырки, DFT кластера и приближение эффективной массы.","Сдвиг напряжения в приборной модели."},
        new[]{"Подвижность электронов до обработки.","Подвижность электронов после обработки.","Δμₙ в ppm при неизменной концентрации свободного кислорода.",
            "Подвижность дырок до обработки.","Подвижность дырок после обработки.","Δμₚ в ppm при неизменной концентрации свободного кислорода.","Оставшийся свободный кислород."},
        new[]{"Электроны, приборная модель.","Электроны, локальная часть потенциала DFT.","Электроны, с учётом нелокальной части в s-канале SZV.",
            "Дырки, приборная модель.","Дырки, локальная часть потенциала DFT.","Дырки, с учётом нелокальной части в s-канале SZV.","Сдвиг напряжения в приборной модели."}
    };
    static readonly string[] Notes={
        "Таблица показывает эффекты относительно исходного состояния. Отрицательное удаление означает рост плотности.",
        "Концентрации в центре слоя, см⁻³. Часть новых дефектов успевает исчезнуть в ходе обработки.",
        "Δμ в ppm. «Рост n» показывает долю толщины с положительным изменением подвижности электронов.",
        "Изменение μ в ppm. Столбцы «Ядро» учитывают рассеяние на нейтральном потенциале.",
        "При критическом множителе длины рассеяния VO₂ изменение μ равно нулю. Прочерк означает отсутствие корня.",
        "Концентрации в центре слоя, см⁻³. Модель различает вакансии, существовавшие до отжига и возникшие при нём.",
        "Подвижности в см²/(В·с) и локальное время жизни даны в центре слоя. Параметры IGBT вычислены после охлаждения.",
        "DFT кластера, m*, фиксированные n и p. Изменения μ даны в ppm. Для ΔU используется приборная модель.",
        "Подвижность в см²/(В·с). Столбцы с O₀ показывают изменение μ в ppm при исходной плотности свободного кислорода.",
        "Δμ в ppm. DFT s учитывает нелокальный s-канал SZV, m* и фикс. n, p. ΔUкэ даёт приборная модель."
    };
    internal enum Kind { Removed, VO, oldVO, newVO, VO2, O, created, annihilated, O2i, Nppm, Pppm, IV, Shift, Sources, Heat, Temperature }
    static readonly string[] Titles={
        "Чистое удаление центров","Все центры VO","Исходные VO после отжига","Новые центры VO",
        "Комплексы VO₂","Свободный кислород","Рождение дефектов","Аннигиляция вакансий",
        "Димеры кислорода","Подвижность   ·   Δμₙ",
        "Подвижность   ·   Δμₚ","ВАХ   ·   напряжение","ВАХ   ·   сдвиг напряжения",
        "Пары до рекомбинации","Нагрев по глубине","Температура во времени"
    };
    static bool IsIV(Kind k){return k==Kind.IV||k==Kind.Shift;}
    static bool Relative(Kind k){return k<=Kind.Shift&&k!=Kind.IV;}
    internal sealed class Results : Treatment {
        public readonly Lab.Table Atom;
        public readonly int AtomViews;
        public Results(Options input,string path=null,string example="oxygen43") : base(input,path,example,States,Fields.SelectMany(t=>t),
            "x_um dx_um initial_cm3 Tmax_K thermalFP photoFP",new[]{"VO","VO2","oldVO","newVO","O","created","oldVO2","newVO2","annihilated","O2i","Removed"},"VO"){
            if(Depth["dx_um"].Any(v=>v<=0))throw new InvalidDataException("Проверьте толщины ячеек в depth.csv.");
            bool nonlocal=MetricRows.Any(r=>r.ContainsKey("atomSPpmN")||r.ContainsKey("atomSPpmP"));
            if(nonlocal||MetricRows.Any(r=>r.ContainsKey("atomPpmN")||r.ContainsKey("atomPpmP"))){
                AtomViews=nonlocal?3:2;
                Atom=new Lab.Table(MetricRows,String.Join(" ",AtomKeys.Take(AtomViews).SelectMany(a=>a).Distinct()));
                foreach(string carrier in new[]{"N","P"})for(int i=0;i<Atom.Count;i++){
                    double initial=Atom.At("atomInitial"+carrier,i),final=Atom.At("atomFinal"+carrier,i);
                    if(initial<=0||final<=0||Differs(initial,Atom.At("atomInitial"+carrier))||
                       Differs(Atom.At("atomPpm"+carrier,i),1e6*(final-initial)/initial))
                        throw new InvalidDataException("Проверьте относительное изменение подвижности DFT в metrics.csv.");
                }
            }
            ValidatePopulations();
        }
        static bool Differs(double a,double b){
            return Math.Abs(a-b)>1e-8*Math.Max(1,Math.Max(Math.Abs(a),Math.Abs(b)));
        }
        // A valid CSV can still be paired with a different simulation. Check
        // tagged populations and the same disk average in both tables before
        // replacing a displayed run. Diffusion precludes a local mass check.
        void ValidatePopulations(){
            var species=new[]{"VO","oldVO","newVO","VO2","oldVO2","newVO2","O","created","O2i","annihilated"};
            double fraction=Number(Input,"vo2StarFraction");
            int center=Enumerable.Range(0,Depth.Count).OrderBy(k=>Math.Abs(Depth.At("x_um",k)-Center)).First();
            for(int i=0;i<States.Length;i++){
                string state=States[i];
                foreach(string k in species){
                    double[] profile=Depth[state+k];
                    if(profile.Any(v=>v<0)||Differs(profile[center],Metrics.At(k,i)))
                        throw new InvalidDataException("Проверьте концентрацию "+state+k+" в depth.csv и metrics.csv.");
                }
                double[] vo=Depth[state+"VO"],vo2=Depth[state+"VO2"],initial=Depth["initial_cm3"];
                double[] old=Depth[state+"oldVO"],fresh=Depth[state+"newVO"],removed=Depth[state+"Removed"];
                double[] bound=Depth[state+"oldVO2"],recent=Depth[state+"newVO2"];
                if(Differs(Metrics.At("Nt_cm3",i),vo[center]+fraction*vo2[center]))
                    throw new InvalidDataException("Проверьте активную долю VO₂* для "+state+".");
                for(int k=0;k<Depth.Count;k++){
                    // Negative removal can exceed the tiny initial Gaussian
                    // tail by many orders. Bound roundoff by both populations.
                    double active=vo[k]+fraction*vo2[k];
                    if(Differs(vo[k],old[k]+fresh[k])||Differs(vo2[k],bound[k]+recent[k])||
                       Math.Abs(initial[k]-active-removed[k])>1e-10*Math.Max(1,initial[k]+active))
                        throw new InvalidDataException("Нарушен баланс VO или VO₂ для "+state+" в строке "+(k+2)+".");
                }
            }
        }
        public Data Plot(Kind kind,int[] active,int window,int reference,bool early){
            if(kind==Kind.Temperature)return TimeSeries(early);
            bool iv=IsIV(kind),shift=kind==Kind.Shift,mobility=kind==Kind.Nppm||kind==Kind.Pppm;
            var samples=iv?Iv:mobility?Transport:Depth;
            string axis=iv?"J_Acm2":"x_um",title=iv?"Плотность тока, А/см²":"Глубина от эмиттера, мкм";
            string unit=shift?"мВ":iv?"В":mobility?"ppm":"см⁻³",note="";
            Line[] lines;
            if(kind==Kind.Heat){
                unit="К";note="Максимальная температура при лазерном воздействии.";
                lines=new[]{new Line("Tmax_K","Пик температуры",Rust,Depth["Tmax_K"])};
            }else if(kind==Kind.Sources){
                lines=new[]{new Line("thermalFP","Тепловой",MosPlot.Blue,Depth["thermalFP"]),
                    new Line("photoFP","Фотоисточник",Colors[4],Depth["photoFP"],DashStyle.Dash)};
                note="Суммарное рождение пар Френкеля до учёта выживания.";
            }else{
                string suffix=iv?"_V":kind.ToString();
                if(!Relative(kind))reference=0;
                lines=active.Select(i=>{
                    string key=States[i]+suffix;
                    double[] values=samples[key];
                    if(reference!=0||shift){
                        string control=States[reference];
                        values=values.Zip(samples[control+suffix],(a,b)=>(a-b)*(shift?1000:1)).ToArray();
                        key=States[i]+(shift?"_mV":suffix)+"_minus_"+control;
                    }
                    return new Line(key,Keys[i],Colors[i],values,Styles[i]);
                }).ToArray();
                if(reference!=0)note=reference==1?"Вычтена темновая ветвь. ":"Вычтена ветвь без рождения. ";
                if(kind==Kind.Removed)note+="Положительные значения соответствуют удалению, отрицательные — росту.";
                if(kind==Kind.newVO)note+="Новые VO, сохранившиеся в конце обработки.";
                if(mobility)note+="Исходные n и p фиксированы. 1 ppm = 0,0001 %.";
                if(kind==Kind.IV)note="Пунктир обозначает рабочий ток.";
                if(shift)note+="Сдвиг Uкэ при той же плотности тока.";
                if(note.Length==0)note="Выделен слой толщиной 1 мкм с центром на глубине "+Num(Center)+" мкм.";
            }
            var trace=new Data(axis,title,unit,samples[axis],lines){Marker=iv?Current:Center,MarkerRadius=iv?0:.5,Note=note};
            if(iv||window==2)return trace;
            return trace.Window(Center,window==1?.5:Math.Max(6,Math.Min(26,3*Number(Input,"sigma_um"))));
        }
    }

    readonly ComboBox subtract=new ComboBox();
    readonly Button pesola=new Button(),hypothesis=new Button();
    Kind Selected {get{return (Kind)chart.SelectedIndex;}}
    protected override string Stem {get{return "oxygen-"+Selected.ToString().ToLowerInvariant()+
        (subtract.Enabled&&subtract.SelectedIndex>0?"-minus-"+States[subtract.SelectedIndex]:"");}}
    public OxygenLab() : base("oxygen","Пассивация VO в кремниевом IGBT","VO + Oᵢ","oxygen43",States.Length){
        defaults["refinement"]=0;defaults["beta_cmGW"]=-1;
        Initialize();
    }
    protected override Results CreateResults(Options input,string path){return new Results(input,path);}
    protected override void Workspace(){
        reset.Text="Пример 2.23";
        help.SetToolTip(reset,"Сопоставить со старым примером при энергии связи 1,6 эВ.");
        importMenu.Items.Add(new ToolStripSeparator());
        importMenu.Items.Add("Сетки · встроенный расчёт 1,0 эВ",null,delegate{Primary();});
        importMenu.Items.Add("Контроль при 500 К · β ≈ 1,472 см/ГВт",null,delegate{HotExample();});
        importMenu.Items.Add("Пассивация на оси · 338 нДж · сетка 3",null,delegate{AxisExample();});
        var mesh=ActionAt(reset.Parent,new Button(),"Сетки · 1 эВ",308,14,141,Teal,OpenMesh);
        mesh.Anchor=TR;mesh.Enabled=reset.Enabled;
        reset.EnabledChanged+=delegate{mesh.Enabled=reset.Enabled;};
        help.SetToolTip(mesh,"Сравнить четыре сетки при одной энергии связи. Загрузить расчёт или параметры отдельной сетки.");
        Choice(this,chart,400,80,237,"График",Titles);chart.MaxDropDownItems=Titles.Length;
        Choice(this,range,647,80,137,"Окно глубины","Вблизи слоя","Слой 1 мкм","Весь профиль");
        early.Text="Начало нагрева";early.SetBounds(648,77,144,31);early.Checked=true;early.Visible=false;Controls.Add(early);
        Choice(this,subtract,794,80,198,"Сравнение на графике","Без вычитания","Вычесть темновой","Вычесть без рождения");
        subtract.SelectedIndexChanged+=delegate{Redraw();};
        help.SetToolTip(subtract,"Вычитание применяется к графику и его CSV. Для сдвига Uкэ по умолчанию вычитается исходная ВАХ.");
        Choice(this,table,1002,80,212,"Показатели таблицы","Эффект обработки","Дефекты, см⁻³","Слой 1 мкм · Δμ, ppm","Рассеяние · Δμ, ppm","Пороги и число центров","Судьба вакансий, см⁻³","Параметры IGBT");
        table.Anchor=TR;
        Grid(Names,Colors);
    }
    protected override void Editor(TabPage layer){
        Field(layer,"barrierVO_eV","Барьер миграции VO, эВ",4,1.2,2.4);
        Field(layer,"bind_eV","Энергия связи VO₂, эВ",5,.5,4);
        Field(layer,"reverseScale","Распад VO₂, множитель",6,0,100);
        LabelAt(layer,"Энергия связи   ·   VO + O ⇄ VO₂",10,246,308,28,bold,Teal);
        ActionAt(layer,pesola,"Pesola · 1,0 эВ",10,278,145,Slate,delegate{fields["bind_eV"].Text="1,0";});
        ActionAt(layer,hypothesis,"Гипотеза · 1,6 эВ",163,278,153,Slate,delegate{fields["bind_eV"].Text="1,6";});
        help.SetToolTip(pesola,"Pesola и соавт., таблица VI. Меняется только энергия связи VO₂ относительно VO + O.");
        help.SetToolTip(hypothesis,"Сценарий сильной связи для проверки чувствительности к распаду VO₂.");
        LabelAt(layer,"Оценка Pesola взята из таблицы VI. Кнопки меняют только энергию связи. Для сравнения нажмите «Рассчитать на CPU».",10,319,308,74,small,Slate);
        LaserPage("Пар Френкеля на фотопару",true);
        var source=Page("Рождение");
        Field(source,"fpBarrier_eV","Барьер рождения, эВ",0,2,12);
        Field(source,"fpAttempt_s1","Частота попыток, с⁻¹",1,0,1e16);
        Field(source,"fpOrder","Порядок по плотности",2,1,3);
        Field(source,"fpRef_cm3","Опорная плотность, см⁻³",3,1e15,1e22);
        Field(source,"survival","Уцелевшие пары, доля",4,0,1);
        Field(source,"iReturn","Возврат Siᵢ, доля",5,0,1);
        LabelAt(source,"Пары Френкеля",10,223,308,30,bold,Teal);
        LabelAt(source,"Тепловой источник зависит от барьера и частоты попыток. Для фотоисточника задайте выход пар на вкладке «Лазер». Возврат межузельных атомов кремния учитывает их реакцию с VO и VO₂.",10,254,308,133,regular,Slate);
        var device=DevicePage(true);
        Field(device,"vo2Scale","Длина рассеяния VO₂, ×",6,0,4);
        Field(device,"vo2StarFraction","Доля VO₂* при 300 К",7,0,1);
        var model=Page("Справка");
        LabelAt(model,"Как сравнивать ветви",10,7,310,30,bold,Teal);
        LabelAt(model,"Темновой контроль проходит ту же выдержку без лазера. В четырёх лазерных опытах меняется только источник новых дефектов.\r\n\r\n"+
            "Сопоставьте «Без рождения» и «Оба источника». Чтобы выделить вклад новых дефектов, выберите «Вычесть без рождения» над графиком.\r\n\r\n"+
            "Пик показывает глубину наибольшего удаления, доля показывает вклад слоя в удаление по базе. Изменения в таблице всегда отсчитаны от исходного состояния. Наведите мышь на ячейку, чтобы увидеть точное значение.",10,41,306,354,regular,Ink);
    }
    protected override void UpdateFields(){
        base.UpdateFields();
        double order,density,binding;
        bool known=ReadField("bind_eV",out binding);
        pesola.BackColor=known&&binding==1?Teal:Slate;
        hypothesis.BackColor=known&&binding==1.6?Teal:Slate;
        bool valid=ReadField("fpRef_cm3",out density)&&density>=limits["fpRef_cm3"][0]&&density<=limits["fpRef_cm3"][1];
        fields["fpRef_cm3"].Enabled=!valid||!ReadField("fpOrder",out order)||order!=1;
    }
    protected override void Readout(){
        if(current==null||updating)return;
        int mode=table.SelectedIndex;
        if(mode<0)return;
        bool atom=mode>=Fields.Length;
        RenderGrid(Names,Headings[mode],atom?AtomKeys[mode-Fields.Length]:Fields[mode],Hints[mode],j=>atom?current.Atom:current.Metrics);
        for(int i=0;i<States.Length;i++){
            string note="Уменьшение числа центров в слое (до − после)   "+Num(current.Metrics.At("targetCount",i));
            if(!String.IsNullOrEmpty(current.Flags[i]))note+="\r\n"+current.Flags[i].Replace("|","  ·  ");
            help.SetToolTip(branches[i],note);
        }
        description.Text=Notes[mode];
    }
    protected override void Diagnostics(Results data){
        var flags=new HashSet<string>(data.Flags.SelectMany(s=>s.Split('|')).Where(s=>s.Length>0));
        var notes=new List<string>();
        double refine=Number(data.Input,"refinement");
        notes.Add("Сетка "+Num(Number(data.Input,"quality"))+(refine==0?" · расчёт 2.23 без дополнительного сгущения.":" · сгущение z, r и t уровня "+Num(refine)+"."));
        double beta=Number(data.Input,"beta_cmGW");
        if(beta>=0)notes.Add("Коэффициент двухфотонного поглощения задан вручную, β = "+Num(beta)+" см/ГВт.");
        else if(Number(data.Input,"wavelength_nm")==1550&&Number(data.Input,"bath_K")==500)
            notes.Add("Коэффициент двухфотонного поглощения β = 0,8 см/ГВт взят при 300 К. Влияние подогрева до 500 К можно проверить через «Открыть» → «Контроль при 500 К».");
        int wanted=Fields.Length+data.AtomViews;
        if(table.SelectedIndex>=wanted)table.SelectedIndex=3;
        while(table.Items.Count>wanted)table.Items.RemoveAt(table.Items.Count-1);
        while(table.Items.Count<wanted)table.Items.Add(AtomTitles[table.Items.Count-Fields.Length]);
        if(data.Atom!=null){
            notes.Add("Оценка DFT использует потенциал кластера и приближение эффективной массы. Для сопоставления фиксированы n и p исходного режима при 100 А/см², 8 мкм и 300 К. ВАХ рассчитывается приборной моделью.");
        }
        double binding=Number(data.Input,"bind_eV");
        notes.Add(binding==1?"Энергия связи VO₂ равна 1,0 эВ по расчёту Pesola и соавт. (таблица VI).":
            "Энергия связи VO₂ "+Num(binding)+" эВ задана как гипотеза. Проверьте результат при 1,0 эВ по Pesola и соавт.");
        if(flags.Contains("STRONG_EXCITATION"))notes.Add("Сильное возбуждение. Чувствительность к оптике и плотности плазмы требует проверки.");
        if(flags.Contains("HOT_EXTRAPOLATION"))notes.Add("Кинетика экстраполирована за диапазон измерений.");
        if(flags.Contains("FAST_PER_PULSE"))notes.Add("Реакция за импульс значительна. Нужно проверить усреднение по периоду.");
        if(flags.Contains("WAVE_LOOKUP_LIMIT"))notes.Add("Для волнового расчёта достигнута граница таблицы. Проверьте зависимость результата от модели рассеяния.");
        if(flags.Contains("REFINE_FIELD"))notes.Add("Проверьте размер окна и сходимость по шагу распространения поля.");
        if(flags.Contains("YIELD_CAPPED"))notes.Add("Достигнут верхний предел выхода дефектов на фотопару.");
        if(flags.Contains("FINITE_OXYGEN"))notes.Add("Расход кислорода на образование VO существенен.");
        if(flags.Contains("COOLING_LIMIT"))notes.Add("К следующему импульсу возможно неполное охлаждение.");
        notes.Add("В удалении учтены вновь возникшие VO и активная доля VO₂*. Концентрации в центре усредняются по диску заданного радиуса.");
        notes.Add("Отбор требует удалить в слое не менее 50 % активных центров и хотя бы один центр в среднем. Пик должен быть в слое, а его вклад в положительное удаление по базе должен составить не менее 50 %.");
        notes.Add("Барьер рождения и выход пар Френкеля требуют калибровки для конкретного образца и режима лазера.");
        notes.Add("Знак изменения подвижности зависит от рассеяния на VO₂ и доли VO₂* после охлаждения. Канал фиксирован.");
        if(flags.Count>0)notes.Add("Метки расчёта\r\n"+String.Join("\r\n",flags.OrderBy(s=>s)));
        details.Text=String.Join("\r\n\r\n",notes);details.Select(0,0);
        string energy=binding==1?"Pesola · 1,0 эВ. ":"Гипотеза связи VO₂ · "+Num(binding)+" эВ. ";
        warning.Text=energy+(flags.Contains("STRONG_EXCITATION")?"Сильное возбуждение. ":"")+"Выход дефектов и рассеяние на VO₂ требуют проверки на образце.";
    }
    protected override void Redraw(){
        if(updating||current==null)return;
        Kind k=Selected;
        foreach(var b in branches)b.Enabled=k<=Kind.Shift;
        early.Visible=k==Kind.Temperature;
        range.Visible=k!=Kind.Temperature;range.Enabled=!IsIV(k);
        subtract.Enabled=Relative(k);
        int[] active=Enumerable.Range(0,States.Length).Where(i=>branches[i].Checked).ToArray();
        graph.ShowData(current.Plot(k,active,range.SelectedIndex,subtract.SelectedIndex,early.Checked));
    }
    protected override void Example(){
        if(current==null){Primary();return;}
        tabs.SelectedIndex=0;
        Choose(1,2,5);chart.SelectedIndex=0;table.SelectedIndex=0;range.SelectedIndex=0;early.Checked=true;subtract.SelectedIndex=0;
        Display(new Results(Normalize(defaults)),"Показан встроенный расчёт. Флажки в таблице выбирают кривые на графике.");
    }
    void Primary(){
        var series=ReadSeries();ShowMesh(series,series.ExampleLevel);
    }
    void AxisExample(){
        using(var reader=Lab.Resource("oxygen44-axisjson")){
            var input=Normalize(json.Deserialize<Options>(reader.ReadToEnd()));
            Choose(1,2,5);chart.SelectedIndex=0;range.SelectedIndex=0;subtract.SelectedIndex=0;
            Display(new Results(input,null,"oxygen44-axis"),"338 нДж, 600 000 импульсов при 500 К. Профиль усреднён по диску 0,20 мкм. Центральное кольцо рассчитано отдельно в axis44.csv.");
            table.SelectedIndex=Fields.Length+2;tabs.SelectedIndex=3;
        }
    }
    void HotExample(){
        using(var reader=Lab.Resource("oxygen44hotjson"))Apply(Normalize(json.Deserialize<Options>(reader.ReadToEnd())));
        tabs.SelectedIndex=1;Stale("Загружен контроль при 500 К.");
    }
    void VerifyEdits(){
        Lab.CheckSame(current.Input,Input());
        var original=graph.Current;
        fields["focus_um"].Text="8,4";
        var expected=Input();
        pesola.PerformClick();expected["bind_eV"]=1.0;Lab.CheckSame(expected,Input());
        hypothesis.PerformClick();expected["bind_eV"]=1.6;Lab.CheckSame(expected,Input());
        fields["fpOrder"].Text="2";fields["fpRef_cm3"].Text="1,3E+20";fields["iReturn"].Text="0.2";
        if(!fields["fpRef_cm3"].Enabled||Number(Input(),"fpRef_cm3")!=1.3e20||Number(Input(),"iReturn")!=.2||
            !Object.ReferenceEquals(original,graph.Current))throw new InvalidDataException("Проверьте ввод параметров источника.");
        fields["fpOrder"].Text="1";
        if(fields["fpRef_cm3"].Enabled)throw new InvalidDataException("Проверьте зависимость от порядка процесса.");
        fields["pulses"].Text="10000000";fields["seconds"].Text="200";fields["beta_cmGW"].Text="0";
        if(Number(Input(),"beta_cmGW")!=0||Number(Input(),"pulses")!=1e7)throw new InvalidDataException("Проверьте ввод β или длины серии.");
        foreach(string key in new[]{"fpOrder","fpRef_cm3","fpBarrier_eV","vo2Scale","iReturn","vo2StarFraction","bind_eV","reverseScale","other","refinement","pulses","beta_cmGW"}){
            var invalid=Input();
            invalid[key]=key=="fpOrder"||key=="refinement"?1.5:key=="vo2Scale"?5:key=="vo2StarFraction"?1.1:key=="pulses"?10000001:key=="beta_cmGW"?-.5:-1;
            try{Normalize(invalid);throw new InvalidOperationException("Принято некорректное поле "+key);}
            catch(InvalidDataException){}
        }
        Choose(2);branches[2].Checked=false;
        if(!branches[2].Checked)throw new InvalidDataException("Пустой набор кривых.");
    }
    void Snapshot(string directory,string id,Kind kind){SavePlot(directory,id,(int)kind);}
    public void Verify(string path,bool runSolver){
        path=Path.GetFullPath(path);Directory.CreateDirectory(path);
        ShowInTaskbar=false;StartPosition=FormStartPosition.Manual;Location=new Point(-8100,-8100);
        Show();Application.DoEvents();
        Lab.CheckSame(current.Input,Input());
        if(current.Atom==null||Number(current.Input,"bind_eV")!=1)throw new InvalidDataException("Проверьте начальную загрузку примера 1,0 эВ.");
        if(runSolver){
            var displayed=current;
            HotExample();
            if(current!=displayed||Number(Input(),"beta_cmGW")<=0)throw new InvalidDataException("Неверная загрузка контроля 500 К.");
            File.WriteAllText(Path.Combine(path,"oxygen-high-beta.json"),json.Serialize(Input()),Utf8);
            AxisExample();
            Lab.CheckSame(current.Input,Input());
            if(Number(current.Input,"energy_nJ")!=338||current.AtomViews!=3||Number(current.Input,"refinement")!=3)
                throw new InvalidDataException("Проверьте встроенный пример при 338 нДж.");
            File.WriteAllText(Path.Combine(path,"oxygen-axis.json"),json.Serialize(Input()),Utf8);
        }
        Example();VerifyEdits();Example();
        Snapshot(path,"removed",Kind.Removed);
        if(runSolver){
            File.WriteAllText(Path.Combine(path,"oxygen-input.json"),json.Serialize(Input()),Utf8);
            ReadGrid(path,"example",States,Fields);
            VerifyMesh(path);Example();
            tabs.SelectedIndex=1;table.SelectedIndex=6;
            Snapshot(path,"heat",Kind.Heat);Snapshot(path,"temperature",Kind.Temperature);
            tabs.SelectedIndex=2;table.SelectedIndex=1;
            Snapshot(path,"sources",Kind.Sources);
            Choose(3,4,5);Snapshot(path,"created",Kind.created);Snapshot(path,"new",Kind.newVO);
            Choose(0,1,2,3,4,5);range.SelectedIndex=2;table.SelectedIndex=5;
            foreach(var kind in new[]{Kind.oldVO,Kind.VO,Kind.VO2,Kind.O,Kind.annihilated,Kind.O2i})
                Snapshot(path,kind.ToString().ToLowerInvariant(),kind);
            range.SelectedIndex=0;
            tabs.SelectedIndex=3;table.SelectedIndex=3;
            Choose(1,2,5);
            Snapshot(path,"electrons",Kind.Nppm);Snapshot(path,"holes",Kind.Pppm);
            range.SelectedIndex=1;table.SelectedIndex=2;
            Snapshot(path,"layer",Kind.Nppm);
            subtract.SelectedIndex=2;table.SelectedIndex=4;
            Choose(3,4,5);Snapshot(path,"loss",Kind.Nppm);
            subtract.SelectedIndex=1;range.SelectedIndex=0;
            Choose(1,2,5);Snapshot(path,"dark",Kind.Removed);
            subtract.SelectedIndex=0;table.SelectedIndex=6;
            Choose(0,1,2,3,4,5);Snapshot(path,"iv",Kind.IV);Snapshot(path,"shift",Kind.Shift);
            subtract.SelectedIndex=2;Choose(3,4,5);
            Snapshot(path,"delta",Kind.Shift);
            Example();fields["energy_nJ"].Text="0";fields["bath_K"].Text="300";
            VerifyLiveRun(path,"zero",false,States);
            Snapshot(path,"zero",Kind.Removed);ReadGrid(path,"zero",States,Fields);
            Example();
            fields["survival"].Text="0,1";
            VerifyLiveRun(path,"damage",false,States);
            tabs.SelectedIndex=2;
            Snapshot(path,"damage",Kind.Removed);ReadGrid(path,"damage",States,Fields);
            var mismatch=new Options(current.Input);
            mismatch["vo2StarFraction"]=1;
            try{new Results(mismatch,output);throw new InvalidOperationException("Принята неверная активная доля VO₂*.");}
            catch(InvalidDataException){}
            Example();pesola.PerformClick();
            VerifyLiveRun(path,"pesola",false,States);
            Snapshot(path,"pesola",Kind.Removed);ReadGrid(path,"pesola",States,Fields);
            Example();fields["energy_nJ"].Text="200";
            VerifyLiveRun(path,"hot",true,States);
        }
        Close();
    }
}
}
