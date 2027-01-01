// Seven treatment histories, one target layer and a common thermal control.
// Physics and transport live in MOS-Solve. The viewer only selects samples,
// subtracts the requested control and converts display units.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Imaging;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Text;
using System.Web.Script.Serialization;
using System.Windows.Forms;
using Options=System.Collections.Generic.Dictionary<string,object>;
using Data=MosStudio.AnnealChart.Data;
using Line=MosStudio.AnnealChart.Line;
using Table=MosStudio.PassivationLab.Table;
using Lab=MosStudio.PassivationLab;

namespace MosStudio {
sealed class CompareLab : Form {
    static readonly CultureInfo Inv=CultureInfo.InvariantCulture;
    static readonly Encoding Utf8=new UTF8Encoding(false);
    static readonly Color Ink=MosPlot.Ink,Teal=MosPlot.Teal,Slate=MosPlot.Slate,Rust=MosPlot.Rust;
    static readonly string[] States={"before","dark","laser","electron","proton","eLaser","pLaser"};
    static readonly string[] Names={"Исходный","Темновой","Лазер","Электроны","Протоны","e⁻ + лазер","p + лазер"};
    static readonly string[] Keys={"До","Темн.","Лазер","e⁻","p","e⁻ + Л","p + Л"};
    static readonly Color[] Colors={Slate,Ink,Rust,MosPlot.Blue,Teal,Color.FromArgb(132,70,163),Color.FromArgb(161,110,15)};
    static readonly DashStyle[] Styles={DashStyle.Dot,DashStyle.Dash,DashStyle.Solid,DashStyle.Solid,
        DashStyle.Solid,DashStyle.DashDot,DashStyle.DashDot};
    static readonly string[] Hydrogen={"bulk","surface","layer","none"},Absorption={"thermal","cold"},Propagation={"wave","rays"};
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
    enum Kind { Removed, Active, VO, VOH, VOH2, VO2, H, Nppm, Pppm, IV, Shift, Damage, Dose, Hydrogen, Heat, Temperature }
    static readonly string[] Titles={
        "Чистое удаление центров","Активные центры","Вакансия–кислород   ·   VO",
        "Комплексы VOH","Комплексы VOH₂","Комплексы VO₂","Свободный водород","Подвижность   ·   Δμₙ",
        "Подвижность   ·   Δμₚ","ВАХ   ·   напряжение","ВАХ   ·   сдвиг напряжения",
        "Новые дефекты от частиц","Энергия по глубине","Водород до обработки",
        "Нагрев по глубине","Температура во времени"
    };
    static double Number(Options p,string k){return Convert.ToDouble(p[k],Inv);}
    static string Num(double x){return Lab.Num(x);}
    static bool IsIV(Kind k){return k==Kind.IV||k==Kind.Shift;}
    static bool UsesSelection(Kind k){return k<=Kind.Shift;}
    static bool CanSubtract(Kind k){return UsesSelection(k)&&k!=Kind.IV;}
    static string Order(string suffix){return String.Join(" ",States.Select(s=>s+suffix));}

    sealed class Results {
        public readonly Options Input;
        public readonly string Folder;
        public readonly Table Metrics,Micro,Depth,Transport,Iv,Thermal;
        public readonly string[] Flags;
        public double Center {get{return Number(Input,"center_um");}}
        public double Current {get{return Number(Input,"current_Acm2");}}
        public Results(Options input,string path=null){
            Input=input;Folder=path;
            bool builtIn=path==null;
            string source=path??"compare42";
            var rows=Lab.Rows(source,builtIn,"metrics");
            if(rows.Count!=States.Length||!rows.All(r=>r.ContainsKey("state")&&r.ContainsKey("flags"))||
               States.Any(s=>rows.Count(r=>r["state"]==s)!=1))throw new InvalidDataException("Проверьте семь режимов в metrics.csv.");
            rows=States.Select(s=>rows.First(r=>r["state"]==s)).ToList();
            Flags=rows.Select(r=>r["flags"]).ToArray();
            Metrics=new Table(rows,String.Join(" ",Fields[0].Concat(Fields[1]).Concat(Fields[3]).Concat(Fields[4]).Distinct())+" surface_K");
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
            string columns="x_um initial_cm3 H0_cm3 Tmax_K eDamage_cm3 pDamage_cm3 implant_cm3 eDose_Jcm3 pDose_Jcm3 laserDose_Jcm3";
            foreach(string k in new[]{"Active","VO","VOH","VOH2","VO2","H","Removed"})columns+=" "+Order(k);
            var profile=Lab.Rows(source,builtIn,"depth");
            Depth=new Table(profile,columns,"x_um");
            // Mobility is undefined in the first micron. Keep the actual
            // transport mesh and leave the emitter out of the plot and CSV.
            var bulk=profile.Where((r,i)=>Depth.At("x_um",i)>=1).ToList();
            Transport=new Table(bulk,"x_um "+Order("Nppm")+" "+Order("Pppm"),"x_um");
            Iv=new Table(Lab.Rows(source,builtIn,"iv"),"J_Acm2 "+Order("_V"),"J_Acm2");
            Thermal=new Table(Lab.Rows(source,builtIn,"thermal"),"time_ns axis_K surface_K mean_K","time_ns");
            Validate();
        }
        void Validate(){
            if(Depth.At("x_um")>Center||Depth["x_um"].Last()<Center||Iv.At("J_Acm2")<0||
               Iv["J_Acm2"].Last()<Current-1e-8||Thermal.At("time_ns")<0)
                throw new InvalidDataException("Сетка не охватывает выбранный слой или рабочую точку.");
            int point=Array.FindIndex(Iv["J_Acm2"],j=>Math.Abs(j-Current)<1e-10);
            if(point<0)throw new InvalidDataException("В таблице ВАХ нет рабочей точки.");
            for(int i=0;i<States.Length;i++){
                double flag=Metrics.At("selective",i),peak=Metrics.At("peak_um",i);
                double mv=1000*(Metrics.At("Vce_V",i)-Metrics.At("Vce_V"));
                if((flag!=0&&flag!=1)||peak<0&&peak!=-1||Metrics.At("muN",i)<=0||Metrics.At("muP",i)<=0||
                   Metrics.At("tauLocal_ns",i)<=0||Math.Abs(mv-Metrics.At("delta_mV",i))>1e-6*Math.Max(1,Math.Abs(mv))||
                   Math.Abs(Metrics.At("Vce_V",i)-Iv.At(States[i]+"_V",point))>1e-8||
                   Depth[States[i]+"Active"].Any(v=>v<0))throw new InvalidDataException("Несогласованные данные режима «"+Names[i]+"».");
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
        Data TimeSeries(bool zoom){
            double[] time=Thermal["time_ns"];
            bool ps=zoom&&Number(Input,"width_ps")<=10;
            var trace=new Data(ps?"time_ps":"time_ns",ps?"Время, пс":"Время, нс","К",
                ps?time.Select(t=>t*1000).ToArray():time,
                new Line("axis_K","Ось в центре слоя",Rust,Thermal["axis_K"]),
                new Line("mean_K","Средняя по пятну",Teal,Thermal["mean_K"],DashStyle.Dash),
                new Line("surface_K","Поверхность",MosPlot.Blue,Thermal["surface_K"],DashStyle.Dot));
            trace.Note="Температура за один лазерный импульс. Радиус усреднения "+Num(Number(Input,"radius_um"))+" мкм.";
            if(!zoom)return trace;
            double end=trace.X[0]+Math.Max(12*Number(Input,"width_ps"),6)*(ps?1:.001);
            return trace.Window(trace.X[0],end-trace.X[0]);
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

    const AnchorStyles TR=AnchorStyles.Top|AnchorStyles.Right,LR=AnchorStyles.Left|AnchorStyles.Right;
    readonly Font heading=new Font("Segoe UI Semibold",16f),bold=new Font("Segoe UI Semibold",10f),
        regular=new Font("Segoe UI",10f),small=new Font("Segoe UI",9f);
    readonly ComboBox chart=new ComboBox(),table=new ComboBox(),hydrogen=new ComboBox(),alpha=new ComboBox(),propagation=new ComboBox();
    readonly Button open=new Button(),save=new Button(),reset=new Button(),run=new Button(),folder=new Button();
    readonly CheckBox[] branches=new CheckBox[7];
    readonly ComboBox range=new ComboBox();
    readonly CheckBox early=new CheckBox(),subtract=new CheckBox();
    readonly Label[] columns=new Label[7];
    readonly Label[,] cells=new Label[7,7];
    readonly TabControl tabs=new TabControl();
    readonly AnnealChart graph=new AnnealChart();
    readonly TextBox details=new TextBox();
    readonly ToolTip help=new ToolTip{AutoPopDelay=12000};
    readonly ContextMenuStrip importMenu=new ContextMenuStrip();
    readonly Dictionary<string,TextBox> fields=new Dictionary<string,TextBox>();
    readonly Dictionary<string,double[]> limits=new Dictionary<string,double[]>();
    readonly Timer timer=new Timer{Interval=150};
    readonly JavaScriptSerializer json=new JavaScriptSerializer{MaxJsonLength=65536,RecursionLimit=6};
    readonly Options defaults;
    Label status,caption,warning,description,interval,layerInfo;
    bool updating;
    Results current;
    Options pending;
    Process job;
    string output;
    volatile string message;
    Kind Selected {get{return (Kind)chart.SelectedIndex;}set{chart.SelectedIndex=(int)value;}}
    Label LabelAt(Control parent,string text,int x,int y,int w,int h,Font font,Color color){
        var label=new Label{Text=text,Font=font,ForeColor=color,TextAlign=ContentAlignment.MiddleLeft,AutoEllipsis=true};
        label.SetBounds(x,y,w,h);parent.Controls.Add(label);return label;
    }
    void Choice(Control parent,ComboBox combo,int x,int y,int w,string accessible,params string[] names){
        combo.DropDownStyle=ComboBoxStyle.DropDownList;combo.Font=regular;combo.AccessibleName=accessible;
        combo.Items.AddRange(names);combo.SelectedIndex=0;combo.SetBounds(x,y,w,30);parent.Controls.Add(combo);
    }
    Button ActionAt(Control parent,Button b,string name,int x,int y,int w,Color color,EventHandler click){
        b.Text=name;b.SetBounds(x,y,w,34);b.Font=bold;b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.BackColor=color;b.ForeColor=Color.White;b.Cursor=Cursors.Hand;b.Click+=click;
        parent.Controls.Add(b);return b;
    }
    public CompareLab(){
        Text="MOS Studio "+Assembly.GetExecutingAssembly().GetName().Version.ToString(2)+"    /    Сравнение пучков в IGBT";
        AutoScaleMode=AutoScaleMode.None;StartPosition=FormStartPosition.CenterScreen;
        Font=regular;BackColor=MosPlot.Paper;ForeColor=Ink;ClientSize=new Size(1232,712);MinimumSize=Size;
        var top=new Panel{Dock=DockStyle.Top,Height=62,BackColor=Ink};Controls.Add(top);
        LabelAt(top,"MOS Studio",19,5,157,50,heading,Color.White);
        LabelAt(top,"IGBT    /    СРАВНЕНИЕ ПУЧКОВ",170,9,270,44,regular,Color.FromArgb(167,217,211));
        importMenu.Items.Add("Задание JSON…",null,delegate{Open(false);});
        importMenu.Items.Add("Результаты расчёта…",null,delegate{Open(true);});
        ActionAt(top,reset,"Пример 8 мкм",461,14,140,Teal,delegate{Example();}).Anchor=TR;
        ActionAt(top,open,"Открыть   ▾",613,14,134,Slate,delegate{importMenu.Show(open,0,open.Height);}).Anchor=TR;
        ActionAt(top,save,"Сохранить JSON",759,14,160,Slate,Save).Anchor=TR;
        ActionAt(top,new Button(),"CSV графика",931,14,137,Slate,Export).Anchor=TR;
        ActionAt(top,new Button(),"Снимок PNG",1080,14,134,Slate,ImageExport).Anchor=TR;
        using(var reader=Lab.Resource("compare42json"))defaults=json.Deserialize<Options>(reader.ReadToEnd());
        Editor();Workspace();
        chart.SelectedIndexChanged+=delegate{Redraw();};
        table.SelectedIndexChanged+=delegate{Readout();};
        range.SelectedIndexChanged+=delegate{Redraw();};early.CheckedChanged+=delegate{Redraw();};
        subtract.CheckedChanged+=delegate{Redraw();};
        hydrogen.SelectedIndexChanged+=Changed;alpha.SelectedIndexChanged+=Changed;propagation.SelectedIndexChanged+=Changed;
        timer.Tick+=Watch;
        Example();
    }
    void Workspace(){
        Choice(this,chart,400,80,254,"График",Titles);chart.MaxDropDownItems=Titles.Length;
        Choice(this,range,666,80,146,"Окно глубины","Вблизи слоя","Слой 1 мкм","Весь профиль");
        early.Text="Начало нагрева";early.SetBounds(669,77,147,31);early.Checked=true;early.Visible=false;Controls.Add(early);
        subtract.Text="Вычесть темновой";subtract.SetBounds(826,77,170,31);Controls.Add(subtract);
        help.SetToolTip(subtract,"Вычесть темновую ветвь на графике и в его CSV. В таблице сохраняется сравнение с исходным состоянием.");
        Choice(this,table,1001,80,213,"Показатели таблицы","Эффект обработки","Параметры IGBT","Микромодели Δμ, ppm","Число центров","Слой 1 мкм · Δμ, ppm");
        table.Anchor=TR;
        var panel=new Panel{BackColor=Color.White};panel.SetBounds(400,117,814,207);panel.Anchor=LR|AnchorStyles.Top;Controls.Add(panel);
        LabelAt(panel,"Режим на графике",12,3,155,25,small,Slate);
        int[] starts={150,246,342,438,534,630,726,812};
        for(int j=0;j<7;j++){
            int x=starts[j],w=starts[j+1]-x;
            columns[j]=LabelAt(panel,"",x,3,w,25,small,Slate);
            for(int i=0;i<7;i++)cells[i,j]=LabelAt(panel,"",x,28+i*25,w,24,bold,Ink);
        }
        for(int i=0;i<7;i++){
            var b=new CheckBox{Text=Names[i],ForeColor=Colors[i],Font=bold,AccessibleName="Показать режим "+Names[i]};
            b.SetBounds(14,28+i*25,134,24);branches[i]=b;panel.Controls.Add(b);
            b.CheckedChanged+=delegate{
                if(updating)return;
                if(!branches.Any(x=>x.Checked)){b.Checked=true;return;}
                Redraw();
            };
        }
        graph.SetBounds(400,334,814,298);graph.Anchor=LR|AnchorStyles.Top|AnchorStyles.Bottom;Controls.Add(graph);
        description=LabelAt(this,"",400,636,814,28,bold,Teal);description.Anchor=LR|AnchorStyles.Bottom;
        warning=LabelAt(this,"",400,665,814,36,small,Rust);warning.Anchor=LR|AnchorStyles.Bottom;
    }
    TabPage Page(string name){
        var page=new TabPage(name){AutoScroll=true,BackColor=Color.White,Font=regular};tabs.TabPages.Add(page);return page;
    }
    void Field(Control parent,string key,string text,int line,double min,double max){
        int y=9+line*34;
        var label=LabelAt(parent,text,10,y,204,26,regular,Ink);
        var box=new TextBox{Font=regular,AccessibleName=text,TextAlign=HorizontalAlignment.Right};
        box.SetBounds(216,y+1,100,26);parent.Controls.Add(box);box.TextChanged+=Changed;
        fields.Add(key,box);limits.Add(key,new[]{min,max});
        string hint=Num(min)+" … "+Num(max);
        help.SetToolTip(box,hint);help.SetToolTip(label,hint);
    }
    void Editor(){
        var left=new Panel{BackColor=Color.White};left.SetBounds(18,78,364,617);Controls.Add(left);
        left.Anchor=AnchorStyles.Top|AnchorStyles.Left|AnchorStyles.Bottom;
        LabelAt(left,"ЦЕЛЕВОЙ СЛОЙ КРЕМНИЯ",13,3,340,26,small,Slate);
        caption=LabelAt(left,"",13,28,338,31,bold,Teal);
        tabs.SetBounds(11,63,342,435);tabs.Font=small;tabs.Padding=new Point(4,4);
        tabs.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;left.Controls.Add(tabs);
        var layer=Page("Слой");
        Field(layer,"center_um","Центр от эмиттера, мкм",0,2,30);
        Field(layer,"sigma_um","Ширина σ, мкм",1,.5,40);
        Field(layer,"density_cm3","Пик VO, см⁻³",2,1e10,1e15);
        Field(layer,"oxygen_cm3","Кислород, см⁻³",3,1e15,1e18);
        LabelAt(layer,"Водород",10,145,86,26,regular,Ink);
        Choice(layer,hydrogen,102,146,214,"Профиль водорода","Равномерно","У эмиттера до 0,2 мкм","Гауссов слой","Без исходного H");
        Field(layer,"hydrogen_cm3","Концентрация H, см⁻³",5,0,1e18);
        Field(layer,"hCenter_um","Центр H, мкм",6,0,30);
        Field(layer,"hSigma_um","Ширина σ для H, мкм",7,.1,20);
        layerInfo=LabelAt(layer,"",10,282,308,113,small,Slate);
        var laser=Page("Лазер");
        Field(laser,"wavelength_nm","Длина волны, нм",0,460,1600);
        Field(laser,"energy_nJ","Энергия импульса, нДж",1,0,1e5);
        Field(laser,"width_ps","Длительность, пс",2,.2,1e4);
        Field(laser,"focus_um","Фокус от эмиттера, мкм",3,0,50);
        Field(laser,"waist_um","Радиус пучка, мкм",4,.5,60);
        Field(laser,"pulses","Число импульсов",5,1,1e6);
        LabelAt(laser,"Поглощение",10,213,122,26,regular,Ink);
        Choice(laser,alpha,134,214,182,"Поглощение","С нагревом α(T)","При 300 К");
        Field(laser,"fca_cm2","Сечение FCA, см²",7,0,1e-15);
        Field(laser,"yieldPair","Новых центров на пару",8,0,1);
        LabelAt(laser,"Оптика",10,315,102,26,regular,Ink);
        Choice(laser,propagation,116,316,200,"Распространение","Волновая","Лучевая");
        help.SetToolTip(propagation,"Волновая модель учитывает эффект Керра и плазменную поправку Друде.");
        LabelAt(laser,"Указана энергия до отражения. При 808 нм выберите лучевую оптику.",10,348,308,50,small,Slate);
        var beam=Page("Частицы");
        Field(beam,"electron_MeV","Энергия e⁻, МэВ",0,.1,10);
        Field(beam,"electron_cm2","Флюенс e⁻, см⁻²",1,0,1e16);
        Field(beam,"proton_MeV","Энергия протонов, МэВ",3,.1,15);
        Field(beam,"proton_cm2","Флюенс протонов, см⁻²",4,0,1e16);
        Field(beam,"survival","Смещения в VO, доля",6,0,1);
        Field(beam,"mobile","Подвижный H, доля",7,0,1);
        LabelAt(beam,"Протоны создают дефекты и вносят водород. Доля выживших смещений и подвижная доля имплантированного H требуют калибровки.",10,283,308,100,regular,Slate);
        var device=Page("Режим");
        Field(device,"bath_K","Температура, К",0,300,500);
        Field(device,"seconds","Общая выдержка, с",1,.001,1e5);
        Field(device,"radius_um","Радиус области, мкм",2,.2,30);
        Field(device,"current_Acm2","Плотность тока, А/см²",3,1,300);
        Field(device,"gate_V","Затвор, В",4,8,20);
        Field(device,"tau_ns","Время жизни, нс",5,300,10000);
        Field(device,"vohN_cm2","Сечение VOH для e⁻, см²",6,1e-18,1e-12);
        Field(device,"vohP_cm2","Сечение VOH для h⁺, см²",7,1e-18,1e-12);
        Field(device,"quality","Уровень сетки",8,1,3);
        interval=LabelAt(device,"",10,319,308,74,small,Slate);
        var model=Page("Справка");
        LabelAt(model,"Как читать результат",10,7,310,30,bold,Teal);
        LabelAt(model,"В исходной ветви обработки нет. Темновой контроль проходит ту же выдержку без пучков. В комбинированных опытах частицы действуют до лазера.\r\n\r\n"+
            "Флажки в таблице меняют состав графика. Пункт «Вычесть темновой» показывает добавочный эффект пучка. Таблица всегда отсчитывает изменения от исходного состояния.\r\n\r\n"+
            "Пик — глубина максимума положительного удаления по базе. Доля — вклад целевого слоя в это удаление. Отбор отражает только критерий модели.\r\n\r\n"+
            "Подвижность дана в см²/(В·с). Для Δμ фиксируются исходные n и p.",10,41,306,354,regular,Ink);
        var limitsTab=Page("Проверки");
        LabelAt(limitsTab,"Ограничения расчёта",10,7,310,30,bold,Teal);
        details.Multiline=true;details.ReadOnly=true;details.BorderStyle=BorderStyle.None;details.ScrollBars=ScrollBars.Vertical;
        details.Font=regular;details.BackColor=Color.White;details.ForeColor=Ink;
        details.AccessibleName="Ограничения расчёта";limitsTab.Controls.Add(details);details.SetBounds(10,41,311,347);
        ActionAt(left,run,"Рассчитать на CPU",14,505,209,Teal,Calculate).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        ActionAt(left,folder,"Результаты",231,505,119,Slate,Folder).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        status=LabelAt(left,"",15,545,334,67,small,Slate);status.Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
    }

    Options Normalize(Options source){
        if(source==null)throw new InvalidDataException("Проверьте параметры опыта в формате JSON.");
        var p=new Options(defaults);
        foreach(var item in source){
            if(!defaults.ContainsKey(item.Key))throw new InvalidDataException("Неизвестный параметр "+item.Key);
            p[item.Key]=item.Value;
        }
        if(!Hydrogen.Contains(p["hMode"] as string)||!Absorption.Contains(p["alphaMode"] as string)||
           !Propagation.Contains(p["propagation"] as string))throw new InvalidDataException("Проверьте модель поглощения, оптики и профиль водорода.");
        foreach(var item in limits){
            string key=item.Key;
            object v=p[key];double[] range=item.Value;
            if(!(v is double||v is int||v is long||v is decimal))
                throw new InvalidDataException("Ожидается число в поле «"+fields[key].AccessibleName+"».");
            double x=Number(p,key);
            bool whole=key=="quality"||key=="pulses";
            if(!(x>=range[0]&&x<=range[1])||whole&&x!=Math.Floor(x))
                throw new InvalidDataException(fields[key].AccessibleName+"   ·   "+(whole?"целое число ":"")+Num(range[0])+" … "+Num(range[1]));
            p[key]=x;
        }
        if((string)p["propagation"]=="wave"&&((string)p["alphaMode"]!="cold"||Number(p,"wavelength_nm")<1200))
            throw new InvalidDataException("Для волновой оптики выберите 1200–1600 нм и поглощение при 300 К. При 808 нм доступна лучевая оптика.");
        if((string)p["alphaMode"]=="thermal"&&Number(p,"wavelength_nm")>1064)
            throw new InvalidDataException("Для α(T) нужна длина волны 460–1064 нм. Выберите поглощение при 300 К.");
        if(Number(p,"energy_nJ")>0&&Number(p,"seconds")+1e-12<2e-5*Number(p,"pulses"))
            throw new InvalidDataException("Интервал между импульсами менее 20 мкс. Увеличьте выдержку или уменьшите число импульсов.");
        return p;
    }
    void Apply(Options p){
        updating=true;
        try{
            hydrogen.SelectedIndex=Array.IndexOf(Hydrogen,(string)p["hMode"]);
            alpha.SelectedIndex=Array.IndexOf(Absorption,(string)p["alphaMode"]);
            propagation.SelectedIndex=Array.IndexOf(Propagation,(string)p["propagation"]);
            foreach(var pair in fields)pair.Value.Text=Lab.Editable(Number(p,pair.Key));
            UpdateFields();
        }finally{updating=false;}
    }
    bool ReadField(string key,out double n){
        return Double.TryParse(fields[key].Text.Replace(',','.'),NumberStyles.Float,Inv,out n)&&Math.Abs(n)<1e50;
    }
    void UpdateFields(){
        fields["hydrogen_cm3"].Enabled=hydrogen.SelectedIndex!=3;
        fields["hCenter_um"].Enabled=fields["hSigma_um"].Enabled=hydrogen.SelectedIndex==2;
        layerInfo.Text="Заливка на графике показывает слой толщиной 1 мкм. «Удалено» учитывает и вновь созданные активные центры. Отрицательный знак указывает на рост их числа.";
        double t,n=0;
        double energy;
        bool valid=ReadField("seconds",out t)&&ReadField("pulses",out n)&&n>=1;
        if(ReadField("energy_nJ",out energy)&&energy==0){
            interval.Text="Лазер выключен. Для всех ветвей используется заданная температура выдержки.";
            interval.ForeColor=Slate;return;
        }
        interval.Text=valid?"Между импульсами "+Num(t/n*1e6)+" мкс. Минимальный интервал для охлаждения составляет 20 мкс.":"Проверьте длительность выдержки и число импульсов.";
        interval.ForeColor=valid&&t/n>=20e-6-1e-16?Slate:Rust;
    }
    Options Input(){
        var p=new Options{{"hMode",Hydrogen[hydrogen.SelectedIndex]},{"alphaMode",Absorption[alpha.SelectedIndex]},
            {"propagation",Propagation[propagation.SelectedIndex]}};
        foreach(var item in fields){
            double x;
            if(!ReadField(item.Key,out x))throw new InvalidDataException("Проверьте число в поле «"+item.Value.AccessibleName+"».");
            p.Add(item.Key,x);
        }
        return Normalize(p);
    }
    void Stale(string text){
        status.ForeColor=Rust;
        status.Text=text+" Показаны предыдущие результаты. Для обновления нажмите «Рассчитать на CPU».";
    }
    void Changed(object sender,EventArgs e){
        if(updating)return;
        UpdateFields();Stale("Параметры изменены.");
    }
    void Readout(){
        if(current==null||updating)return;
        int mode=table.SelectedIndex;
        for(int j=0;j<7;j++){
            columns[j].Text=Headings[mode][j];help.SetToolTip(columns[j],Hints[mode][j]);
            string key=Fields[mode][j];
            for(int i=0;i<7;i++){
                var cell=cells[i,j];
                var source=mode==2&&j>=2?current.Micro:current.Metrics;
                if(source==null){
                    cell.Text="—";cell.ForeColor=Slate;help.SetToolTip(cell,"В этом расчёте нет micro.csv.");continue;
                }
                double v=source.At(key,i);
                bool flag=key=="selective"||key=="waveExtrapolated";
                string text=flag?(v==1?"Да":"Нет"):key=="peak_um"&&v<0?"—":Num(v);
                if(TextRenderer.MeasureText(text,bold).Width>cell.Width-3)
                    text=v.ToString("0.####E+0",CultureInfo.CurrentCulture);
                cell.Font=TextRenderer.MeasureText(text,bold).Width>cell.Width-3?small:bold;
                cell.Text=text;
                cell.ForeColor=flag?(v==1?(key=="selective"?Teal:Rust):Slate):key=="removed_pct"&&v<0?Rust:Ink;
                help.SetToolTip(cell,Hints[mode][j]+"\r\n"+Names[i]+"   ·   "+(key=="peak_um"&&v<0?"нет пика":Lab.Editable(v)));
            }
        }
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
        }
    }
    void Diagnostics(Results data){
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
    void Redraw(){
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
    void Display(Results data,string message){
        Apply(data.Input);
        current=data;folder.Enabled=data.Folder!=null;
        caption.Text=Num(data.Center-.5)+"–"+Num(data.Center+.5)+" мкм    ·    "+Num(Number(data.Input,"bath_K"))+" К    ·    "+Num(data.Current)+" А/см²";
        status.ForeColor=Slate;status.Text=message;
        Diagnostics(data);Readout();Redraw();
    }
    void Choose(params int[] selected){
        updating=true;
        try{for(int i=0;i<7;i++)branches[i].Checked=selected.Contains(i);}
        finally{updating=false;}
        Redraw();
    }
    void Example(){
        tabs.SelectedIndex=0;
        Choose(1,2,3,4);Selected=Kind.Removed;table.SelectedIndex=0;range.SelectedIndex=0;early.Checked=true;subtract.Checked=false;
        Display(new Results(Normalize(defaults)),"Показан встроенный расчёт. Для сравнения кривых снимите или установите флажки в таблице.");
    }
    Options ReadInput(string file){
        if(new FileInfo(file).Length>65536)throw new InvalidDataException("Слишком большой файл параметров.");
        return Normalize(json.Deserialize<Options>(File.ReadAllText(file,Utf8)));
    }
    Results LoadRun(string path,Options expected=null){
        string summary=Path.Combine(path,"summary.json"),input=Path.Combine(path,"input.json");
        var reader=new JavaScriptSerializer{MaxJsonLength=4194304,RecursionLimit=32};
        if(new FileInfo(summary).Length>reader.MaxJsonLength)throw new InvalidDataException("Слишком большой файл summary.json.");
        var report=reader.Deserialize<Options>(File.ReadAllText(summary,Utf8));
        if(report==null||!report.ContainsKey("parameters"))throw new InvalidDataException("В сводке нет параметров опыта.");
        var p=Normalize(report["parameters"] as Options);
        if(File.Exists(input))Lab.CheckSame(p,ReadInput(input));
        if(expected!=null)Lab.CheckSame(expected,p);
        return new Results(p,path);
    }
    void Notify(Exception error){
        MessageBox.Show(this,error.Message,"Сравнение пучков",MessageBoxButtons.OK,MessageBoxIcon.Warning);
    }
    void Open(bool results){
        using(var dialog=new OpenFileDialog{CheckFileExists=true}){
            dialog.Title=results?"Выберите summary.json в папке результата":"Выберите задание для команды compare";
            dialog.Filter=results?"Файлы результата|summary.json":"Задание JSON|*.json";
            if(dialog.ShowDialog(this)!=DialogResult.OK)return;
            try{
                if(results)Display(LoadRun(Path.GetDirectoryName(dialog.FileName)),"Открыт сохранённый результат. Для просмотра данных пересчёт не требуется.");
                else{
                    Apply(ReadInput(dialog.FileName));tabs.SelectedIndex=0;Stale("Загружено задание.");
                }
            }catch(Exception err){Notify(err);}
        }
    }
    void Write(string file,string filter,Action<string> write){
        try{
            using(var dialog=new SaveFileDialog{FileName=file,Filter=filter,OverwritePrompt=true}){
                if(dialog.ShowDialog(this)==DialogResult.OK)write(dialog.FileName);
            }
        }catch(Exception err){Notify(err);}
    }
    void Save(object sender,EventArgs e){
        Write("compare.json","Задание JSON|*.json",file=>File.WriteAllText(file,json.Serialize(Input()),Utf8));
    }
    string Stem {get{return "compare-"+Selected.ToString().ToLowerInvariant()+(subtract.Enabled&&subtract.Checked?"-dark":"");}}
    void Export(object sender,EventArgs e){
        Write(Stem+".csv","Данные графика|*.csv",file=>File.WriteAllText(file,graph.Current.Csv(),Utf8));
    }
    void Screenshot(string file){
        using(var png=new Bitmap(Width,Height)){
            DrawToBitmap(png,new Rectangle(Point.Empty,Size));png.Save(file,ImageFormat.Png);
        }
    }
    void ImageExport(object sender,EventArgs e){Write(Stem+".png","Снимок окна|*.png",Screenshot);}
    void Folder(object sender,EventArgs e){
        try{
            if(!Directory.Exists(current.Folder))throw new DirectoryNotFoundException("Папка расчёта не найдена.");
            Process.Start(new ProcessStartInfo(current.Folder){UseShellExecute=true});
        }catch(Exception err){Notify(err);}
    }
    void Busy(bool busy){
        tabs.Enabled=reset.Enabled=open.Enabled=save.Enabled=!busy;
        run.Text=busy?"Остановить":"Рассчитать на CPU";
        if(busy){
            status.ForeColor=Teal;
            status.Text="Идёт расчёт на CPU. Пока показаны результаты предыдущего задания.";
            timer.Start();
        }else timer.Stop();
    }
    void Start(string work){
        pending=Input();
        message="Расчёт прерван.";
        job=Lab.Launch(work,"compare",json.Serialize(pending),out output);
        job.OutputDataReceived+=delegate{};
        job.ErrorDataReceived+=delegate(object src,DataReceivedEventArgs v){
            if(Object.ReferenceEquals(job,src)&&!String.IsNullOrWhiteSpace(v.Data))message=v.Data;
        };
        job.BeginOutputReadLine();job.BeginErrorReadLine();
        Busy(true);
    }
    void Stop(){
        Busy(false);
        if(job==null)return;
        try{if(!job.HasExited)job.Kill();}
        catch(InvalidOperationException){}
        finally{job.Dispose();job=null;}
    }
    void Calculate(object sender,EventArgs e){
        try{
            if(job!=null){
                Stop();status.ForeColor=Rust;status.Text="Расчёт остановлен. Сохранены предыдущие результаты.";
            }else Start(MosLab.NewFolder());
        }catch(Exception err){if(job!=null)Stop();Notify(err);}
    }
    void Finish(){
        job.WaitForExit();int code=job.ExitCode;
        job.Dispose();job=null;Busy(false);
        if(code!=0)throw new InvalidDataException(message);
        Display(LoadRun(output,pending),"Расчёт завершён. Все таблицы и параметры доступны по кнопке «Результаты».");
    }
    void Watch(object sender,EventArgs e){
        try{if(job!=null&&job.HasExited)Finish();}
        catch(Exception err){
            Stop();status.ForeColor=Rust;status.Text="Расчёт не принят. Показаны предыдущие результаты.";Notify(err);
        }
    }
    protected override void Dispose(bool disposing){
        if(disposing){
            if(job!=null)Stop();
            timer.Dispose();help.Dispose();importMenu.Dispose();regular.Dispose();small.Dispose();
            bold.Dispose();heading.Dispose();
        }
        base.Dispose(disposing);
    }

    void Snapshot(string directory,string id,Kind kind){
        Selected=kind;Application.DoEvents();Refresh();
        string path=Path.Combine(directory,"compare-"+id);
        File.WriteAllText(path+".csv",graph.Current.Csv(),Utf8);Screenshot(path+".png");
    }
    void VerifyReadout(string directory,string id){
        var rows=States.Select(s=>new Options{{"state",s}}).ToArray();
        for(int mode=0;mode<Fields.Length;mode++){
            table.SelectedIndex=mode;
            for(int i=0;i<7;i++)for(int j=0;j<7;j++){
                string key=Fields[mode][j],text=cells[i,j].Text;
                rows[i][key]=key=="selective"||key=="waveExtrapolated"?(text=="Да"?1:0):key=="peak_um"&&text=="—"?-1:
                    Double.Parse(text,NumberStyles.Float,CultureInfo.CurrentCulture);
            }
        }
        File.WriteAllText(Path.Combine(directory,"compare-"+id+"-ui.json"),json.Serialize(rows),Utf8);
        table.SelectedIndex=0;
    }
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
        string work=Path.Combine(directory,"compare-"+id+"-run");
        if(Directory.Exists(work))work+="-"+Guid.NewGuid().ToString("N");
        var prior=current;
        Start(work);timer.Stop();
        if(!job.WaitForExit(150000))throw new TimeoutException("Таймаут проверки compare.");
        if(reject){
            if(job.ExitCode==0)throw new InvalidOperationException("Прогноз плавления не отклонён.");
            try{Finish();throw new InvalidOperationException("Принят результат при ошибке ядра.");}
            catch(InvalidDataException err){
                if(!err.Message.Contains("1685")||!Object.ReferenceEquals(current,prior)||File.Exists(Path.Combine(output,"iv.csv")))
                    throw new InvalidOperationException("После перегрева показана новая ВАХ.");
                File.WriteAllText(Path.Combine(directory,"compare-hot.txt"),err.Message,Utf8);
            }
            return;
        }
        Finish();
        if(Object.ReferenceEquals(prior,current)||!tabs.Enabled||!folder.Enabled)
            throw new InvalidDataException("Результаты расчёта не обновлены.");
        var loaded=LoadRun(output);
        Lab.CheckSame(Input(),loaded.Input);
        if(loaded.Plot(Kind.IV,new[]{0,6},false,false).Csv()!=current.Plot(Kind.IV,new[]{0,6},false,false).Csv())
            throw new InvalidDataException("Импорт изменил данные опыта.");
        var wrong=new Options(current.Input);wrong["center_um"]=22;
        try{LoadRun(output,wrong);throw new InvalidOperationException("Приняты чужие параметры задания.");}
        catch(InvalidDataException){}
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
