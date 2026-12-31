// The comparison selector is kept separate from the editable experiment.
// A new computation is always explicit; old results keep their own labels.
using System;
using System.IO;
using System.Drawing;
using System.Drawing.Imaging;
using System.Linq;
using System.Windows.Forms;
using System.Collections.Generic;
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;

namespace MosStudio {
sealed partial class EmcLab : Form {
    readonly Font title=new Font("Segoe UI Semibold",16f);
    readonly Font regular=new Font("Segoe UI",10.5f);
    readonly Font bold=new Font("Segoe UI Semibold",10.5f);
    readonly Font small=new Font("Segoe UI",9f);
    readonly Color ink=MosPlot.Ink,teal=MosPlot.Teal,slate=MosPlot.Slate,rust=MosPlot.Rust;
    readonly ComboBox chart=new ComboBox(),gate=new ComboBox(),drain=new ComboBox(),variant=new ComboBox();
    readonly TabControl tabs=new TabControl();
    readonly Button open=new Button(),run=new Button(),save=new Button(),folder=new Button();
    readonly Label caption=new Label(),note=new Label(),status=new Label();
    Label gateLabel,drainLabel;
    readonly Label[] facts=new Label[4],labels=new Label[4];
    readonly MosPlot plot=new MosPlot();
    readonly List<Row> data=Model.Read("teng38"),traces=Model.Read("transients38"),
        comparison=Model.Read("peaks38"),borz=Model.Read("borzdov38"),timeGate=Model.Read("gate38");
    readonly List<Row> longPulse=Model.Read("long38");
    readonly List<Row> limits=Model.Read("bounds38"),mesh=Model.Read("convergence38");
    readonly List<Row> mechanisms=Model.Read("mechanisms38"),steps=Model.Read("steps38"),weak=Model.Read("weak38");
    readonly List<Row> uncertainty=Model.Read("uncertainty39"),windows=Model.Read("window39");
    readonly Lazy<List<Row>> partition=new Lazy<List<Row>>(()=>Model.Read("partition38"));
    const int Components=12,Saturation=13,Injection=14,FieldStep=15,WeakSignal=16,PeakTime=17,Window=18,Profiles=19,Shape=20,Forecast=21;
    readonly List<Row> contacts39=Model.Read("contacts39"),shapes39=Model.Read("shape39"),
        fits39=Model.Read("decayFit39"),series39=Model.Read("decaySeries39");
    static readonly string[] profiles={"Пик тока","Темновой ток","Заряд до 25 пс"},shapes={"Две площади","Остаток заряда"},
        forecasts={"Спад от 0,5 нс","Вся кривая","Ошибка модели"};
    static readonly string[] modes={"direct","nplus","hole4","frozen","loadR","loadRC","weak","strong"};
    static readonly string[] variants={"База · 121 пДж","Доноры × 3","Рассеяние дырок × 4","Поле в темноте",
        "Нагрузка 50 Ом","50 Ом и 300 фФ","Энергия 85,6 пДж","Энергия 171,1 пДж"};
    static readonly string[] schemes={"Два полушага поля","Явная схема"},wavelengths={"Свет 532 нм","Свет 650 нм"};
    static readonly string[] timing={"Выбор максимума","Ток в 10 пс","Время пика"},ranges={"Окно 30 пс","Окно 20 пс","Окно 10 пс"};
    readonly int archiveCount;
    static readonly double[] fullGates={0,.4,.6,1},fullDrains={.1,.2,.4,.6,.8,1},endGates={0,1},
        oneDrain={.6},threeDrains={.1,.6,1},opticalDrains={.5,.75,1},zeroGate={0};
    double[] gates=fullGates,drains=fullDrains;
    string[] activeVariants=variants;
    bool selecting;
    static double N(Row r,string k){return Model.Number(r,k);}
    static string Num(double n){return MosPlot.Num(n);}
    static string Fixed(double n){return n.ToString("0.000",System.Globalization.CultureInfo.CurrentCulture);}
    double Gate {get{return gates[gate.SelectedIndex];}}
    double Drain {get{return drains[drain.SelectedIndex];}}
    Label TextAt(Control parent,string text,int x,int y,int w,int h,Font font,Color c){
        var label=new Label{Text=text,ForeColor=c,Font=font,TextAlign=ContentAlignment.MiddleLeft,AutoEllipsis=true};
        label.SetBounds(x,y,w,h);parent.Controls.Add(label);return label;
    }
    Button ActionAt(Control parent,Button b,string name,int x,int y,int w,Color c,EventHandler click){
        b.Text=name;b.SetBounds(x,y,w,36);b.Font=bold;b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.BackColor=c;b.ForeColor=Color.White;b.Cursor=Cursors.Hand;b.Click+=click;
        parent.Controls.Add(b);return b;
    }
    void Choice(Control parent,ComboBox combo,int x,int y,int w,params string[] items){
        combo.SetBounds(x,y,w,30);combo.Font=regular;combo.DropDownStyle=ComboBoxStyle.DropDownList;
        combo.Items.AddRange(items);combo.SelectedIndex=0;parent.Controls.Add(combo);
    }
    TabPage Page(string name){
        var p=new TabPage(name){AutoScroll=true,BackColor=Color.White,Font=regular};tabs.Controls.Add(p);return p;
    }
    const AnchorStyles BR=AnchorStyles.Bottom|AnchorStyles.Right;
    const AnchorStyles TR=AnchorStyles.Top|AnchorStyles.Right;
    public EmcLab(){
        Text="MOS Studio 2.19    /    Ансамблевый метод Монте-Карло";
        StartPosition=FormStartPosition.CenterScreen;AutoScaleMode=AutoScaleMode.None;
        BackColor=MosPlot.Paper;ForeColor=ink;Font=regular;ClientSize=new Size(1192,748);MinimumSize=Size;
        var top=new Panel{Height=63,BackColor=ink,Dock=DockStyle.Top};Controls.Add(top);
        TextAt(top,"MOS Studio",22,6,162,49,title,Color.White);
        TextAt(top,"КНИ    /    МОНТЕ-КАРЛО    /    2D3V",185,10,322,43,regular,Color.FromArgb(167,217,211));
        ActionAt(top,open,"Открыть JSON",509,14,146,slate,Open).Anchor=TR;
        ActionAt(top,save,"Сохранить JSON",666,14,170,slate,Save).Anchor=TR;
        ActionAt(top,folder,"К результатам",847,14,155,slate,OpenFolder).Anchor=TR;folder.Enabled=false;
        ActionAt(top,new Button(),"Экспорт CSV",1013,14,158,teal,Export).Anchor=TR;
        var left=new Panel{BackColor=Color.White};left.SetBounds(18,80,368,650);
        left.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;Controls.Add(left);
        TextAt(left,"РАСЧЁТНОЕ ЗАДАНИЕ",16,10,330,32,bold,teal);
        tabs.SetBounds(10,48,348,475);tabs.Font=small;tabs.Padding=new Point(2,4);
        tabs.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;
        left.Controls.Add(tabs);
        var selector=Page("Примеры");
        TextAt(selector,"Teng и соавт.   ·   45 нм",14,12,304,33,bold,ink);
        TextAt(selector,"Подложка КНИ, 20 секций, ввод со стороны подложки. Импульс 1260 нм, 150 фс, 121 пДж.",14,47,304,64,regular,slate);
        ActionAt(selector,new Button(),"Взять выбранные напряжения",14,119,302,teal,delegate{Preset("teng",true);});
        TextAt(selector,"Борздов и соавт.   ·   50 нм",14,175,303,30,bold,ink);
        TextAt(selector,"Прямоугольная засветка области затвора. Длина волны 532 нм. Длительность 1 пс принята в модели.",14,209,304,75,regular,slate);
        ActionAt(selector,new Button(),"Загрузить пример 532 нм",14,293,302,slate,delegate{Preset("borzdov",false);});
        ActionAt(selector,new Button(),"Teng   ·   продолжить до 10 нс",14,342,302,slate,delegate{Preset("relax",true);});
        TextAt(selector,"После перехода к диффузии сохраняются заряд и поле. Быстрая кинетика завершается.",15,384,305,55,small,slate);
        Parameters();
        ActionAt(left,run,"Рассчитать на CPU",14,533,339,teal,Calculate).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        status.SetBounds(16,575,336,68);status.Font=small;status.ForeColor=slate;status.TextAlign=ContentAlignment.MiddleLeft;
        status.Anchor=AnchorStyles.Left|AnchorStyles.Bottom;left.Controls.Add(status);
        Choice(this,chart,402,84,345,"Teng   ·   пик тока истока","Teng   ·   отклонение от опыта",
               "Ток после импульса","Баланс носителей","Опыт и расчёт   ·   форма сигнала",
               "Борздов   ·   532 нм","Борздов   ·   650 нм","Борздов   ·   динамика при 0,5 В",
               "Teng   ·   заряд до 10 нс","Teng   ·   ток до 3 нс",
               "Teng   ·   площадь за 30 пс","Сходимость   ·   группы засветки",
               "Teng   ·   составляющие тока","Teng   ·   насыщение","Teng   ·   инжекция истока",
               "Сходимость   ·   шаг поля","Борздов   ·   слабый сигнал",
               "Teng   ·   момент пика","Teng   ·   ширина окна",
               "Teng   ·   профиль контакта","Teng   ·   форма спада","Teng   ·   прогноз по заряду");
        archiveCount=chart.Items.Count;
        chart.MaxDropDownItems=18;chart.IntegralHeight=false;chart.DropDownHeight=376;
        gateLabel=TextAt(this,"Uз, В",768,78,56,35,bold,slate);
        Choice(this,gate,820,84,112,gates.Select(Num).ToArray());
        drainLabel=TextAt(this,"Uст, В",963,78,73,35,bold,slate);
        Choice(this,drain,1026,84,146,drains.Select(Num).ToArray());
        drain.SelectedIndex=3;
        Choice(this,variant,942,84,230,variants);
        chart.AccessibleName="График";gate.AccessibleName="Напряжение затвора, В";
        drain.AccessibleName="Напряжение стока, В";variant.AccessibleName="Вариант архивной серии";
        for(int i=0;i<4;i++){
            var spot=new Panel{BackColor=Color.White};spot.SetBounds(402+i*195,131,186,74);Controls.Add(spot);
            labels[i]=TextAt(spot,"",11,4,171,24,small,slate);
            facts[i]=TextAt(spot,"",11,27,173,38,title,i==3?rust:ink);
        }
        caption.SetBounds(404,211,767,39);caption.Font=bold;caption.ForeColor=ink;
        caption.TextAlign=ContentAlignment.MiddleLeft;Controls.Add(caption);
        plot.SetBounds(402,251,771,384);plot.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Right|AnchorStyles.Bottom;
        Controls.Add(plot);
        note.SetBounds(405,644,765,88);note.Font=regular;note.ForeColor=slate;note.TextAlign=ContentAlignment.MiddleLeft;
        note.Anchor=AnchorStyles.Left|BR;Controls.Add(note);
        chart.SelectedIndexChanged+=delegate{SelectChart();};
        gate.SelectedIndexChanged+=delegate{ShowChart();};
        drain.SelectedIndexChanged+=delegate{ShowChart();};
        variant.SelectedIndexChanged+=delegate{ShowChart();};
        ticker.Interval=320;ticker.Tick+=Watch;
        FormClosing+=delegate{Stop();};FormClosed+=delegate{ticker.Dispose();};
        Preset("teng",true);SelectChart();
    }
    void Fact(int index,string name,string text){labels[index].Text=name;facts[index].Text=text;}
    void Graph(IEnumerable<Row> values,string axis,string axisText,string units,string keys,string names,bool dots){
        plot.Observations=dots;plot.Axis=axis;plot.XName=axisText;plot.Units=units;
        plot.Keys=keys.Split('|');plot.Names=names.Split('|');plot.Data=values.OrderBy(r=>N(r,axis)).ToList();
        if(plot.Data.Count<2)throw new InvalidDataException("Слишком мало точек для графика");
        plot.Invalidate();
    }
    static void SetVoltages(ComboBox field,ref double[] current,double[] choices){
        if(current==choices)return;
        double before=current[field.SelectedIndex];
        current=choices;
        field.Items.Clear();field.Items.AddRange(choices.Select(Num).ToArray());
        field.SelectedIndex=Array.IndexOf(choices,choices.OrderBy(v=>Math.Abs(v-before)).First());
    }
    // Restrict each archive to measured or simulated bias combinations.
    // Avoid re-running the plot while repopulating a drop-down.
    void SelectChart(){
        int k=chart.SelectedIndex;
        if(k<0)return;
        bool study=k>=Components&&k<archiveCount;
        bool single=k==4||k==8||k==9||k==11||k==FieldStep||k==Forecast;
        bool multi=(k>=Components&&k<=Injection)||k==Profiles;
        selecting=true;
        try{
            SetVoltages(gate,ref gates,k==WeakSignal?zeroGate:single||multi?endGates:fullGates);
            SetVoltages(drain,ref drains,k==WeakSignal?opticalDrains:single?oneDrain:multi?threeDrains:fullDrains);
            var choices=k==FieldStep?schemes:k==WeakSignal?wavelengths:k==PeakTime?timing:k==Window?ranges:
                k==Profiles?profiles:k==Shape?shapes:k==Forecast?forecasts:variants;
            if(study&&choices!=activeVariants){
                activeVariants=choices;
                variant.Items.Clear();variant.Items.AddRange(choices);variant.SelectedIndex=0;
            }
        }finally{selecting=false;}
        chart.Width=study?270:345;variant.Visible=study;
        gateLabel.Left=study?683:768;gate.SetBounds(study?730:820,84,study?55:112,30);
        drainLabel.Left=study?796:963;drain.SetBounds(study?851:1026,84,study?74:146,30);
        gateLabel.Width=study?46:56;drainLabel.Width=study?54:62;
        gate.Enabled=gates.Length>1;drain.Enabled=drains.Length>1;
        gateLabel.Visible=gate.Visible=drainLabel.Visible=drain.Visible=k<archiveCount&&(k<5||k>=8);
        ShowChart();
    }
    void ShowChart(){
        int k=chart.SelectedIndex;
        if(selecting||k<0)return;
        plot.Map=false;plot.Signed=false;plot.Time=false;plot.Kind=0;plot.Mult=1;
        plot.IntervalSeries=plot.IntervalHalf=plot.Message=null;plot.SampleTicks=false;plot.MarkedX=null;
        if(k>=archiveCount){Personal(k-archiveCount);return;}
        if(k==Profiles){ContactGraph();return;}
        if(k==Shape){ShapeGraph();return;}
        if(k==Forecast){ForecastGraph();return;}
        if(k==PeakTime){TimingGraph();return;}
        if(k==Window){WindowGraph();return;}
        if(k==WeakSignal){WeakGraph();return;}
        if(k==FieldStep){StepGraph();return;}
        if(k>=Components){MechanismGraph(k);return;}
        if(k==8||k==9){LongPulse(k==8);return;}
        if(k==10||k==11){Diagnostics(k);return;}
        if(k>=5){GateGraph(k);return;}
        double vg=Gate,vd=Drain;
        var curve=data.Where(r=>N(r,"gate_V")==vg).ToList();
        var point=curve.Single(r=>N(r,"drain_V")==vd);
        var series=traces.Where(r=>N(r,"gate_V")==vg&&N(r,"drain_V")==vd);
        Fact(0,"Рис. 5, мА",Fixed(N(point,"observed_mA")));
        Fact(1,"Монте-Карло, мА",Fixed(N(point,"raw_mA")));
        Fact(2,"Дрейф и диффузия, мА",Fixed(N(point,"dd_mA")));
        Fact(3,"Отклонение МК, %",Num(Math.Round(N(point,"rawPct"),1)));
        string at="Uз = "+Num(vg)+" В    ·    Uст = "+Num(vd)+" В";
        caption.Text="Teng    /    "+at+"    /    "+(N(point,"selected")>0?"Опорная точка":"Контрольная точка");
        if(k==0||k==1){
            if(k==0)Graph(curve,"drain_V","Напряжение стока, В","мА","observed_mA|raw_mA|dd_mA|fit_mA",
                "Опыт, рис. 5|Монте-Карло|Дрейф|МК, оценка",true);
            else Graph(curve,"drain_V","Напряжение стока, В","%","rawPct|fitPct|ddPct",
                "Монте-Карло|МК, оценка|Дрейф",false);
            note.Text="Кружки и линии относятся к выбранному напряжению затвора. Карточки показывают одну точку. МК — максимум среднего тока. Оценка по форме импульса получена из короткого окна 45 пс.";
        }else if(k==2){
            Graph(series,"time_ps","Время относительно центра импульса, пс","мА","read_mA|std_mA",
                "Полоса 20 ГГц|Разброс, σ",false);
            note.Text="Среднее по четырём повторам. Разброс относится к случайным траекториям. По истечении 45 пс сигнал может сохраняться. Положительное направление соответствует току из прибора через исток.";
        }else if(k==3){
            Graph(series,"end_ps","Время относительно центра импульса, пс","шт.","pairs|deltaN|deltaH",
                "Создано пар|Электроны|Дырки",false);
            note.Text="Число созданных пар и избыток подвижных носителей относительно парного темнового расчёта. Контакты обмениваются носителями с прибором.";
        }else{
            var match=comparison.Where(r=>N(r,"gate_V")==vg);
            Graph(match,"time_ps","Время от пика своей кривой, пс","мА","observed_mA|calculated_mA","Опыт, рис. 1|Монте-Карло",true);
            Fact(0,"Рис. 1, мА",Fixed(N(match.First(),"signalMax_mA")));
            Fact(2,"Рис. 5, мА",Fixed(N(point,"observed_mA")));
            Fact(3,"МК, оценка, мА",Fixed(N(point,"fit_mA")));
            note.Text="Рисунок 1 опубликован только для 0 и 1 В на затворе, 0,6 В на стоке. Выбран ближайший режим. Пики совмещены без изменения масштаба. Время прихода по этому сравнению не определяется.";
        }
    }
    void Diagnostics(int k){
        if(k==10){
            var subset=limits.Where(r=>N(r,"gate_V")==Gate&&N(r,"window_ps")==30);
            var point=subset.Single(r=>N(r,"drain_V")==Drain);
            Fact(0,"Нижняя грань, фКл",Fixed(N(point,"lower_fC")));
            Fact(1,"От пика, фКл",Fixed(N(point,"mc_fC")));
            Fact(2,"Лучшее окно, фКл",Fixed(N(point,"max_fC")));
            Fact(3,"Доля границы, %",Num(Math.Round(N(point,"maxPercent"),1)));
            caption.Text="Teng    /    Uз = "+Num(Gate)+" В   ·   Uст = "+Num(Drain)+" В    /    Окно 30 пс";
            Graph(subset,"drain_V","Напряжение стока, В","%","maxPercent|shapeMaxPct|limit",
                "По заряду|При равных пиках|Граница",false);
            note.Text="Уравнение 1 даёт нижнюю границу заряда при двух положительных компонентах и более медленном биполярном спаде. Если кривая ниже 100%, сдвига начала окна в пределах расчёта недостаточно.";
            return;
        }
        var points=mesh.Where(r=>N(r,"gate_V")==Gate&&(r["kind"].StartsWith("group")||r["kind"]=="reference"));
        var full=points.Single(r=>N(r,"groups")==10);
        Fact(0,"Пик, мА",Fixed(N(full,"peak")));
        Fact(1,"Заряд, фКл",Fixed(N(full,"charge")));
        Fact(2,"Изменение пика, %",Num(Math.Round(N(full,"peakDelta"),2)));
        Fact(3,"Заряда, %",Num(Math.Round(N(full,"chargeDelta"),2)));
        caption.Text="Uз = "+Num(Gate)+" В   ·   Uст = 0,6 В    /    Десять групп против трёх";
        Graph(points,"groups","Число групп засветки для 20 секций","%","peakDelta|chargeDelta","Изменение пика|Изменение заряда",false);
        note.Text="Отсчёт от трёх групп. Среднее по четырём парным повторам до 20 пс. Десять групп разрешают все разные профили при центральной засветке. Разброс указан в экспортируемой таблице.";
    }
    void MechanismGraph(int kind){
        string mode=modes[variant.SelectedIndex];
        double vg=Gate,vd=Drain;
        var points=mechanisms.Where(r=>r["kind"]==mode&&N(r,"gate_V")==vg).ToList();
        var point=points.Single(r=>N(r,"drain_V")==vd);
        string at="Teng    /    Uз = "+Num(vg)+" В    ·    Uст = "+Num(vd)+" В";
        if(kind==Components){
            double time=N(point,"at_ps");
            var trace=new List<Row>();
            foreach(var r in partition.Value.Where(r=>r["kind"]==mode&&N(r,"gate_V")==vg&&N(r,"drain_V")==vd)){
                double field=N(r,"displacement_mA")+N(r,"external_mA");
                double residual=N(r,"endRead_mA")-N(r,"electron_mA")-N(r,"hole_mA")-field;
                if(!(Math.Abs(residual)<1e-10))throw new InvalidDataException("Нарушен баланс тока истока.");
                trace.Add(new Row(r){{"fieldAndLoad_mA",Format(field)}});
            }
            var peak=trace.Single(r=>N(r,"end_ps")==time);
            if(Math.Abs(N(peak,"endRead_mA")-trace.Max(r=>N(r,"endRead_mA")))>1e-10)
                throw new InvalidDataException("Сводка и максимум тока относятся к разным отсчётам.");
            Fact(0,"Сумма, мА",Fixed(N(peak,"endRead_mA")));
            Fact(1,"Электроны, мА",Fixed(N(peak,"electron_mA")));
            Fact(2,"Дырки, мА",Fixed(N(peak,"hole_mA")));
            Fact(3,"Смещение и цепь, мА",Fixed(N(peak,"fieldAndLoad_mA")));
            caption.Text=at+"    /    Максимум суммы в "+Num(time)+" пс";
            plot.MarkedX=time;
            Graph(trace,"end_ps","Время от центра импульса, пс","мА",
                "endRead_mA|electron_mA|hole_mA|fieldAndLoad_mA","Сумма|Электроны|Дырки|Смещение и цепь",false);
            plot.Message="Пунктир отмечает общий отсчёт для четырёх карточек.";
            note.Text="Два повтора, полоса 20 ГГц. Все токи взяты в конце одного и того же интервала. В CSV ток смещения и вклад внешней цепи указаны отдельно. Усреднение внутри интервала меняет оценку пика.";
            return;
        }
        plot.SampleTicks=true;plot.MarkedX=vd;
        if(kind==Injection){
            double limit=N(point,"limit_mA"),dark=N(point,"dc_mA");
            Fact(0,"Инжекция, мА",Fixed(limit));
            Fact(1,"Темновой ток, мА",Fixed(dark));
            Fact(2,"Разность, мА",Fixed(N(point,"meanMargin_mA")));
            Fact(3,"ΔI электронов, мА",Fixed(N(point,"electron_mA")));
            caption.Text=at+"    /    Инжекция электронов из истока";
            Graph(points,"drain_V","Напряжение стока, В","мА",
                "limit_mA|dc_mA|meanMargin_mA","Инжекция|Темновой ток|Разность",false);
            plot.Message="Разность равна току односторонней инжекции за вычетом среднего темнового тока.";
            note.Text="Чем меньше разность, тем слабее может измениться электронный ток за счёт снижения возврата. Это ориентир для электронов. Полный ток включает дырки и смещение. На четвёртой карточке показан прирост в момент максимума суммы.";
            return;
        }
        var baseline=mechanisms.Where(r=>r["kind"]=="direct"&&N(r,"gate_V")==vg).ToDictionary(r=>N(r,"drain_V"));
        var rows=points.Select(r=>new Row(r){{"basePeak_mA",baseline[N(r,"drain_V")]["binMax_mA"]}}).ToList();
        double observed=N(point,"observed_mA"),model=N(point,"binMax_mA");
        Fact(0,"Рис. 5, мА",Fixed(observed));
        Fact(1,"Пик МК, мА",Fixed(model));
        Fact(2,"Темновой ток, мА",Fixed(N(point,"dc_mA")));
        Fact(3,"Отклонение МК, %",Num(Math.Round(100*(model/observed-1),1)));
        caption.Text=at+"    /    Пик тока истока за 25 пс";
        bool direct=mode=="direct";
        Graph(rows,"drain_V","Напряжение стока, В","мА",
              direct?"observed_mA|binMax_mA":"observed_mA|basePeak_mA|binMax_mA",
              direct?"Опыт, рис. 5|База":"Опыт, рис. 5|База|Вариант",true);
        var left=points.Single(r=>N(r,"drain_V")==.6);
        var right=points.Single(r=>N(r,"drain_V")==1);
        Func<string,string> slope=key=>Fixed((N(right,key)-N(left,key))/.4);
        plot.Message="Наклон от 0,6 до 1 В, мА/В     ·     Опыт  "+slope("observed_mA")+"     ·     МК  "+slope("binMax_mA");
        note.Text="Точки показывают сумму амплитуд по рис. 5 при 121 пДж. Для МК взят пик среднего сигнала за два повтора, полоса 20 ГГц. Выбор варианта меняет только расчёт. Пунктир отмечает напряжение на карточках.";
    }
    void StepGraph(){
        string method=variant.SelectedIndex==0?"split":"explicit";
        var rows=new List<Row>();
        foreach(var r in steps.Where(r=>r["integrator"]==method&&N(r,"gate_V")==Gate&&r["previous_fs"]!="")){
            double peak=Math.Abs(N(r,"peakDelta"))+N(r,"peakHalfDelta");
            double charge=Math.Abs(N(r,"chargeDelta"))+N(r,"chargeHalfDelta");
            if(!(Math.Abs(Math.Max(peak,charge)-N(r,"maxPct"))<1e-10))
                throw new InvalidDataException("Проверьте оценки сходимости для шага поля.");
            rows.Add(new Row(r){{"peakBound_pct",Format(peak)},{"chargeBound_pct",Format(charge)},{"threshold_pct","5"}});
        }
        var finest=rows.OrderBy(r=>N(r,"dt_fs")).First();
        Fact(0,"Пик, мА",Fixed(N(finest,"peak")));
        Fact(1,"Заряд, фКл",Fixed(N(finest,"charge")));
        Fact(2,"Макс. оценка, %",Num(Math.Round(N(finest,"maxPct"),2)));
        Fact(3,"Допуск 5 %",N(finest,"equivalent5")==1?"Выполнен":"Превышен");
        plot.SampleTicks=true;plot.MarkedX=N(finest,"dt_fs");
        caption.Text="Uз = "+Num(Gate)+" В    ·    Uст = 0,6 В    /    Последнее уточнение от "+
            Num(N(finest,"previous_fs"))+" до "+Num(N(finest,"dt_fs"))+" фс";
        Graph(rows,"dt_fs","Шаг обновления поля после деления пополам, фс","%",
            "peakBound_pct|chargeBound_pct|threshold_pct","Пик|Заряд|Допуск 5 %",false);
        plot.Message="Оценка = модуль относительного изменения + полуширина 95 % интервала разности.";
        note.Text="Четыре парных повтора до 20 пс. Уточнение идёт справа налево. Каждая точка сравнивает указанный шаг с вдвое большим. Допуск проверяется одновременно для пика и заряда. Карточки относятся к наименьшему шагу.";
    }
    void WeakGraph(){
        int lambda=variant.SelectedIndex==0?532:650;
        var rows=new List<Row>();
        foreach(var r in weak.Where(r=>N(r,"lambda_nm")==lambda)){
            double fixedMean=N(r,"fixedMean"),h=N(r,"fixedHalf");
            if(!(h>=0&&h<double.PositiveInfinity))throw new InvalidDataException("Некорректный доверительный интервал.");
            rows.Add(new Row(r){{"fixedLow",Format(fixedMean-h)},{"fixedHigh",Format(fixedMean+h)}});
        }
        var point=rows.Single(r=>N(r,"drain_V")==Drain);
        Fact(0,"Пик ICMNE",Fixed(N(point,"observed")));
        Fact(1,"Пик МК",Fixed(N(point,"emc")));
        Fact(2,"МК в 2 пс",Fixed(N(point,"fixedMean")));
        Fact(3,"Полуширина 95 %",Fixed(N(point,"fixedHalf")));
        caption.Text="Борздов и соавт.    /    "+lambda+" нм    ·    Uст = "+Num(Drain)+" В    /    Ток стока ΔI / I₀";
        plot.SampleTicks=true;plot.MarkedX=Drain;
        plot.IntervalSeries="fixedMean";plot.IntervalHalf="fixedHalf";
        Graph(rows,"drain_V","Напряжение стока, В","ΔI / I₀","observed|emc|fixedMean",
            "ICMNE, пик|МК, пик|МК в 2 пс",true);
        plot.Message="Вертикальные отрезки показывают 95 % интервал Стьюдента для среднего в 2 пс.";
        note.Text="ICMNE 2021 — численный опыт. В МК выполнено "+point["n"]+" повторов с весом "+point["weight"]+
            ". Пик найден на участке 1–3 пс после усреднения за 0,5 пс. Полуширина относится только к фиксированному времени. Положение пика в каждом расчёте может меняться.";
    }
    void ContactGraph(){
        int option=variant.SelectedIndex;
        string key=option==0?"peak_mA":option==1?"dc_mA":"read_fC",unit=option==2?"фКл":"мА";
        var points=contacts39.Where(r=>N(r,"gate_V")==Gate).GroupBy(r=>r["drain_V"]).Select(group=>{
            var values=group.ToDictionary(r=>r["kind"]);
            var row=new Row(values["direct"]);
            foreach(string k in new[]{"direct","tip","nplus"})row[k+"_"+key]=values[k][key];
            return row;
        }).ToList();
        var point=points.Single(r=>N(r,"drain_V")==Drain);
        Fact(0,"База, "+unit,Fixed(N(point,"direct_"+key)));
        Fact(1,"Край, "+unit,Fixed(N(point,"tip_"+key)));
        Fact(2,"Весь доступ, "+unit,Fixed(N(point,"nplus_"+key)));
        Fact(3,"Пик Teng, мА",Fixed(N(point,"observed_mA")));
        plot.SampleTicks=true;plot.MarkedX=Drain;
        caption.Text="Teng    /    Uз = "+Num(Gate)+" В    ·    Uст = "+Num(Drain)+" В    /    "+profiles[option];
        string keys="direct_"+key+"|tip_"+key+"|nplus_"+key;
        Graph(points,"drain_V","Напряжение стока, В",unit,(option==0?"observed_mA|":"")+keys,
            (option==0?"Teng|":"")+"База|Край 25 нм|Весь доступ",option==0);
        plot.Message="Два повтора, 25 пс. Последняя карточка всегда показывает амплитуду из рис. 5.";
        note.Text="Концентрация доноров повышена с 3 до 9 × 10¹⁸ см⁻³ на краю или во всей области доступа. В обоих случаях поток на торце одинаков. Сравните пиковый ток и ток в темноте. Во всех трёх расчётах инжекция классическая.";
    }
    void ShapeGraph(){
        var points=shapes39.Where(r=>r["kind"]=="mean"&&N(r,"gate_V")==Gate).Select(r=>new Row(r){
            {"ratioCap",Format(N(r,"ratioLower")+N(r,"maxMargin_fC")/(N(r,"h_ps")*N(r,"peak_mA")))},
            {"zero",Format(0)}
        }).ToList();
        var q=points.Single(r=>N(r,"drain_V")==Drain);
        Fact(0,"Первое окно, фКл",Fixed(N(q,"first_fC")));
        Fact(1,"Второе окно, фКл",Fixed(N(q,"second_fC")));
        Fact(2,"Отношение МК",Fixed(N(q,"ratioAtPeak")));
        Fact(3,"Предел Teng",Fixed(N(q,"ratioLower")));
        plot.SampleTicks=true;plot.MarkedX=Drain;
        caption.Text="Два окна по 13 пс    /    Uз = "+Num(Gate)+" В    ·    Uст = "+Num(Drain)+" В";
        if(variant.SelectedIndex==0){
            Graph(points,"drain_V","Напряжение стока, В","Q₂ / Q₁","ratioAtPeak|ratioCap|ratioLower",
                "От пика|Верхняя оценка МК|Минимум по Teng",false);
            plot.Message="Верхняя оценка учитывает сдвиг начала на ±3 пс. Обе площади даны от пика.";
        }else{
            Graph(points,"drain_V","Напряжение стока, В","фКл","maxMargin_fC|zero","Максимум остатка|Нулевая граница",false);
            plot.Message="Остаток Q₂ − r Q₁ максимизирован на всём диапазоне сдвигов.";
        }
        note.Text="Для положительных экспонент отношение площадей не меньше r = exp(−13 / τбыстр), время в пс. Сравниваем с формулой спада из статьи. Отдельных измерений площадей в этих окнах нет.";
    }
    void ForecastGraph(){
        var result=fits39.Where(r=>N(r,"gate_V")==Gate&&r["variant"]=="primary").ToDictionary(r=>r["model"]);
        var original=result["fixed"];var extra=result["extended"];
        Fact(0,"База, мкА",Fixed(1000*N(original,"testRMSE_mA")));
        Fact(1,"С добавкой, мкА",Fixed(1000*N(extra,"testRMSE_mA")));
        Fact(2,"Доп. время, нс",Fixed(N(extra,"extra_ps")/1000));
        Fact(3,"Заряд, пКл",Fixed(N(extra,"observed_pC")));
        bool whole=variant.SelectedIndex==1;
        var points=series39.Where(r=>N(r,"gate_V")==Gate&&(whole||N(r,"from_ps")>=500))
            .GroupBy(r=>r["from_ps"]).Select(group=>{
                var values=group.ToDictionary(r=>r["model"]);var r0=values["fixed"];var r1=values["extended"];
                return new Row(r0){{"time_ns",Format((N(r0,"from_ps")+N(r0,"to_ps"))/2000)},
                    {"extended_mA",r1["fit_mA"]},{"extraError_mA",r1["residual_mA"]}};
            }).ToList();
        plot.MarkedX=3;
        caption.Text="Teng    /    Uз = "+Num(Gate)+" В    ·    Uст = 0,6 В    /    Прогноз от 3 до 10 нс";
        if(variant.SelectedIndex==2){
            Graph(points,"time_ns","Время, нс","мА","residual_mA|extraError_mA","Ошибка базы|Ошибка с добавкой",false);
        }else Graph(points,"time_ns","Время, нс","мА","observed_mA|fit_mA|extended_mA",
            "Рис. 2|База|С добавкой",false);
        plot.Message="Пунктир отделяет подбор от прогноза. Токи усреднены за 100 пс.";
        note.Text="Первые две карточки показывают среднеквадратическую ошибку тока с 3 до 10 нс, четвёртая — измеренное приращение заряда за этот участок. Дополнительное время подобрано до 3 нс. Это параметр регрессии, его нельзя считать временем жизни.";
    }
    void TimingGraph(){
        var points=uncertainty.Where(r=>N(r,"gate_V")==Gate).Select(r=>new Row(r){
            {"peakShift_uA",Format(1000*N(r,"peakBias_mA"))},
            {"heldShift_uA",Format(-1000*N(r,"looGap_mA"))}
        }).ToList();
        var point=points.Single(r=>N(r,"drain_V")==Drain);
        Fact(0,"Пик среднего, мА",Fixed(N(point,"raw_mA")));
        Fact(1,"Среднее пиков, мА",Fixed(N(point,"peakMean_mA")));
        Fact(2,"Проверка, мА",Fixed(N(point,"loo_mA")));
        Fact(3,"В 10 пс, мА",Fixed(N(point,"fixed_mA")));
        caption.Text="Teng    /    Uз = "+Num(Gate)+" В    ·    Uст = "+Num(Drain)+" В    /    Пик среднего в "+
            Num(N(point,"raw_ps"))+" пс";
        plot.SampleTicks=true;plot.MarkedX=Drain;
        const string x="Напряжение стока, В";
        if(variant.SelectedIndex==0){
            Graph(points,"drain_V",x,"мкА","peakShift_uA|heldShift_uA","Среднее пиков|Проверка",false);
            plot.Message="Разность с пиком среднего в мкА. Карточки показывают абсолютный ток в мА.";
        }else if(variant.SelectedIndex==1){
            Graph(points,"drain_V",x,"мА","raw_mA|fixed_mA","Пик среднего|В 10 пс",false);
            plot.Message="Время 10 пс зафиксировано для всех смещений независимо от формы импульса.";
        }else{
            Graph(points,"drain_V",x,"пс","raw_ps|looMin_ps|looMax_ps","Пик среднего|Раньше всего|Позже всего",false);
            plot.Message="Самый ранний и поздний моменты найдены по разным тройкам повторов.";
        }
        note.Text="Для проверки время пика выбирается по трём кривым, а ток в этот момент берётся по четвёртой. На карточке показано среднее по четырём таким проверкам. Наборы для выбора времени пересекаются.";
    }
    void WindowGraph(){
        var points=windows.Where(r=>N(r,"gate_V")==Gate&&N(r,"drain_V")==Drain).ToList();
        int width=30-variant.SelectedIndex*10;
        var point=points.Single(r=>N(r,"window_ps")==width);
        bool single=point["model"]=="single";
        Fact(0,"Нижняя грань, фКл",Fixed(N(point,"lower_fC")));
        Fact(1,"Верхняя грань, фКл",Fixed(N(point,"upper_fC")));
        Fact(2,"По средней, фКл",Fixed(N(point,"maxMean_fC")));
        Fact(3,"Ниже нижней грани",point["below"]+" из "+point["n"]);
        caption.Text="Teng    /    Uз = "+Num(Gate)+" В    ·    Uст = "+Num(Drain)+" В    /    Карточки для "+width+" пс";
        plot.SampleTicks=true;plot.MarkedX=width;
        Graph(points,"window_ps","Ширина скользящего окна, пс","фКл",
            single?"lower_fC|maxMean_fC|bestSeed_fC":"lower_fC|upper_fC|maxMean_fC|bestSeed_fC",
            single?"Teng|По средней|Лучший повтор":"Нижняя грань|Верхняя грань|По средней|Лучший повтор",false);
        plot.Message="Сравниваются максимальные интегралы для средней кривой и лучшего отдельного повтора.";
        note.Text=(single?"При Uз = 0 В в работе Teng используется одна экспонента. Обе границы совпадают.":
            "Границы получены для положительных экспонент с разными временами спада."+
            (point["model"]=="slowUnknown"?" Медленное время неизвестно. Верхняя оценка допускает постоянный ток.":""))+
            " Последняя карточка показывает, сколько отдельных повторов дают заряд ниже нижней границы.";
    }
    void LongPulse(bool charge){
        var records=longPulse.Where(r=>N(r,"gate_V")==Gate&&N(r,"time_ps")>=0).ToList();
        var high=records.Where(r=>r["geom"]=="pd").ToDictionary(r=>N(r,"time_ps"));
        var rows=new List<Row>();
        foreach(var r in records.Where(r=>r["geom"]=="base")){
            if(!charge&&r["lab_mA"]=="")continue;
            var other=high[N(r,"time_ps")];
            rows.Add(new Row(r){{"pd_mA",other["model_mA"]},{"pd_pC",other["model_pC"]}});
        }
        var last=rows.Last();
        string suffix=charge?"_pC":"_mA",units=charge?"пКл":"мА";
        Fact(0,"Время, нс",Num(N(last,"time_ps")*.001));
        Fact(1,"Опыт, "+units,Fixed(N(last,"lab"+suffix)));
        Fact(2,"Базовый, "+units,Fixed(N(last,"model"+suffix)));
        Fact(3,"Больше акцепторов",Fixed(N(last,"pd"+suffix)));
        caption.Text="Teng    /    Uз = "+Num(Gate)+" В    ·    Uст = 0,6 В    /    Последний отсчёт";
        plot.Time=true;
        Graph(rows,"time_ps","Время, пс   ·   шкала log₁₀(1 + t / пс)",units,
            "lab"+suffix+"|model"+suffix+"|pd"+suffix,"Опыт|3·10¹⁷ см⁻³|10¹⁸ см⁻³",false);
        note.Text="Первые 90 пс рассчитаны методом Монте-Карло, далее использованы дрейф и диффузия. Два повтора. Время в опыте отсчитывается от пика, в модели от центра засветки. Сравнение начала условно.";
    }
    void GateGraph(int kind){
        int lambda=kind==6?650:532;
        var subset=borz.Where(r=>N(r,"lambda_nm")==lambda);
        var reference=subset.Single(r=>N(r,"drain_V")==.5);
        Fact(0,"Длина волны, нм",lambda.ToString());
        Fact(1,"ICMNE, ΔI / I₀",Fixed(N(reference,"observed")));
        Fact(2,"МК, ΔI / I₀",Fixed(N(reference,"emc")));
        Fact(3,"Создано пар",Num(Math.Round(N(reference,"pairs"),1)));
        caption.Text="Борздов и соавт.    /    ICMNE 2021    /    Карточки при Uст = 0,5 В";
        if(kind==7){
            Graph(timeGate.Where(r=>N(r,"lambda_nm")==532&&N(r,"drain_V")==.5),
                "time_ps","Время, пс   ·   начало засветки в 1 пс","ΔI / I₀","fractional","МК, 532 нм",false);
        }else Graph(subset,"drain_V","Напряжение стока, В","ΔI / I₀","observed|emc|dd",
                   "ICMNE 2021|Монте-Карло|Дрейф",true);
        note.Text="ICMNE — опубликованный численный опыт. Приращение тока стока нормировано на темновой ток. Усредняющее окно 0,5 пс, фиксированный интервал поиска пика 1–3 пс. Время импульса в тезисах не задано.";
    }
    void VerifyChart(string directory,string key){
        Application.DoEvents();string prefix=Path.Combine(directory,"emc-"+key);
        File.WriteAllText(prefix+".csv",MosLab.Csv(plot.Data));
        using(var screenshot=new Bitmap(Width,Height)){
            DrawToBitmap(screenshot,new Rectangle(0,0,Width,Height));screenshot.Save(prefix+".png",ImageFormat.Png);
        }
    }
    void VerifyStudy(string directory,string name,int kind,double vg,double vd,int option){
        chart.SelectedIndex=kind;
        gate.SelectedIndex=Array.IndexOf(gates,vg);
        drain.SelectedIndex=Array.IndexOf(drains,vd);
        variant.SelectedIndex=option;
        if(!variant.Visible||!plot.MarkedX.HasValue||Gate!=vg||Drain!=vd||
           plot.Map||plot.Time||plot.SampleTicks!=(kind!=Components&&kind!=Forecast)||
           (kind==WeakSignal)!=(plot.IntervalSeries=="fixedMean"&&plot.IntervalHalf=="fixedHalf"))
            throw new InvalidDataException("Проверьте выбранный режим "+name+".");
        VerifyChart(directory,name);
    }
    void VerifyContacts(string path,string saved){
        tabs.SelectedIndex=6;
        reservoir.SelectedIndex=1;
        edits["emc.contactDonors_cm3"].Text="9e18";
        edits["emc.contact_nm"].Text="27,5";
        string custom=json.Serialize(Input());
        Preset("teng",true);
        if(reservoir.SelectedIndex!=0||edits["emc.contactDonors_cm3"].Text!="0"||edits["emc.contact_nm"].Text!="25")
            throw new InvalidDataException("Изменились значения контактов по умолчанию.");
        Apply(json.Deserialize<Options>(custom));
        if(reservoir.SelectedIndex!=1||NContact("contactDonors_cm3")!=9e18||NContact("contact_nm")!=27.5)
            throw new InvalidDataException("Не восстановлены параметры контактов.");
        var invalid=new Options{{"reservoir","other"},{"contact_nm",1},{"contactDonors_cm3",2e17}};
        foreach(var entry in invalid){
            var input=json.Deserialize<Options>(custom);
            ((Options)input["emc"])[entry.Key]=entry.Value;
            bool rejected=false;
            try{Apply(input);}catch(InvalidDataException){rejected=true;}
            if(!rejected||json.Serialize(Input())!=custom)
                throw new InvalidDataException("Неверная проверка "+entry.Key+".");
        }
        File.WriteAllText(Path.Combine(path,"emc-contact.json"),custom,new System.Text.UTF8Encoding(false));
        status.Text="Для следующего расчёта выбрана инжекция Ферми–Дирака. На графике показаны архивные токи.";
        VerifyStudy(path,"contacts",Injection,1,.6,0);
        Apply(json.Deserialize<Options>(saved));
    }
    double NContact(string key){return ValueOr((Options)Input()["emc"],key,0);}
    public void Verify(string path){
        Directory.CreateDirectory(path);ShowInTaskbar=false;StartPosition=FormStartPosition.Manual;Location=new Point(-8100,-8100);
        Show();Application.DoEvents();
        string[] names={"bias","error","signal","carriers","compare","green","red","decay","charge","long","bounds","groups"};
        for(int i=0;i<names.Length;i++){
            chart.SelectedIndex=i;gate.SelectedIndex=i==1||i==4||i>=9?gates.Length-1:0;
            tabs.SelectedIndex=i==3?1:i==4?2:i==8?3:0;
            VerifyChart(path,names[i]);
        }
        var result=Path.Combine(path,"emc-live");
        VerifyStudy(path,"components",Components,1,.6,0);
        VerifyStudy(path,"rc",Components,0,1,5);
        VerifyStudy(path,"saturation",Saturation,0,.6,7);
        VerifyStudy(path,"injection",Injection,1,1,0);
        VerifyStudy(path,"donors",Saturation,1,.1,1);
        tabs.SelectedIndex=3;
        VerifyStudy(path,"step",FieldStep,1,.6,0);
        VerifyStudy(path,"explicit",FieldStep,0,.6,1);
        tabs.SelectedIndex=0;
        VerifyStudy(path,"weak532",WeakSignal,0,.5,0);
        VerifyStudy(path,"weak650",WeakSignal,0,.75,1);
        VerifyStudy(path,"timing",PeakTime,.4,.6,0);
        VerifyStudy(path,"fixed",PeakTime,0,.1,1);
        VerifyStudy(path,"times",PeakTime,1,1,2);
        VerifyStudy(path,"window",Window,1,.6,0);
        VerifyStudy(path,"single",Window,0,.6,2);
        VerifyStudy(path,"profile",Profiles,1,.6,0);
        VerifyStudy(path,"profileDark",Profiles,1,1,1);
        VerifyStudy(path,"profileCharge",Profiles,0,.1,2);
        VerifyStudy(path,"shape",Shape,1,1,0);
        VerifyStudy(path,"margin",Shape,0,.6,1);
        VerifyStudy(path,"forecast",Forecast,1,.6,0);
        VerifyStudy(path,"forecastAll",Forecast,0,.6,1);
        VerifyStudy(path,"residual",Forecast,1,.6,2);
        chart.SelectedIndex=9;gate.SelectedIndex=gates.Length-1;
        if(variant.Visible||plot.IntervalSeries!=null||plot.MarkedX.HasValue||plot.SampleTicks)
            throw new InvalidDataException("Сохранились настройки предыдущего графика.");
        tabs.SelectedIndex=4;split.Checked=true;
        repeats.SelectedIndex=3;workers.SelectedIndex=1;pairs.SelectedIndex=3;
        var saved=json.Serialize(Input());
        Preset("borzdov",false);Apply(json.Deserialize<Options>(saved));
        if(!split.Checked||frozen.Checked||pairs.SelectedIndex!=3||workers.SelectedIndex!=1||repeats.SelectedIndex!=3)
            throw new InvalidDataException("Не восстановлены поля расчёта.");
        File.WriteAllText(Path.Combine(path,"emc-input.json"),saved,new System.Text.UTF8Encoding(false));
        status.Text="Выбрана схема с двумя полушагами поля. График показывает архивный расчёт.";
        VerifyChart(path,"settings");
        tabs.SelectedIndex=5;VerifyChart(path,"batch");
        VerifyContacts(path,saved);
        if(Directory.Exists(result)){
            Apply(json.Deserialize<Options>(File.ReadAllText(Path.Combine(result,"input.json"))));
            DisplayRun(result);
            VerifyChart(path,"live");
            chart.SelectedIndex=archiveCount+1;VerifyChart(path,"integral");
            chart.SelectedIndex=archiveCount+2;VerifyChart(path,"excess");
            if(current.ContainsKey("spectrum")){
                var views=new[]{"potential","n","p","energy","current","spectrum"};
                for(int i=0;i<views.Length;i++){
                    chart.SelectedIndex=archiveCount+(current.ContainsKey("relaxation")?4:3)+i;
                    VerifyChart(path,views[i]);
                }
            }
        }
        Close();
    }
}
}
