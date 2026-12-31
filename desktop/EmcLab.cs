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
    readonly ComboBox chart=new ComboBox(),gate=new ComboBox(),drain=new ComboBox();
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
    readonly int archiveCount;
    readonly double[] gates={0,.4,.6,1},drains={.1,.2,.4,.6,.8,1};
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
        Text="MOS Studio 2.18    /    Ансамблевый метод Монте-Карло";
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
        tabs.SetBounds(10,48,348,475);tabs.Font=small;tabs.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;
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
               "Teng   ·   площадь за 30 пс","Сходимость   ·   группы засветки");
        archiveCount=chart.Items.Count;
        gateLabel=TextAt(this,"Uз, В",768,78,56,35,bold,slate);
        Choice(this,gate,820,84,112,gates.Select(Num).ToArray());
        drainLabel=TextAt(this,"Uст, В",963,78,73,35,bold,slate);
        Choice(this,drain,1026,84,146,drains.Select(Num).ToArray());
        drain.SelectedIndex=3;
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
        chart.SelectedIndexChanged+=delegate{ShowChart();};
        gate.SelectedIndexChanged+=delegate{ShowChart();};
        drain.SelectedIndexChanged+=delegate{ShowChart();};
        ticker.Interval=320;ticker.Tick+=Watch;
        FormClosing+=delegate{Stop();};FormClosed+=delegate{ticker.Dispose();};
        Preset("teng",true);ShowChart();
    }
    void Fact(int index,string name,string text){labels[index].Text=name;facts[index].Text=text;}
    void Graph(IEnumerable<Row> values,string axis,string axisText,string units,string keys,string names,bool dots){
        plot.Observations=dots;plot.Axis=axis;plot.XName=axisText;plot.Units=units;
        plot.Keys=keys.Split('|');plot.Names=names.Split('|');plot.Data=values.OrderBy(r=>N(r,axis)).ToList();
        if(plot.Data.Count<2)throw new InvalidDataException("Слишком мало точек для графика");
        plot.Invalidate();
    }
    void ShowChart(){
        int k=chart.SelectedIndex;
        if(k<0)return;
        gate.Enabled=k<=4||k==10;drain.Enabled=k<=3||k==10;
        gateLabel.Visible=gate.Visible=drainLabel.Visible=drain.Visible=k<archiveCount&&(k<5||k>=8);
        plot.Map=false;plot.Signed=false;plot.Time=false;plot.Kind=0;plot.Mult=1;
        if(k>=archiveCount){Personal(k-archiveCount);return;}
        if(k==4||k==8||k==9||k==11){
            gate.Enabled=true;
            if(Gate!=0&&Gate!=1){gate.SelectedIndex=Gate<.5?0:3;return;}
            if(Drain!=.6){drain.SelectedIndex=3;return;}
        }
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
    public void Verify(string path){
        Directory.CreateDirectory(path);ShowInTaskbar=false;StartPosition=FormStartPosition.Manual;Location=new Point(-8100,-8100);
        Show();Application.DoEvents();
        string[] names={"bias","error","signal","carriers","compare","green","red","decay","charge","long","bounds","groups"};
        for(int i=0;i<names.Length;i++){
            gate.SelectedIndex=i==1||i==4||i>=9?3:0;chart.SelectedIndex=i;
            tabs.SelectedIndex=i==3?1:i==4?2:i==8?3:0;
            VerifyChart(path,names[i]);
        }
        var result=Path.Combine(path,"emc-live");
        chart.SelectedIndex=9;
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
