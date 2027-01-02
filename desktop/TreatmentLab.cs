// Shared local Windows controls, CSV schema checks and cancellable solver process for paired Si treatments.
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
abstract class Treatment {
    public readonly Options Input;
    public readonly string Folder;
    public readonly Table Metrics,Depth,Transport,Iv,Thermal;
    protected readonly List<Dictionary<string,string>> MetricRows;
    public readonly string[] Flags;
    public double Center {get{return Number(Input,"center_um");}}
    public double Current {get{return Number(Input,"current_Acm2");}}
    readonly string[] states;
    protected static double Number(Options p,string k){return Convert.ToDouble(p[k],CultureInfo.InvariantCulture);}
    string Order(string suffix){return String.Join(" ",states.Select(s=>s+suffix));}
    protected Treatment(Options input,string path,string example,string[] ids,IEnumerable<string> metricKeys,
                        string columns,string[] profiles,string active){
        Input=input;Folder=path;
        bool builtIn=path==null;
        string source=path??example;
        states=ids;
        var rows=Lab.Rows(source,builtIn,"metrics");
        if(rows.Count!=states.Length||!rows.All(r=>r.ContainsKey("state")&&r.ContainsKey("flags"))||
           states.Any(s=>rows.Count(r=>r["state"]==s)!=1))throw new InvalidDataException("Проверьте режимы в metrics.csv.");
        rows=states.Select(s=>rows.First(r=>r["state"]==s)).ToList();
        Flags=rows.Select(r=>r["flags"]).ToArray();
        MetricRows=rows;
        Metrics=new Table(rows,String.Join(" ",metricKeys.Distinct()));
        foreach(string k in profiles)columns+=" "+Order(k);
        var profile=Lab.Rows(source,builtIn,"depth");
        Depth=new Table(profile,columns,"x_um");
        // Mobility is undefined in the first micron. Keep the actual
        // transport mesh and leave the emitter out of the plot and CSV.
        var bulk=profile.Where((r,i)=>Depth.At("x_um",i)>=1).ToList();
        Transport=new Table(bulk,"x_um "+Order("Nppm")+" "+Order("Pppm"),"x_um");
        Iv=new Table(Lab.Rows(source,builtIn,"iv"),"J_Acm2 "+Order("_V"),"J_Acm2");
        Thermal=new Table(Lab.Rows(source,builtIn,"thermal"),"time_ns axis_K surface_K mean_K","time_ns");
        Validate(active);
    }
    void Validate(string active){
        if(Depth.At("x_um")>Center||Depth["x_um"].Last()<Center||Iv.At("J_Acm2")<0||
           Iv["J_Acm2"].Last()<Current-1e-8||Thermal.At("time_ns")<0)
            throw new InvalidDataException("Сетка не охватывает выбранный слой или рабочую точку.");
        int point=Array.FindIndex(Iv["J_Acm2"],j=>Math.Abs(j-Current)<1e-10);
        if(point<0)throw new InvalidDataException("В таблице ВАХ нет рабочей точки.");
        for(int i=0;i<states.Length;i++){
            double flag=Metrics.At("selective",i),peak=Metrics.At("peak_um",i);
            double mv=1000*(Metrics.At("Vce_V",i)-Metrics.At("Vce_V"));
            if((flag!=0&&flag!=1)||peak<0&&peak!=-1||Metrics.At("muN",i)<=0||Metrics.At("muP",i)<=0||
               Metrics.At("tauLocal_ns",i)<=0||Math.Abs(mv-Metrics.At("delta_mV",i))>1e-6*Math.Max(1,Math.Abs(mv))||
               Math.Abs(Metrics.At("Vce_V",i)-Iv.At(states[i]+"_V",point))>1e-8||
               Depth[states[i]+active].Any(v=>v<0))throw new InvalidDataException("Несогласованные данные режима «"+states[i]+"».");
        }
    }
    protected Data TimeSeries(bool zoom){
        double[] time=Thermal["time_ns"];
        bool ps=zoom&&Number(Input,"width_ps")<=10;
        var trace=new Data(ps?"time_ps":"time_ns",ps?"Время, пс":"Время, нс","К",
            ps?time.Select(t=>t*1000).ToArray():time,
            new Line("axis_K","Ось в центре слоя",MosPlot.Rust,Thermal["axis_K"]),
            new Line("mean_K","Средняя по пятну",MosPlot.Teal,Thermal["mean_K"],DashStyle.Dash),
            new Line("surface_K","Поверхность",MosPlot.Blue,Thermal["surface_K"],DashStyle.Dot));
        trace.Note="Температура за один лазерный импульс. Радиус усреднения "+Lab.Num(Number(Input,"radius_um"))+" мкм.";
        if(!zoom)return trace;
        double end=trace.X[0]+Math.Max(12*Number(Input,"width_ps"),6)*(ps?1:.001);
        return trace.Window(trace.X[0],end-trace.X[0]);
    }
}

abstract class TreatmentLab<T> : Form where T:Treatment {
    protected static readonly CultureInfo Inv=CultureInfo.InvariantCulture;
    protected static readonly Encoding Utf8=new UTF8Encoding(false);
    protected static readonly Color Ink=MosPlot.Ink,Teal=MosPlot.Teal,Slate=MosPlot.Slate,Rust=MosPlot.Rust;
    protected static double Number(Options p,string k){return Convert.ToDouble(p[k],Inv);}
    protected static string Num(double x){return Lab.Num(x);}
    static readonly string[] Absorption={"thermal","cold"},Propagation={"wave","rays"};
    protected const AnchorStyles TR=AnchorStyles.Top|AnchorStyles.Right,LR=AnchorStyles.Left|AnchorStyles.Right;
    protected readonly Font heading=new Font("Segoe UI Semibold",16f),bold=new Font("Segoe UI Semibold",10f),
        regular=new Font("Segoe UI",10f),small=new Font("Segoe UI",9f);
    protected readonly ComboBox chart=new ComboBox(),table=new ComboBox(),alpha=new ComboBox(),propagation=new ComboBox();
    protected readonly Button open=new Button(),save=new Button(),reset=new Button(),run=new Button(),folder=new Button();
    protected readonly CheckBox[] branches;
    protected readonly ComboBox range=new ComboBox();
    protected readonly CheckBox early=new CheckBox();
    protected readonly Label[] columns=new Label[7];
    protected readonly Label[,] cells;
    protected readonly TabControl tabs=new TabControl();
    protected readonly AnnealChart graph=new AnnealChart();
    protected readonly TextBox details=new TextBox();
    protected readonly ToolTip help=new ToolTip{AutoPopDelay=12000};
    protected readonly ContextMenuStrip importMenu=new ContextMenuStrip();
    protected readonly Dictionary<string,TextBox> fields=new Dictionary<string,TextBox>();
    protected readonly Dictionary<string,double[]> limits=new Dictionary<string,double[]>();
    protected readonly Timer timer=new Timer{Interval=150};
    protected readonly JavaScriptSerializer json=new JavaScriptSerializer{MaxJsonLength=65536,RecursionLimit=6};
    protected readonly Options defaults;
    protected Label status,caption,warning,description,interval;
    protected bool updating;
    protected T current;
    protected Options pending;
    protected Process job;
    protected string output;
    protected volatile string message;
    readonly string command;
    protected abstract void Example();
    protected abstract void Editor(TabPage layer);
    protected abstract void Workspace();
    protected abstract void Redraw();
    protected abstract void Readout();
    protected abstract void Diagnostics(T data);
    protected abstract T CreateResults(Options input,string path);
    protected abstract string Stem {get;}
    protected virtual void FillOptions(Options p){}
    protected virtual void ReadOptions(Options p){}
    protected virtual void CheckOptions(Options p){}
    protected Label LabelAt(Control parent,string text,int x,int y,int w,int h,Font font,Color color){
        var label=new Label{Text=text,Font=font,ForeColor=color,TextAlign=ContentAlignment.MiddleLeft,AutoEllipsis=true};
        label.SetBounds(x,y,w,h);parent.Controls.Add(label);return label;
    }
    protected void Choice(Control parent,ComboBox combo,int x,int y,int w,string accessible,params string[] names){
        combo.DropDownStyle=ComboBoxStyle.DropDownList;combo.Font=regular;combo.AccessibleName=accessible;
        combo.Items.AddRange(names);combo.SelectedIndex=0;combo.SetBounds(x,y,w,30);parent.Controls.Add(combo);
    }
    protected Button ActionAt(Control parent,Button b,string name,int x,int y,int w,Color color,EventHandler click){
        b.Text=name;b.SetBounds(x,y,w,34);b.Font=bold;b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.BackColor=color;b.ForeColor=Color.White;b.Cursor=Cursors.Hand;b.Click+=click;
        parent.Controls.Add(b);return b;
    }
    protected TreatmentLab(string mode,string headingText,string subtitle,string example,int count){
        command=mode;branches=new CheckBox[count];cells=new Label[count,7];
        Text="MOS Studio "+Assembly.GetExecutingAssembly().GetName().Version.ToString(2)+"    /    "+headingText;
        AutoScaleMode=AutoScaleMode.None;StartPosition=FormStartPosition.CenterScreen;
        Font=regular;BackColor=MosPlot.Paper;ForeColor=Ink;ClientSize=new Size(1232,712);MinimumSize=Size;
        var top=new Panel{Dock=DockStyle.Top,Height=62,BackColor=Ink};Controls.Add(top);
        LabelAt(top,"MOS Studio",19,5,157,50,heading,Color.White);
        LabelAt(top,"IGBT    /    "+subtitle,170,9,270,44,regular,Color.FromArgb(167,217,211));
        importMenu.Items.Add("Задание JSON…",null,delegate{Open(false);});
        importMenu.Items.Add("Результаты расчёта…",null,delegate{Open(true);});
        ActionAt(top,reset,"Пример 8 мкм",461,14,140,Teal,delegate{Example();}).Anchor=TR;
        ActionAt(top,open,"Открыть   ▾",613,14,134,Slate,delegate{importMenu.Show(open,0,open.Height);}).Anchor=TR;
        ActionAt(top,save,"Сохранить JSON",759,14,160,Slate,Save).Anchor=TR;
        ActionAt(top,new Button(),"CSV графика",931,14,137,Slate,Export).Anchor=TR;
        ActionAt(top,new Button(),"Снимок PNG",1080,14,134,Slate,ImageExport).Anchor=TR;
        using(var reader=Lab.Resource(example+"json"))defaults=json.Deserialize<Options>(reader.ReadToEnd());
    }
    // Called after derived controls have been constructed.
    protected void Initialize(){
        BuildEditor();Workspace();
        chart.SelectedIndexChanged+=delegate{Redraw();};
        table.SelectedIndexChanged+=delegate{Readout();};
        range.SelectedIndexChanged+=delegate{Redraw();};early.CheckedChanged+=delegate{Redraw();};
        alpha.SelectedIndexChanged+=Changed;propagation.SelectedIndexChanged+=Changed;
        timer.Tick+=Watch;
        Example();
    }
    protected void Grid(string[] names,Color[] colors){
        int h=branches.Length*25+32;
        var panel=new Panel{BackColor=Color.White};panel.SetBounds(400,117,814,h);panel.Anchor=LR|AnchorStyles.Top;Controls.Add(panel);
        LabelAt(panel,"Режим на графике",12,3,155,25,small,Slate);
        int[] starts={150,246,342,438,534,630,726,812};
        for(int j=0;j<7;j++){
            int x=starts[j],w=starts[j+1]-x;
            columns[j]=LabelAt(panel,"",x,3,w,25,small,Slate);
            for(int i=0;i<branches.Length;i++)cells[i,j]=LabelAt(panel,"",x,28+i*25,w,24,bold,Ink);
        }
        for(int i=0;i<branches.Length;i++){
            var b=new CheckBox{Text=names[i],ForeColor=colors[i],Font=bold,AccessibleName="Показать режим "+names[i]};
            b.SetBounds(14,28+i*25,134,24);branches[i]=b;panel.Controls.Add(b);
            b.CheckedChanged+=delegate{
                if(updating)return;
                if(!branches.Any(x=>x.Checked)){b.Checked=true;return;}
                Redraw();
            };
        }
        graph.SetBounds(400,127+h,814,505-h);graph.Anchor=LR|AnchorStyles.Top|AnchorStyles.Bottom;Controls.Add(graph);
        description=LabelAt(this,"",400,636,814,28,bold,Teal);description.Anchor=LR|AnchorStyles.Bottom;
        warning=LabelAt(this,"",400,665,814,36,small,Rust);warning.Anchor=LR|AnchorStyles.Bottom;
    }
    static bool NoValue(string key,double v){return v<0&&(key=="peak_um"||key=="criticalScaleN"||key=="criticalScaleP");}
    protected void RenderGrid(string[] names,string[] headings,string[] keys,string[] hints,Func<int,Table> data){
        for(int j=0;j<7;j++){
            columns[j].Text=headings[j];help.SetToolTip(columns[j],hints[j]);
            string key=keys[j];
            for(int i=0;i<branches.Length;i++){
                var cell=cells[i,j];
                var source=data(j);
                if(source==null){
                    cell.Text="—";cell.ForeColor=Slate;help.SetToolTip(cell,"В этом расчёте нет micro.csv.");continue;
                }
                double v=source.At(key,i);
                bool flag=key=="selective"||key=="waveExtrapolated";
                string text=flag?(v==1?"Да":"Нет"):NoValue(key,v)?"—":Num(v);
                if(TextRenderer.MeasureText(text,bold).Width>cell.Width-3)
                    text=v.ToString("0.####E+0",CultureInfo.CurrentCulture);
                cell.Font=TextRenderer.MeasureText(text,bold).Width>cell.Width-3?small:bold;
                cell.Text=text;
                cell.ForeColor=flag?(v==1?(key=="selective"?Teal:Rust):Slate):key=="removed_pct"&&v<0?Rust:Ink;
                help.SetToolTip(cell,hints[j]+"\r\n"+names[i]+"   ·   "+(NoValue(key,v)?"нет значения":Lab.Editable(v)));
            }
        }
    }
    protected void SavePlot(string directory,string id,int kind){
        chart.SelectedIndex=kind;Application.DoEvents();Refresh();
        string path=Path.Combine(directory,command+"-"+id);
        File.WriteAllText(path+".csv",graph.Current.Csv(),Utf8);Screenshot(path+".png");
    }
    protected void ReadGrid(string directory,string id,string[] states,string[][] keys){
        var rows=states.Select(s=>new Options{{"state",s}}).ToArray();
        for(int mode=0;mode<keys.Length;mode++){
            table.SelectedIndex=mode;
            for(int i=0;i<states.Length;i++)for(int j=0;j<7;j++){
                string key=keys[mode][j],text=cells[i,j].Text;
                rows[i][key]=key=="selective"||key=="waveExtrapolated"?(text=="Да"?1:0):NoValue(key,-1)&&text=="—"?-1:
                    Double.Parse(text,NumberStyles.Float,CultureInfo.CurrentCulture);
            }
        }
        File.WriteAllText(Path.Combine(directory,command+"-"+id+"-ui.json"),json.Serialize(rows),Utf8);
        table.SelectedIndex=0;
    }
    protected bool VerifyLiveRun(string directory,string id,bool reject,string[] states){
        string work=Path.Combine(directory,command+"-"+id+"-run");
        if(Directory.Exists(work))work+="-"+Guid.NewGuid().ToString("N");
        var prior=current;
        Start(work);timer.Stop();
        if(!job.WaitForExit(150000))throw new TimeoutException("Таймаут проверки расчёта.");
        if(reject){
            if(job.ExitCode==0)throw new InvalidOperationException("Прогноз плавления не отклонён.");
            try{Finish();throw new InvalidOperationException("Принят результат при ошибке ядра.");}
            catch(InvalidDataException err){
                if(!err.Message.Contains("1685")||!Object.ReferenceEquals(current,prior)||File.Exists(Path.Combine(output,"iv.csv")))
                    throw new InvalidOperationException("После перегрева показана новая ВАХ.");
                File.WriteAllText(Path.Combine(directory,command+"-hot.txt"),err.Message,Utf8);
            }
            return false;
        }
        Finish();
        if(Object.ReferenceEquals(prior,current)||!tabs.Enabled||!folder.Enabled)
            throw new InvalidDataException("Результаты расчёта не обновлены.");
        var loaded=LoadRun(output);
        Lab.CheckSame(Input(),loaded.Input);
        if(!loaded.Iv["J_Acm2"].SequenceEqual(current.Iv["J_Acm2"])||states.Any(s=>!loaded.Iv[s+"_V"].SequenceEqual(current.Iv[s+"_V"])))
            throw new InvalidDataException("Импорт изменил данные опыта.");
        var wrong=new Options(current.Input);wrong["center_um"]=22;
        try{LoadRun(output,wrong);throw new InvalidOperationException("Приняты чужие параметры задания.");}
        catch(InvalidDataException){}
        return true;
    }
    protected TabPage Page(string name){
        var page=new TabPage(name){AutoScroll=true,BackColor=Color.White,Font=regular};tabs.TabPages.Add(page);return page;
    }
    protected void Field(Control parent,string key,string text,int line,double min,double max){
        int y=9+line*34;
        var label=LabelAt(parent,text,10,y,204,26,regular,Ink);
        var box=new TextBox{Font=regular,AccessibleName=text,TextAlign=HorizontalAlignment.Right};
        box.SetBounds(216,y+1,100,26);parent.Controls.Add(box);box.TextChanged+=Changed;
        fields.Add(key,box);limits.Add(key,new[]{min,max});
        string hint=Num(min)+" … "+Num(max);
        help.SetToolTip(box,hint);help.SetToolTip(label,hint);
    }
    void BuildEditor(){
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
        Editor(layer);
        var limitsTab=Page("Проверки");
        LabelAt(limitsTab,"Ограничения расчёта",10,7,310,30,bold,Teal);
        details.Multiline=true;details.ReadOnly=true;details.BorderStyle=BorderStyle.None;details.ScrollBars=ScrollBars.Vertical;
        details.Font=regular;details.BackColor=Color.White;details.ForeColor=Ink;
        details.AccessibleName="Ограничения расчёта";limitsTab.Controls.Add(details);details.SetBounds(10,41,311,347);
        ActionAt(left,run,"Рассчитать на CPU",14,505,209,Teal,Calculate).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        ActionAt(left,folder,"Результаты",231,505,119,Slate,Folder).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        status=LabelAt(left,"",15,545,334,67,small,Slate);status.Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
    }

    protected void LaserPage(string yieldLabel,bool oxygen=false){
        var laser=Page("Лазер");
        Field(laser,"wavelength_nm","Длина волны, нм",0,460,1600);
        Field(laser,"energy_nJ","Энергия импульса, нДж",1,0,1e5);
        Field(laser,"width_ps","Длительность, пс",2,.2,1e4);
        Field(laser,"focus_um","Фокус от эмиттера, мкм",3,0,50);
        Field(laser,"waist_um","Радиус пучка, мкм",4,.5,60);
        Field(laser,"pulses","Число импульсов",5,1,oxygen?1e7:1e6);
        LabelAt(laser,"Поглощение",10,213,122,26,regular,Ink);
        Choice(laser,alpha,134,214,182,"Поглощение","С нагревом α(T)","При 300 К");
        Field(laser,"fca_cm2","Сечение FCA, см²",7,0,1e-15);
        Field(laser,"yieldPair",yieldLabel,8,0,1);
        LabelAt(laser,"Оптика",10,315,102,26,regular,Ink);
        Choice(laser,propagation,116,316,200,"Распространение","Волновая","Лучевая");
        help.SetToolTip(propagation,"Волновая модель учитывает эффект Керра и плазменную поправку Друде.");
        if(oxygen){
            Field(laser,"beta_cmGW","β, см/ГВт · −1 авто",10,-1,1e5);
            help.SetToolTip(fields["beta_cmGW"],"Межзонное двухфотонное поглощение. −1 выбирает значение модели, 0 выключает этот канал.");
            LabelAt(laser,"Энергия указана до отражения.",10,377,308,24,small,Slate);
        }else LabelAt(laser,"Указана энергия до отражения. При 808 нм выберите лучевую оптику.",10,348,308,50,small,Slate);
    }
    protected TabPage DevicePage(bool refinement=false){
        var device=Page("Режим");
        Field(device,"bath_K","Температура, К",0,300,500);
        Field(device,"seconds","Общая выдержка, с",1,.001,1e5);
        Field(device,"radius_um","Радиус области, мкм",2,.2,30);
        Field(device,"current_Acm2","Плотность тока, А/см²",3,1,300);
        Field(device,"gate_V","Затвор, В",4,8,20);
        Field(device,"tau_ns","Время жизни, нс",5,300,10000);
        Field(device,"quality","Уровень сетки",8,1,3);
        if(refinement){
            Field(device,"refinement","Сгущение z, r, t · 0–4",9,0,4);
            help.SetToolTip(fields["refinement"],"0 сохраняет сетку 2.23. Уровни 1–4 уточняют поле по глубине, радиусу и времени.");
        }
        interval=LabelAt(device,"",10,refinement?349:319,308,refinement?49:74,small,Slate);
        return device;
    }
    protected Options Normalize(Options source){
        if(source==null)throw new InvalidDataException("Проверьте параметры опыта в формате JSON.");
        var p=new Options(defaults);
        foreach(var item in source){
            if(!defaults.ContainsKey(item.Key))throw new InvalidDataException("Неизвестный параметр "+item.Key);
            p[item.Key]=item.Value;
        }
        CheckOptions(p);
        if(!Absorption.Contains(p["alphaMode"] as string)||
           !Propagation.Contains(p["propagation"] as string))throw new InvalidDataException("Проверьте модель поглощения и оптики.");
        foreach(var item in limits){
            string key=item.Key;
            object v=p[key];double[] range=item.Value;
            if(!(v is double||v is int||v is long||v is decimal))
                throw new InvalidDataException("Ожидается число в поле «"+fields[key].AccessibleName+"».");
            double x=Number(p,key);
            if(key=="beta_cmGW"&&x<0&&x!=-1)throw new InvalidDataException("Для β укажите −1 или неотрицательное число.");
            bool whole=key=="quality"||key=="pulses"||key=="fpOrder"||key=="refinement";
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
    protected void Apply(Options p){
        updating=true;
        try{
            ReadOptions(p);
            alpha.SelectedIndex=Array.IndexOf(Absorption,(string)p["alphaMode"]);
            propagation.SelectedIndex=Array.IndexOf(Propagation,(string)p["propagation"]);
            foreach(var pair in fields)pair.Value.Text=Lab.Editable(Number(p,pair.Key));
            UpdateFields();
        }finally{updating=false;}
    }
    protected bool ReadField(string key,out double n){
        return Double.TryParse(fields[key].Text.Replace(',','.'),NumberStyles.Float,Inv,out n)&&Math.Abs(n)<1e50;
    }
    protected virtual void UpdateFields(){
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
    protected Options Input(){
        var p=new Options{{"alphaMode",Absorption[alpha.SelectedIndex]},{"propagation",Propagation[propagation.SelectedIndex]}};
        FillOptions(p);
        foreach(var item in fields){
            double x;
            if(!ReadField(item.Key,out x))throw new InvalidDataException("Проверьте число в поле «"+item.Value.AccessibleName+"».");
            p.Add(item.Key,x);
        }
        return Normalize(p);
    }
    protected void Stale(string text){
        status.ForeColor=Rust;
        status.Text=text+" Показаны предыдущие результаты. Для обновления нажмите «Рассчитать на CPU».";
    }
    protected void Changed(object sender,EventArgs e){
        if(updating)return;
        UpdateFields();Stale("Параметры изменены.");
    }
    protected void Display(T data,string message){
        Apply(data.Input);
        current=data;folder.Enabled=data.Folder!=null;
        caption.Text=Num(data.Center-.5)+"–"+Num(data.Center+.5)+" мкм    ·    "+Num(Number(data.Input,"bath_K"))+" К    ·    "+Num(data.Current)+" А/см²";
        status.ForeColor=Slate;status.Text=message;
        Diagnostics(data);Readout();Redraw();
    }
    protected void Choose(params int[] selected){
        updating=true;
        try{for(int i=0;i<branches.Length;i++)branches[i].Checked=selected.Contains(i);}
        finally{updating=false;}
        Redraw();
    }
    Options ReadInput(string file){
        if(new FileInfo(file).Length>65536)throw new InvalidDataException("Слишком большой файл параметров.");
        return Normalize(json.Deserialize<Options>(File.ReadAllText(file,Utf8)));
    }
    protected T LoadRun(string path,Options expected=null){
        string summary=Path.Combine(path,"summary.json"),input=Path.Combine(path,"input.json");
        var reader=new JavaScriptSerializer{MaxJsonLength=4194304,RecursionLimit=32};
        if(new FileInfo(summary).Length>reader.MaxJsonLength)throw new InvalidDataException("Слишком большой файл summary.json.");
        var report=reader.Deserialize<Options>(File.ReadAllText(summary,Utf8));
        if(report==null||!report.ContainsKey("parameters"))throw new InvalidDataException("В сводке нет параметров опыта.");
        var p=Normalize(report["parameters"] as Options);
        if(File.Exists(input))Lab.CheckSame(p,ReadInput(input));
        if(expected!=null)Lab.CheckSame(expected,p);
        return CreateResults(p,path);
    }
    void Notify(Exception error){
        MessageBox.Show(this,error.Message,Text,MessageBoxButtons.OK,MessageBoxIcon.Warning);
    }
    void Open(bool results){
        using(var dialog=new OpenFileDialog{CheckFileExists=true}){
            dialog.Title=results?"Выберите summary.json в папке результата":"Выберите задание для команды "+command;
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
    protected void Write(string file,string filter,Action<string> write){
        try{
            using(var dialog=new SaveFileDialog{FileName=file,Filter=filter,OverwritePrompt=true}){
                if(dialog.ShowDialog(this)==DialogResult.OK)write(dialog.FileName);
            }
        }catch(Exception err){Notify(err);}
    }
    void Save(object sender,EventArgs e){
        Write(command+".json","Задание JSON|*.json",file=>File.WriteAllText(file,json.Serialize(Input()),Utf8));
    }
    void Export(object sender,EventArgs e){
        Write(Stem+".csv","Данные графика|*.csv",file=>File.WriteAllText(file,graph.Current.Csv(),Utf8));
    }
    protected void Screenshot(string file){Screenshot(this,file);}
    protected static void Screenshot(Control window,string file){
        using(var png=new Bitmap(window.Width,window.Height)){
            window.DrawToBitmap(png,new Rectangle(Point.Empty,window.Size));png.Save(file,ImageFormat.Png);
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
    protected void Start(string work){
        pending=Input();
        message="Расчёт прерван.";
        job=Lab.Launch(work,command,json.Serialize(pending),out output);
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
    protected void Finish(){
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

}
}
