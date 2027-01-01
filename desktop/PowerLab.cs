// The editor and the displayed calculation are separate snapshots. Changing
// an input never relabels the curves of the previous experiment.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.Drawing.Imaging;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Text;
using System.Web.Script.Serialization;
using System.Windows.Forms;
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;

namespace MosStudio {
sealed class PowerLab : Form {
    readonly Font title=new Font("Segoe UI Semibold",16),bold=new Font("Segoe UI Semibold",10),
        regular=new Font("Segoe UI",10),small=new Font("Segoe UI",9);
    static readonly Color Ink=MosPlot.Ink,Teal=MosPlot.Teal,Slate=MosPlot.Slate,Rust=MosPlot.Rust;
    static readonly CultureInfo Inv=CultureInfo.InvariantCulture;
    static readonly Encoding Utf8=new UTF8Encoding(false);
    static readonly string[] States={"reference","damage","combined"},Names={"Исходное","Дефекты","С гипотезой"};
    static readonly string[] Files={"metrics","depth","channel","iv","tail","mechanisms"};
    static readonly string[] Modes={"igbt","channel","laser","joint"};
    static readonly string[] Effects={"captureOnly","scatteringOnly","chargeOnly","damage","bulkRecovery","channelRecovery","combined"};
    const int EffectView=9;
    readonly JavaScriptSerializer json=new JavaScriptSerializer{MaxJsonLength=1048576,RecursionLimit=10};
    readonly Panel editor=new Panel{BackColor=Color.White};
    readonly TabControl tabs=new TabControl();
    readonly ComboBox view=new ComboBox(),mode=new ComboBox(),side=new ComboBox();
    readonly CheckBox zoom=new CheckBox();
    readonly MosPlot graph=new MosPlot();
    readonly Figure effects=new Figure();
    readonly Label[,] cells=new Label[3,5];
    readonly ToolTip help=new ToolTip();
    readonly Button open=new Button(),save=new Button(),run=new Button(),folder=new Button();
    readonly Dictionary<string,TextBox> fields=new Dictionary<string,TextBox>();
    readonly Dictionary<string,double[]> limits=new Dictionary<string,double[]>();
    readonly Timer timer=new Timer{Interval=150};
    readonly Options example;
    Label status,caption,warning,detail;
    bool loading;
    Options shown,pending;
    Dictionary<string,List<Row>> results;
    string last,output;
    Process job;
    volatile string error;
    const AnchorStyles TR=AnchorStyles.Top|AnchorStyles.Right;
    const AnchorStyles LR=AnchorStyles.Left|AnchorStyles.Right;
    static string Num(double x){return x.ToString("G5",CultureInfo.CurrentCulture);}
    static double Value(Options p,string key){return Convert.ToDouble(p[key],Inv);}
    static double N(Row r,string key){return Model.Number(r,key);}
    Label LabelAt(Control parent,string text,int x,int y,int w,int h,Font font,Color color){
        var l=new Label{Text=text,Font=font,ForeColor=color,TextAlign=ContentAlignment.MiddleLeft,AutoEllipsis=true};
        l.SetBounds(x,y,w,h);parent.Controls.Add(l);return l;
    }
    Button ButtonAt(Control parent,Button b,string name,int x,int y,int w,Color color,EventHandler click){
        b.Text=name;b.SetBounds(x,y,w,34);b.Font=bold;b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.BackColor=color;b.ForeColor=Color.White;b.Cursor=Cursors.Hand;b.Click+=click;
        parent.Controls.Add(b);return b;
    }
    void Choice(Control parent,ComboBox combo,int x,int y,int w,params string[] names){
        combo.DropDownStyle=ComboBoxStyle.DropDownList;combo.Font=regular;
        combo.Items.AddRange(names);combo.SelectedIndex=0;combo.SetBounds(x,y,w,30);parent.Controls.Add(combo);
    }
    public PowerLab(){
        Text="MOS Studio 2.22    /    Подвижность в кремниевом IGBT";
        StartPosition=FormStartPosition.CenterScreen;AutoScaleMode=AutoScaleMode.None;
        Font=regular;BackColor=MosPlot.Paper;ForeColor=Ink;ClientSize=new Size(1192,712);MinimumSize=Size;
        var top=new Panel{Dock=DockStyle.Top,Height=62,BackColor=Ink};Controls.Add(top);
        LabelAt(top,"MOS Studio",20,5,157,50,title,Color.White);
        LabelAt(top,"IGBT   /   Si   /   3300 В",180,9,184,44,regular,Color.FromArgb(167,217,211));
        ButtonAt(top,new Button(),"Пассивация",371,14,138,Teal,delegate{
            using(var anneal=new PassivationLab()){anneal.ShowDialog(this);}
        });
        ButtonAt(top,open,"Открыть JSON",521,14,147,Slate,Open).Anchor=TR;
        ButtonAt(top,save,"Сохранить JSON",680,14,161,Slate,Save).Anchor=TR;
        ButtonAt(top,folder,"Папка расчёта",853,14,157,Slate,Folder).Anchor=TR;
        ButtonAt(top,new Button(),"Экспорт CSV",1022,14,150,Teal,Export).Anchor=TR;
        editor.SetBounds(18,78,364,617);editor.Anchor=AnchorStyles.Top|AnchorStyles.Bottom|AnchorStyles.Left;Controls.Add(editor);
        LabelAt(editor,"ПРИМЕРЫ",15,5,240,27,bold,Teal);
        ButtonAt(editor,new Button(),"База",14,36,74,Slate,delegate{Preset(0);});
        ButtonAt(editor,new Button(),"Канал",96,36,74,Slate,delegate{Preset(1);});
        ButtonAt(editor,new Button(),"Оба слоя",178,36,90,Slate,delegate{Preset(3);});
        ButtonAt(editor,new Button(),"Лазер",276,36,74,Slate,delegate{Preset(2);});
        tabs.SetBounds(11,84,342,412);tabs.Font=small;tabs.Padding=new Point(4,4);
        tabs.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;editor.Controls.Add(tabs);
        Inputs();
        ButtonAt(editor,run,"Рассчитать на CPU",14,506,336,Teal,Calculate).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        status=LabelAt(editor,"",15,544,334,69,small,Slate);status.Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        Choice(this,view,400,81,326,"Подвижность электронов в базе","Подвижность дырок в базе",
            "Подвижность в канале","Дефекты в базе","Дефекты в канале","Избыток дырок в базе",
            "ВАХ   ·   напряжение на приборе","Хвост накопленного заряда","ВАХ   ·   сдвиг напряжения",
            "Сравнение механизмов");
        zoom.Text="Вблизи слоя";zoom.SetBounds(741,79,133,30);zoom.Checked=true;Controls.Add(zoom);
        caption=LabelAt(this,"",869,76,305,36,bold,Teal);caption.TextAlign=ContentAlignment.MiddleRight;caption.Anchor=TR;
        Summary();
        graph.SetBounds(400,252,774,364);graph.Anchor=LR|AnchorStyles.Top|AnchorStyles.Bottom;Controls.Add(graph);
        effects.Bounds=graph.Bounds;effects.Anchor=graph.Anchor;effects.Visible=false;effects.Paint+=DrawEffects;Controls.Add(effects);
        detail=LabelAt(this,"",402,620,770,32,bold,Ink);detail.Anchor=LR|AnchorStyles.Bottom;
        warning=LabelAt(this,"",402,652,770,43,small,Rust);warning.Anchor=LR|AnchorStyles.Bottom;
        example=ReadExample(0);
        mode.SelectedIndexChanged+=Changed;side.SelectedIndexChanged+=Changed;
        view.SelectedIndexChanged+=delegate{Redraw();};zoom.CheckedChanged+=delegate{Redraw();};
        timer.Tick+=Watch;
        Preset(0);
    }
    void Summary(){
        var panel=new Panel{BackColor=Color.White};panel.SetBounds(400,120,774,122);panel.Anchor=LR|AnchorStyles.Top;Controls.Add(panel);
        LabelAt(panel,"Состояние",16,4,126,25,small,Slate);
        string[] labels={"Uкэ, В","Q, мкКл/см²","t₁₀, нс","μ канала","μₙ / μₚ базы"};
        int[] starts={141,235,365,466,585,762};
        for(int j=0;j<labels.Length;j++){
            int x=starts[j],w=starts[j+1]-x;
            LabelAt(panel,labels[j],x,4,w,25,small,Slate);
            for(int i=0;i<3;i++)cells[i,j]=LabelAt(panel,"",x,29+i*29,w,28,bold,Ink);
        }
        for(int i=0;i<3;i++)LabelAt(panel,Names[i],16,29+i*29,122,28,bold,new[]{Teal,Rust,MosPlot.Blue}[i]);
    }
    TabPage Page(string name){
        var page=new TabPage(name){AutoScroll=true,BackColor=Color.White,Font=regular};tabs.TabPages.Add(page);return page;
    }
    void Field(TabPage page,string key,string text,int line,double min,double max){
        int y=13+line*35;
        var label=LabelAt(page,text,11,y,201,26,regular,Ink);
        var box=new TextBox{Font=regular,AccessibleName=text,TextAlign=HorizontalAlignment.Right};
        box.SetBounds(214,y+1,101,26);page.Controls.Add(box);box.TextChanged+=Changed;
        string hint=key+"   ·   "+Num(min)+" … "+Num(max);
        help.SetToolTip(box,hint);help.SetToolTip(label,hint);
        fields.Add(key,box);limits.Add(key,new[]{min,max});
    }
    void Inputs(){
        var layer=Page("Слой");
        LabelAt(layer,"Источник дефектов",11,12,140,28,regular,Ink);
        Choice(layer,mode,154,13,161,"Гауссов слой","Лазерная доза");
        Field(layer,"center_um","Центр от эмиттера, мкм",1,0,351);
        Field(layer,"sigma_um","Ширина σ, мкм",2,.002,120);
        Field(layer,"peak_cm3","Пик Nₜ, см⁻³",3,0,1e18);
        Field(layer,"extraGate_cm3","Слой у затвора, см⁻³",4,0,1e18);
        LabelAt(layer,"УСТРАНЯЕМАЯ ДОЛЯ РАССЕЯНИЯ",11,193,306,25,bold,Teal);
        Field(layer,"recovery","Доля в базе",6,0,1);
        Field(layer,"channelRecovery","Доля в канале",7,0,1);
        Field(layer,"chargedFraction","Доля заряда со знаком",8,-1,1);
        LabelAt(layer,"Слой у затвора расположен на глубине 18 нм при σ = 12 нм. Для отключения введите 0.",11,324,304,48,small,Slate);
        var light=Page("Лазер");
        LabelAt(light,"Ввод излучения",11,12,140,28,regular,Ink);
        Choice(light,side,154,13,161,"От эмиттера","От коллектора");
        Field(light,"energy_nJ","Энергия, нДж",1,0,100);
        Field(light,"width_ps","Длительность, пс",2,.2,10000);
        Field(light,"waist_um","Радиус пучка, мкм",3,.5,20);
        Field(light,"wavelength_nm","Длина волны, нм",4,400,1600);
        Field(light,"pulses","Число импульсов",5,1,1e6);
        Field(light,"dose_Jcm3","Масштаб дозы, Дж/см³",6,.01,1e4);
        Field(light,"ceiling_cm3","Предел Nₜ, см⁻³",7,1e10,1e18);
        LabelAt(light,"На вкладке «Слой» выберите «Лазерная доза». Глубина фокуса всегда отсчитывается от эмиттера. Дозовая модель не калибрована.",11,296,305,76,small,Slate);
        var transport=Page("Подвижность");
        Field(transport,"limitChannel","Предел μ канала",0,400,1000);
        Field(transport,"limitN","Предел μₙ в базе",1,1200,1800);
        Field(transport,"limitP","Предел μₚ в базе",2,420,700);
        Field(transport,"scatter_cm3","Рассеяние, см⁻³",3,1e15,1e20);
        Field(transport,"activation_cm3","Активация, см⁻³",4,1e10,1e20);
        Field(transport,"capture_cm2","Сечение захвата, см²",5,0,1e-13);
        LabelAt(transport,"Подвижности указаны в см²/(В·с). В исходной базе μₙ = 1200, μₚ = 420. В буфере с глубины 316 мкм обе величины умножаются на 0,8.",11,232,303,95,small,Slate);
        var device=Page("Режим");
        Field(device,"gate_V","Напряжение Uзэ, В",0,8,20);
        Field(device,"current_Acm2","Плотность тока, А/см²",1,1,300);
        Field(device,"tau_ns","Время жизни, нс",2,300,10000);
        Field(device,"quality","Уровень сетки (1–3)",3,1,3);
        LabelAt(device,"Сравнивайте значения при одинаковом токе. Для проверки сходимости повышайте уровень сетки от 1 до 3. Сохраните параметры в JSON до изменения режима.",11,165,304,104,small,Slate);
    }
    void Changed(object sender,EventArgs e){
        if(loading)return;
        if(sender==mode&&mode.SelectedIndex==1)fields["extraGate_cm3"].Text="0";
        fields["extraGate_cm3"].Enabled=fields["sigma_um"].Enabled=fields["peak_cm3"].Enabled=mode.SelectedIndex==0;
        status.ForeColor=Rust;status.Text="Задание изменено. Для обновления графиков и таблицы запустите расчёт.";
    }
    Options ValidateInput(Options source){
        if(source==null||source.Keys.Any(k=>!fields.ContainsKey(k)&&k!="mode"&&k!="side"))
            throw new InvalidDataException("Проверьте имена полей в JSON для IGBT.");
        var p=new Options(example);foreach(var item in source)p[item.Key]=item.Value;
        if(!new[]{"gaussian","laser"}.Contains(p["mode"] as string)||!new[]{"front","back"}.Contains(p["side"] as string))
            throw new InvalidDataException("Режим или сторона ввода излучения не поддерживается.");
        foreach(var pair in limits){
            var value=p[pair.Key];var range=pair.Value;
            if(!(value is int||value is long||value is double||value is decimal))
                throw new InvalidDataException("Ожидается число в поле "+pair.Key);
            double x=Value(p,pair.Key);
            bool whole=pair.Key=="quality"||pair.Key=="pulses";
            if(!(x>=range[0]&&x<=range[1])||whole&&x!=Math.Floor(x))
                throw new InvalidDataException(pair.Key+"   ·   "+(whole?"целое число ":"")+Num(range[0])+" … "+Num(range[1]));
        }
        if((string)p["mode"]=="laser"&&Value(p,"extraGate_cm3")!=0)
            throw new InvalidDataException("Дополнительный слой доступен только для гауссова профиля.");
        return p;
    }
    // Keep every significant digit when shortening concentrations for the editor.
    static string Editable(double value){
        string text=value.ToString("R",CultureInfo.CurrentCulture);
        if(value>=1e6&&text.IndexOf('E')<0){
            string shorter=value.ToString("0.###############E+0",CultureInfo.CurrentCulture);
            if(Double.Parse(shorter,CultureInfo.CurrentCulture)==value)return shorter;
        }
        return text;
    }
    void Apply(Options source){
        var p=ValidateInput(source);
        loading=true;
        foreach(var field in fields)field.Value.Text=Editable(Value(p,field.Key));
        mode.SelectedIndex=(string)p["mode"]=="gaussian"?0:1;side.SelectedIndex=(string)p["side"]=="front"?0:1;
        loading=false;Changed(null,EventArgs.Empty);
    }
    Options Input(){
        var p=new Options{{"mode",mode.SelectedIndex==0?"gaussian":"laser"},{"side",side.SelectedIndex==0?"front":"back"}};
        foreach(var item in fields){
            double x;
            if(!Double.TryParse(item.Value.Text.Replace(',','.'),NumberStyles.Float,Inv,out x))
                throw new InvalidDataException("Проверьте число в поле «"+item.Value.AccessibleName+"».");
            p.Add(item.Key,x);
        }
        return ValidateInput(p);
    }
    Options ReadExample(int index){
        using(var reader=new StreamReader(Assembly.GetExecutingAssembly().GetManifestResourceStream(Modes[index]+"40json"),Utf8))
            return json.Deserialize<Options>(reader.ReadToEnd());
    }
    void Preset(int index){
        Apply(index==0?example:ReadExample(index));tabs.SelectedIndex=index==2?1:0;
        if(index==0){Display(null,Input());view.SelectedIndex=0;}
    }
    static List<Row> Table(string dir,string key){
        if(dir==null)return Model.Read("igbt40-"+key);
        string path=Path.Combine(dir,key+".csv");
        if(new FileInfo(path).Length>20000000)throw new InvalidDataException("Слишком большая таблица "+key);
        var rows=new List<Row>();
        using(var reader=new StreamReader(path,Utf8)){
            string header=reader.ReadLine();
            if(String.IsNullOrEmpty(header))throw new InvalidDataException("Пустая таблица "+key);
            string[] names=header.Split(',');
            while(!reader.EndOfStream){
                string text=reader.ReadLine();
                if(String.IsNullOrWhiteSpace(text))continue;
                var cells=text.Split(',');
                if(cells.Length!=names.Length||rows.Count>=50000)throw new InvalidDataException("Неверный формат "+key);
                var row=new Row();
                for(int i=0;i<names.Length;i++)row.Add(names[i],cells[i].Trim('"'));
                rows.Add(row);
            }
        }
        return rows;
    }
    static Dictionary<string,List<Row>> ReadResults(string dir){
        var result=new Dictionary<string,List<Row>>();
        string[] columns={
            "Vce_V Q_uCcm2 t10_ns muChannel muBaseN muBaseP muFixedN muFixedP muN muP threshold_V channel_V base_V",
            "x_um Nt_cm3 referenceN damageN combinedN referenceP damageP combinedP referenceHoles damageHoles combinedHoles",
            "x_nm Nt_cm3 reference damage combined",
            "J_Acm2 reference_V damage_V combined_V",
            "time_ns reference damage combined",
            "Vce_V Q_uCcm2 muChannel muBaseN muBaseP muFixedN muFixedP"
        };
        for(int i=0;i<Files.Length;i++){
            string key=Files[i];var data=Table(dir,key);
            if(data.Count<2)throw new InvalidDataException("Мало точек в "+key);
            string[] required=columns[i].Split(' ');
            double previous=Double.NegativeInfinity;
            foreach(var r in data){
                foreach(string field in required){
                    double n;string raw;
                    if(!r.TryGetValue(field,out raw)||!Double.TryParse(raw,NumberStyles.Float,Inv,out n)||
                       !(Math.Abs(n)<1e40))throw new InvalidDataException("Проверьте "+field+" в "+key+".csv");
                }
                if(i==0||key=="mechanisms")continue;
                double axis=N(r,required[0]);
                if(axis<=previous||axis<0)throw new InvalidDataException("Проверьте порядок узлов в "+key+".csv");
                previous=axis;
                if(r.ContainsKey("Nt_cm3")&&N(r,"Nt_cm3")<0)throw new InvalidDataException("Отрицательная концентрация дефектов.");
            }
            if(i==0){
                if(data.Count!=3||!States.All(s=>data.Count(r=>r["state"]==s)==1))
                    throw new InvalidDataException("Проверьте три состояния IGBT в metrics.csv");
                data=States.Select(s=>data.Single(r=>r["state"]==s)).ToList();
            }
            if(key=="mechanisms"){
                if(!States.All(s=>data.Count(r=>r["state"]==s)==1)||Effects.Any(s=>data.Count(r=>r["state"]==s)>1))
                    throw new InvalidDataException("Неверный набор механизмов IGBT.");
            }
            result.Add(key,data);
        }
        return result;
    }
    string inverseText;
    void Display(string dir,Options p){
        var data=ReadResults(dir);
        bool laser=(string)p["mode"]=="laser",strong=false,high=false;
        inverseText="В этом примере заданного резерва в канале недостаточно для возврата к исходному Uкэ.";
        if(dir!=null){
            var summary=json.Deserialize<Options>(File.ReadAllText(Path.Combine(dir,"summary.json")));
            var flags=((System.Collections.IEnumerable)summary["flags"]).Cast<string>();
            strong=flags.Contains("STRONG_EXCITATION");
            high=flags.Contains("HIGH_FIELD");
            var inv=(Options)summary["channelBreakEven"];
            inverseText=inv["minimumRecovery"]==null?"Заданного резерва в канале недостаточно для возврата к исходному Uкэ.":
                "Для Uкэ не выше исходного   ·   μ канала ≥ "+Num(Convert.ToDouble(inv["minimumMu"],Inv))+
                "   ·   доля восстановления ≥ "+Num(Convert.ToDouble(inv["minimumRecovery"],Inv));
        }
        results=data;shown=p;last=dir;folder.Enabled=dir!=null;
        for(int i=0;i<3;i++){
            Row r=data["metrics"][i];
            cells[i,0].Text=Num(N(r,"Vce_V"));cells[i,1].Text=Num(N(r,"Q_uCcm2"));
            cells[i,2].Text=Num(N(r,"t10_ns"));cells[i,3].Text=Num(N(r,"muChannel"));
            cells[i,4].Text=Num(N(r,"muBaseN"))+"  /  "+Num(N(r,"muBaseP"));
            help.SetToolTip(cells[i,0],"Канал "+Num(N(r,"channel_V"))+" В, база "+Num(N(r,"base_V"))+" В");
            help.SetToolTip(cells[i,3],"Пороговое напряжение "+Num(N(r,"threshold_V"))+" В");
            help.SetToolTip(cells[i,4],"Средние по заряду. В пике Nₜ базы   "+Num(N(r,"muN"))+" / "+Num(N(r,"muP"))+" см²/(В·с)");
        }
        caption.Text=(laser?"Лазер":Value(p,"extraGate_cm3")>0?"Два слоя":"Слой")+"   ·   "+Num(Value(p,"current_Acm2"))+" А/см²   ·   Uзэ "+Num(Value(p,"gate_V"))+" В";
        warning.Text="Рост μ — условная гипотеза. В таблице μ базы усреднены по заряду. Единицы μ — см²/(В·с)."+
            Environment.NewLine+(high?"Высокое поле. ":"")+(strong?"Сильное возбуждение. ":"")+
            (laser?"Доза не калибрована. Nₜ усреднена по площади. ":"")+"После импульса, без расчёта пробоя.";
        status.ForeColor=Slate;
        status.Text=(dir==null?"Встроенный пример. ":"Расчёт завершён. ")+
            (laser?"Фокус":"Центр слоя")+" на глубине "+Num(Value(p,"center_um"))+" мкм от эмиттера. Уровень сетки "+Num(Value(p,"quality"))+".";
        if(dir!=null)view.SelectedIndex=Value(p,"center_um")<1?2:0;
        Redraw();
    }
    // Locate the actual deposited layer on each mesh. In laser mode the peak
    // need not be at the prescribed optical focus. Never zoom on a flat trace.
    static List<Row> NearPeak(List<Row> rows,string axis,Row peak){
        double x=N(peak,axis),threshold=N(peak,"Nt_cm3")*Math.Exp(-.5);
        double radius=4*rows.Where(r=>N(r,"Nt_cm3")>=threshold).Max(r=>Math.Abs(N(r,axis)-x));
        radius=Math.Max(radius,axis=="x_nm"?15:1);
        var local=rows.Where(r=>Math.Abs(N(r,axis)-x)<=radius).ToList();
        return local.Count>=4?local:rows;
    }
    // Each counterfactual is compared to the same pristine state. These
    // changes are non-additive, so they get separate bars sharing one zero.
    List<Row> Mechanisms(){
        var baseline=results["metrics"][0];var rows=new List<Row>();
        foreach(var state in Effects){
            var r=results["mechanisms"].SingleOrDefault(item=>item["state"]==state);
            // An inaccessible operating point must stay blank in CSV as well.
            var d=new Row{{"state",state},{"available",r==null?"0":"1"}};
            d["deltaV_mV"]=r==null?"":((N(r,"Vce_V")-N(baseline,"Vce_V"))*1000).ToString("R",Inv);
            foreach(var k in new[]{"Q_uCcm2","muChannel","muFixedN","muFixedP"}){
                d[k+"_pct"]=r==null?"":((N(r,k)/N(baseline,k)-1)*100).ToString("R",Inv);
            }
            rows.Add(d);
        }
        return rows;
    }
    void Cell(Graphics g,string value,int x,int y,int width,Color color,bool right=false){
        TextRenderer.DrawText(g,value,regular,new Rectangle(x,y,width,26),color,
            TextFormatFlags.VerticalCenter|TextFormatFlags.NoPadding|TextFormatFlags.EndEllipsis|
            (right?TextFormatFlags.Right:TextFormatFlags.Left));
    }
    static string Signed(double x){return Math.Abs(x)<.0005?"0":x.ToString("+0.###;-0.###;0",CultureInfo.CurrentCulture);}
    void DrawEffects(object sender,PaintEventArgs e){
        var rows=graph.Data;
        if(rows==null||view.SelectedIndex!=EffectView)return;
        string[] labels={"Только захват","Только рассеяние","Только заряд","Все дефекты",
            "Восстановление в базе","Восстановление в канале","В обеих областях"};
        string[] titles={"ΔQ, %","Δμ кан., %","Δμₙ, %","Δμₚ, %"};
        string[] columns={"Q_uCcm2_pct","muChannel_pct","muFixedN_pct","muFixedP_pct"};
        int right=effects.Width-14,start=199,end=right-325;
        int step=(effects.Height-72)/rows.Count;
        var g=e.Graphics;
        Cell(g,"Вариант расчёта",15,7,180,Slate);
        Cell(g,"ΔUкэ, мВ",start,7,end-start,Slate);
        for(int j=0;j<4;j++)Cell(g,titles[j],end+81*j,7,81,Slate,true);
        double maximum=Math.Max(.001,rows.Where(r=>r["available"]=="1").Max(r=>Math.Abs(N(r,"deltaV_mV"))));
        float radius=(end-start-95)/2f,zero=start+radius;
        using(var line=new Pen(MosPlot.Rule)){
            for(int i=0;i<rows.Count;i++){
                int y=38+i*step;
                Row r=rows[i];
                g.DrawLine(line,15,y,right,y);
                int top=y+(step-26)/2;
                Cell(g,labels[i],15,top,181,Ink);
                if(r["available"]=="0"){
                    Cell(g,"Заданный ток недостижим для канала",start,top,right-start,Rust);
                    continue;
                }
                g.DrawLine(line,zero,y,zero,y+step);
                double v=N(r,"deltaV_mV");
                float len=(float)(radius*v/maximum);
                Color color=v>0?Rust:Teal;
                using(var brush=new SolidBrush(color))g.FillRectangle(brush,Math.Min(zero,zero+len),top+7,Math.Abs(len),12);
                Cell(g,Signed(v),end-95,top,90,Ink,true);
                for(int j=0;j<4;j++)Cell(g,Signed(N(r,columns[j])),end+81*j,top,81,Ink,true);
            }
        }
        Cell(g,"Здесь μ базы взвешены по исходному заряду. Эффекты по строкам не суммируются.",15,effects.Height-33,right-15,Slate);
    }
    void Redraw(){
        if(results==null)return;
        int k=view.SelectedIndex;
        graph.Visible=k!=EffectView;effects.Visible=k==EffectView;
        if(k==EffectView){
            zoom.Visible=false;graph.Data=Mechanisms();effects.Invalidate();
            detail.Text=inverseText;
            return;
        }
        bool channel=k==2||k==4,profile=k<6,defects=k==3||k==4;
        string key=profile?(channel?"channel":"depth"):k==7?"tail":"iv";
        var rows=results[key];
        string axis=profile?(channel?"x_nm":"x_um"):k==7?"time_ns":"J_Acm2";
        string unit=channel?"нм":"мкм";
        graph.Axis=axis;graph.Time=false;graph.MarkedX=null;graph.Mult=1;
        graph.XName=profile?"Глубина от эмиттера, "+unit:k==7?"Время после выключения, нс":"Плотность тока коллектора, А/см²";
        graph.Units=defects||k==5?"см⁻³":k==6?"В":k==7?"%":k==8?"мВ":"см²/(В·с)";
        string suffix=k==0?"N":k==1?"P":k==5?"Holes":k==6||k==8?"_V":"";
        graph.Keys=defects?new[]{"Nt_cm3"}:States.Select(s=>s+suffix).ToArray();
        graph.Names=defects?new[]{"Дефекты Nₜ"}:Names;
        var baseline=results["metrics"][0];var combined=results["metrics"][2];
        zoom.Visible=profile;
        if(profile){
            var peak=rows.OrderByDescending(r=>N(r,"Nt_cm3")).First();
            double density=N(peak,"Nt_cm3");
            zoom.Enabled=density>0&&rows.Any(r=>N(r,"Nt_cm3")<density);
            if(zoom.Enabled){
                graph.MarkedX=N(peak,axis);
                if(zoom.Checked)rows=NearPeak(rows,axis,peak);
            }
            graph.Message=zoom.Enabled?"Пунктир отмечает максимум Nₜ. Наведите указатель на кривую для чтения значений.":"Наведите указатель на кривую для чтения значений.";
            detail.Text=(channel?"Канал":"База")+"   ·   Nₜ max "+Num(density)+" см⁻³"+
                (zoom.Enabled?" на глубине "+Num(N(peak,axis))+" "+unit:"");
            if(k<3){
                double first=N(peak,graph.Keys[0]),after=N(peak,graph.Keys[2]);
                detail.Text+="   ·   μ в этой точке "+Num(first)+" → "+Num(after);
            }
        }else if(k==7){
            graph.Mult=100;
            graph.Message="Q(t) / Q(0) для каждого состояния. Время t₁₀ соответствует остаточному заряду 10 %.";
            detail.Text="Спад до 10 %   ·   "+Num(N(baseline,"t10_ns"))+" → "+Num(N(combined,"t10_ns"))+" нс";
        }else{
            if(k==8){
                var delta=new List<Row>();
                foreach(var r in rows){
                    var d=new Row{{axis,r[axis]}};
                    foreach(var state in States)d[state+"_mV"]=((N(r,state+"_V")-N(r,"reference_V"))*1000).ToString("R",Inv);
                    delta.Add(d);
                }
                graph.Keys=States.Select(s=>s+"_mV").ToArray();rows=delta;
            }
            double j=Value(shown,"current_Acm2");
            if(j>=N(rows.First(),axis)&&j<=N(rows.Last(),axis))graph.MarkedX=j;
            graph.Message=k==6?"Напряжение коллектор–эмиттер при заданном токе. Пунктир отмечает рабочую точку.":"Сдвиг Uкэ относительно исходного состояния при том же токе.";
            detail.Text="В рабочей точке   ·   ΔUкэ "+Num(1000*(N(combined,"Vce_V")-N(baseline,"Vce_V")))+" мВ   ·   порог "+
                Num(N(baseline,"threshold_V"))+" → "+Num(N(combined,"threshold_V"))+" В";
        }
        graph.Data=rows;graph.Invalidate();
    }
    void Notify(Exception errorMessage){
        MessageBox.Show(this,errorMessage.Message,"IGBT",MessageBoxButtons.OK,MessageBoxIcon.Warning);
    }
    Options ReadInput(string file){
        if(new FileInfo(file).Length>65536)throw new InvalidDataException("Слишком большой файл параметров.");
        return json.Deserialize<Options>(File.ReadAllText(file,Utf8));
    }
    void Open(object sender,EventArgs e){
        try{
            using(var dialog=new OpenFileDialog{Filter="Параметры IGBT|*.json",CheckFileExists=true}){
                if(dialog.ShowDialog(this)!=DialogResult.OK)return;
                Apply(ReadInput(dialog.FileName));tabs.SelectedIndex=0;
            }
        }catch(Exception err){Notify(err);}
    }
    void Write(string file,string filter,Func<string> text){
        try{
            string value=text();
            using(var dialog=new SaveFileDialog{FileName=file,Filter=filter,OverwritePrompt=true}){
                if(dialog.ShowDialog(this)==DialogResult.OK)File.WriteAllText(dialog.FileName,value,Utf8);
            }
        }catch(Exception err){Notify(err);}
    }
    void Save(object sender,EventArgs e){
        Write("igbt.json","Параметры IGBT|*.json",delegate{return json.Serialize(Input());});
    }
    void Export(object sender,EventArgs e){
        string id=view.SelectedIndex==EffectView?"mechanisms":graph.Axis;
        Write("igbt-"+id+".csv","Данные графика|*.csv",delegate{return MosLab.Csv(graph.Data);});
    }
    void Folder(object sender,EventArgs e){
        try{
            if(!Directory.Exists(last))throw new DirectoryNotFoundException("Папка расчёта не найдена.");
            Process.Start(new ProcessStartInfo(last){UseShellExecute=true});
        }catch(Exception err){Notify(err);}
    }
    static string Solver {get{return Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"MOS-Solve.cjs");}}
    void Busy(bool busy){
        open.Enabled=save.Enabled=tabs.Enabled=!busy;
        foreach(var b in editor.Controls.OfType<Button>())if(b!=run)b.Enabled=!busy;
        run.Text=busy?"Остановить":"Рассчитать на CPU";
        if(busy){
            status.ForeColor=Teal;status.Text="Выполняется расчёт на CPU. Показаны результаты предыдущего задания.";
            timer.Start();
        }else timer.Stop();
    }
    void Start(string work){
        pending=Input();
        string exe=MosLab.Node();
        if(!File.Exists(Solver))throw new FileNotFoundException("Положите MOS-Solve.cjs рядом с программой.");
        string config=Path.Combine(work,"input.json");
        output=Path.Combine(work,"output");
        Directory.CreateDirectory(work);
        File.WriteAllText(config,json.Serialize(pending),Utf8);
        var setup=new ProcessStartInfo(exe,"\""+Solver+"\" igbt \""+config+"\" \""+output+"\""){
            UseShellExecute=false,CreateNoWindow=true,WorkingDirectory=work,
            RedirectStandardOutput=true,RedirectStandardError=true,StandardErrorEncoding=Utf8};
        error="Расчёт IGBT прерван.";
        job=Process.Start(setup);
        job.OutputDataReceived+=delegate{};
        job.ErrorDataReceived+=delegate(object src,DataReceivedEventArgs v){if(v.Data!=null)error=v.Data;};
        job.BeginOutputReadLine();job.BeginErrorReadLine();
        Busy(true);
    }
    void Calculate(object sender,EventArgs e){
        if(job!=null){
            Stop();status.ForeColor=Rust;status.Text="Расчёт остановлен. Сохранены предыдущие графики.";return;
        }
        try{Start(MosLab.NewFolder());}
        catch(Exception ex){if(job!=null)Stop();Notify(ex);}
    }
    void Stop(){
        Busy(false);
        if(job==null)return;
        try{if(!job.HasExited)job.Kill();}
        catch(InvalidOperationException){}
        finally{job.Dispose();job=null;}
    }
    void Finish(){
        job.WaitForExit();int code=job.ExitCode;
        job.Dispose();job=null;Busy(false);
        if(code!=0)throw new InvalidDataException(error);
        Display(output,pending);
    }
    void Watch(object sender,EventArgs e){
        try{if(job!=null&&job.HasExited)Finish();}
        catch(Exception err){
            Stop();status.ForeColor=Rust;status.Text="Ошибка расчёта. Показаны предыдущие результаты.";Notify(err);
        }
    }
    protected override void Dispose(bool disposing){
        if(disposing){
            if(job!=null)Stop();
            timer.Dispose();help.Dispose();regular.Dispose();small.Dispose();bold.Dispose();title.Dispose();
        }
        base.Dispose(disposing);
    }
    void VerifyChart(string path,string name,int index){
        view.SelectedIndex=index;Application.DoEvents();Refresh();
        string prefix=Path.Combine(path,"igbt-"+name);
        File.WriteAllText(prefix+".csv",MosLab.Csv(graph.Data),Utf8);
        using(var screenshot=new Bitmap(Width,Height)){
            DrawToBitmap(screenshot,new Rectangle(0,0,Width,Height));screenshot.Save(prefix+".png",ImageFormat.Png);
        }
    }
    void CheckLive(string path,string name,int preset){
        Preset(preset);
        string work=Path.Combine(path,"igbt-"+name+"-run");
        if(Directory.Exists(work))work+="-"+Guid.NewGuid().ToString("N");
        Start(work);timer.Stop();
        if(!job.WaitForExit(90000))throw new TimeoutException("Таймаут проверки IGBT");
        Finish();
        if(last!=Path.Combine(work,"output")||!run.Enabled||!tabs.Enabled||!folder.Enabled)
            throw new InvalidDataException("Неверное состояние интерфейса после расчёта IGBT.");
        if(preset==1){
            if(view.SelectedIndex!=2||Value(shown,"center_um")!=.018||!graph.MarkedX.HasValue||
                Math.Abs(graph.MarkedX.Value-18)>5)throw new InvalidDataException("Пик дефектов в канале");
            VerifyChart(path,"channel",2);VerifyChart(path,"channel-profile",4);
        }else if(preset==2){
            if((string)shown["mode"]!="laser"||!warning.Text.Contains("калибрована"))
                throw new InvalidDataException("Предупреждение о лазерной дозе");
            VerifyChart(path,"laser",3);
        }else{
            if(Value(shown,"extraGate_cm3")<=0||N(results["metrics"][2],"muChannel")<=N(results["metrics"][0],"muChannel"))
                throw new InvalidDataException("Дополнительный слой в канале");
            VerifyChart(path,"joint",EffectView);
        }
    }
    public void Verify(string path){
        path=Path.GetFullPath(path);Directory.CreateDirectory(path);
        ShowInTaskbar=false;StartPosition=FormStartPosition.Manual;Location=new Point(-8100,-8100);
        Show();Application.DoEvents();
        string file=Path.Combine(path,"igbt-input.json");
        File.WriteAllText(file,json.Serialize(Input()),Utf8);
        var original=graph.Data;
        Preset(1);
        if(!Object.ReferenceEquals(original,graph.Data)||Value(Input(),"center_um")!=.018)
            throw new InvalidDataException("Редактирование изменило результаты");
        var invalid=ReadInput(file);invalid["recovery"]=1.01;
        try{Apply(invalid);throw new InvalidOperationException("Не проверен диапазон recovery");}
        catch(InvalidDataException){}
        if(Value(Input(),"center_um")!=.018)throw new InvalidDataException("Неполная загрузка параметров");
        Apply(ReadInput(file));
        if(json.Serialize(Input())!=File.ReadAllText(file,Utf8))throw new InvalidDataException("Повторное чтение JSON");
        fields["capture_cm2"].Text="1,23456789012345e-17";
        Apply(json.Deserialize<Options>(json.Serialize(Input())));
        if(Value(Input(),"capture_cm2")!=1.23456789012345e-17)throw new InvalidDataException("Точность параметров");
        Preset(3);mode.SelectedIndex=1;
        if(fields["extraGate_cm3"].Enabled||Value(Input(),"extraGate_cm3")!=0)
            throw new InvalidDataException("Дополнительный слой в режиме лазерной дозы");
        Preset(0);
        var all=results["mechanisms"];
        results["mechanisms"]=all.Where(r=>r["state"]!="chargeOnly").ToList();
        var absent=Mechanisms().Single(r=>r["state"]=="chargeOnly");
        if(absent["available"]!="0"||absent["deltaV_mV"]!="")throw new InvalidDataException("Потерян признак недостижимого тока");
        results["mechanisms"]=all;
        VerifyChart(path,"base",0);VerifyChart(path,"holes-mobility",1);
        zoom.Checked=false;VerifyChart(path,"profile",3);VerifyChart(path,"holes",5);
        tabs.SelectedIndex=3;VerifyChart(path,"iv",6);VerifyChart(path,"tail",7);VerifyChart(path,"shift",8);
        zoom.Checked=true;
        if(File.Exists(Solver)){
            CheckLive(path,"channel",1);
            CheckLive(path,"laser",2);
            CheckLive(path,"joint",3);
        }
        Close();
    }
}
}
