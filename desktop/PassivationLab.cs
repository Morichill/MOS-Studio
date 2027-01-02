// WinForms only. The passivate command owns the physics. A chart, its
// readout and its CSV consume exactly the same samples in display units.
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
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;
using Data=MosStudio.AnnealChart.Data;
using Line=MosStudio.AnnealChart.Line;

namespace MosStudio {
sealed class AnnealChart : Control {
    public sealed class Line {
        public readonly string Key,Name;
        public readonly Color Color;
        public readonly double[] Values;
        public readonly DashStyle Style;
        public Line(string key,string name,Color color,double[] values,DashStyle style=DashStyle.Solid){
            Key=key;Name=name;Color=color;Values=values;Style=style;
        }
    }
    public sealed class Data {
        public readonly string Axis,XTitle,YTitle;
        public readonly double[] X;
        public readonly Line[] Lines;
        public double? Marker {get;set;}
        public double MarkerRadius {get;set;}
        public string Note {get;set;}
        public Data(string axis,string xTitle,string yTitle,double[] x,params Line[] lines){
            Axis=axis;XTitle=xTitle;YTitle=yTitle;X=x;Lines=lines;
            if(x.Length<2||lines.Length==0||lines.Any(s=>s.Values.Length!=x.Length))
                throw new InvalidDataException("Проверьте размер таблицы "+axis);
            for(int i=0;i<x.Length;i++){
                if(!(Math.Abs(x[i])<1e50)||i>0&&x[i]<=x[i-1])
                    throw new InvalidDataException("Неверная сетка "+axis);
                foreach(var s in lines)if(!(Math.Abs(s.Values[i])<1e50))
                    throw new InvalidDataException("Неверное число в "+s.Key);
            }
        }
        public string Csv(){
            var text=new StringBuilder(Axis);
            foreach(var s in Lines)text.Append(",").Append(s.Key);
            text.AppendLine();
            for(int i=0;i<X.Length;i++){
                text.Append(X[i].ToString("R",CultureInfo.InvariantCulture));
                foreach(var s in Lines)text.Append(",").Append(s.Values[i].ToString("R",CultureInfo.InvariantCulture));
                text.AppendLine();
            }
            return text.ToString();
        }
        public Data Window(double center,double radius){
            int first=Array.FindIndex(X,x=>x>=center-radius),last=Array.FindLastIndex(X,x=>x<=center+radius);
            if(first<0||last-first<2||(first==0&&last==X.Length-1))return this;
            int n=last-first+1;
            var curves=Lines.Select(s=>new Line(s.Key,s.Name,s.Color,s.Values.Skip(first).Take(n).ToArray(),s.Style));
            return new Data(Axis,XTitle,YTitle,X.Skip(first).Take(n).ToArray(),curves.ToArray()){
                Marker=Marker,MarkerRadius=MarkerRadius,Note=Note};
        }
    }
    readonly Font tick=new Font("Segoe UI",9),keyFont=new Font("Segoe UI Semibold",9.5f);
    Data data;
    Rectangle plot;
    int cursor=-1;
    double ymin,ymax;
    public Data Current {get{return data;}}
    bool Discrete {get{return data.Axis=="pulse"&&data.X.Length<=8;}}
    public AnnealChart(){
        AccessibleName="График расчёта. Стрелки вправо и влево выбирают узел.";
        DoubleBuffered=true;ResizeRedraw=true;BackColor=Color.White;TabStop=true;
    }
    public void ShowData(Data next){
        data=next;cursor=-1;
        if(data!=null){
            double lo=data.Lines.Min(l=>l.Values.Min()),hi=data.Lines.Max(l=>l.Values.Max());
            // Avoid amplifying machine roundoff on an unchanged trace.
            double range=hi-lo,largest=Math.Max(Math.Abs(lo),Math.Abs(hi));
            double pad=range<=largest*1e-12?(largest==0?1:largest*.05):range*.055;
            ymin=lo>=0?Math.Max(0,lo-pad):lo-pad;
            ymax=hi+pad;
            if(Discrete){ymin=0;ymax=hi>0?hi*1.22:1;}
            if(ymax-ymin<1e-270){ymin=Math.Min(0,lo);ymax=ymin+1e-270;}
        }
        Invalidate();
    }
    protected override void Dispose(bool disposing){
        if(disposing){tick.Dispose();keyFont.Dispose();}
        base.Dispose(disposing);
    }
    static double TickStep(double span,int target){
        double step=span/target,p=Math.Pow(10,Math.Floor(Math.Log10(step))),ratio=step/p;
        return p*(ratio<1.6?1:ratio<2.3?2:ratio<3.8?2.5:ratio<7.5?5:10);
    }
    static IEnumerable<double> Ticks(double from,double to,int n){
        double step=TickStep(to-from,n),first=Math.Ceiling(from/step-1e-12);
        for(int i=0;i<2*n+2;i++){
            double x=(first+i)*step;
            if(x>to+step*1e-10)yield break;
            yield return x;
        }
    }
    static string Number(double x){
        return x.ToString(Math.Abs(x)>=1e5||x!=0&&Math.Abs(x)<.001?"0.####E+0":"0.#######",CultureInfo.CurrentCulture);
    }
    float PixelX(double x){
        double extra=Discrete?.5:0;
        return (float)(plot.Left+plot.Width*(x-data.X[0]+extra)/(data.X.Last()-data.X[0]+2*extra));
    }
    float PixelY(double y){return (float)(plot.Bottom-plot.Height*(y-ymin)/(ymax-ymin));}
    void TextAt(Graphics g,string value,int x,int y,int width,Color color,TextFormatFlags alignment,bool strong=false){
        TextRenderer.DrawText(g,value,strong?keyFont:tick,new Rectangle(x,y,width,22),color,
            alignment|TextFormatFlags.NoPrefix|TextFormatFlags.VerticalCenter|TextFormatFlags.NoPadding|
            TextFormatFlags.EndEllipsis|TextFormatFlags.SingleLine);
    }
    protected override void OnPaint(PaintEventArgs e){
        base.OnPaint(e);
        if(data==null||Width<360||Height<180)return;
        var g=e.Graphics;
        plot=new Rectangle(89,52,Width-131,Height-128);
        if(data.Marker.HasValue&&data.MarkerRadius>0){
            float left=Math.Max(plot.Left,PixelX(data.Marker.Value-data.MarkerRadius));
            float right=Math.Min(plot.Right,PixelX(data.Marker.Value+data.MarkerRadius));
            if(right>left)using(var band=new SolidBrush(Color.FromArgb(25,MosPlot.Teal)))
                g.FillRectangle(band,left,plot.Top,right-left,plot.Height);
        }
        using(var line=new Pen(MosPlot.Rule)){
            foreach(var t in Ticks(ymin,ymax,Math.Max(3,plot.Height/45))){
                float y=PixelY(t);
                g.DrawLine(line,plot.Left,y,plot.Right,y);
                TextAt(g,Number(t),1,(int)y-11,plot.Left-10,MosPlot.Slate,TextFormatFlags.Right);
            }
            var ticks=Ticks(data.X[0],data.X.Last(),Math.Max(3,plot.Width/102));
            if(data.Axis=="refinement")ticks=data.X;
            if(data.Axis=="pulse")ticks=Discrete?data.X:ticks.Where(t=>Math.Abs(t-Math.Round(t))<1e-10);
            foreach(var t in ticks){
                float x=PixelX(t);
                g.DrawLine(line,x,plot.Top,x,plot.Bottom);
                TextAt(g,Number(t),(int)x-44,plot.Bottom+1,88,MosPlot.Slate,TextFormatFlags.HorizontalCenter);
            }
        }
        if(ymin<0&&ymax>0)
            using(var zero=new Pen(Color.FromArgb(150,171,180)))g.DrawLine(zero,plot.Left,PixelY(0),plot.Right,PixelY(0));
        if(data.Marker.HasValue&&data.Marker.Value>=data.X[0]&&data.Marker.Value<=data.X.Last()){
            float x=PixelX(data.Marker.Value);
            using(var mark=new Pen(MosPlot.Slate,1.3f){DashStyle=DashStyle.Dash})g.DrawLine(mark,x,plot.Top,x,plot.Bottom);
        }
        g.SmoothingMode=SmoothingMode.AntiAlias;
        TextAt(g,data.YTitle,9,10,plot.Left-17,MosPlot.Slate,TextFormatFlags.Right,true);
        int spacing=Math.Min(215,plot.Width/data.Lines.Length);
        // Paint dashed controls above the result so coincident curves remain identifiable.
        for(int i=data.Lines.Length-1;i>=0;i--){
            var series=data.Lines[i];
            int x=plot.Left+i*spacing;
            var pts=new PointF[data.X.Length];
            for(int j=0;j<pts.Length;j++)pts[j]=new PointF(PixelX(data.X[j]),PixelY(series.Values[j]));
            using(var pen=new Pen(series.Color,series.Style==DashStyle.Solid?2.5f:2f)){
                pen.DashStyle=series.Style;pen.LineJoin=LineJoin.Round;
                g.DrawLine(pen,x,21,x+24,21);
                if(Discrete){
                    // A single pulse has exactly two measured states and no
                    // physical intermediate samples at fractional pulse counts.
                    int slot=Math.Min(109,plot.Width*3/(4*pts.Length*data.Lines.Length));
                    using(var bar=new SolidBrush(series.Color))for(int j=0;j<pts.Length;j++){
                        float at=pts[j].X+slot*(i-(data.Lines.Length-1)/2f);
                        float y=pts[j].Y;
                        if(y<plot.Bottom)g.FillRectangle(bar,at-slot*.42f,y,slot*.84f,plot.Bottom-y);
                        if(slot>=85)TextAt(g,Number(series.Values[j]),(int)at-slot/2,(int)y-24,slot,
                            series.Color,TextFormatFlags.HorizontalCenter,true);
                    }
                }else{
                    g.DrawLines(pen,pts);
                    if(pts.Length<=48)foreach(var p in pts)g.DrawEllipse(pen,p.X-1.6f,p.Y-1.6f,3.2f,3.2f);
                }
            }
            TextAt(g,series.Name,x+30,10,spacing-32,MosPlot.Ink,TextFormatFlags.Left,true);
        }
        TextAt(g,data.XTitle,plot.Left,plot.Bottom+22,plot.Width,MosPlot.Slate,TextFormatFlags.HorizontalCenter);
        string info=data.Note;
        if(cursor>=0){
            float x=PixelX(data.X[cursor]);
            if(!Discrete){
                using(var line=new Pen(MosPlot.Slate){DashStyle=DashStyle.Dot})g.DrawLine(line,x,plot.Top,x,plot.Bottom);
                foreach(var s in data.Lines)using(var dot=new SolidBrush(s.Color))
                    g.FillEllipse(dot,x-3,PixelY(s.Values[cursor])-3,6,6);
            }
            info=Number(data.X[cursor])+"    |    "+String.Join("    ·    ",data.Lines.Select(s=>s.Name+"  "+Number(s.Values[cursor])));
        }
        TextAt(g,info??"",10,Height-27,Width-20,cursor>=0?MosPlot.Teal:MosPlot.Slate,TextFormatFlags.HorizontalCenter,cursor>=0);
    }
    void SelectPoint(int index){
        if(cursor!=index){cursor=index;Invalidate();}
    }
    protected override void OnMouseMove(MouseEventArgs e){
        base.OnMouseMove(e);
        if(data==null||!plot.Contains(e.Location)){SelectPoint(-1);return;}
        if(Discrete){SelectPoint((e.X-plot.Left)*data.X.Length/plot.Width);return;}
        double x=data.X[0]+(data.X.Last()-data.X[0])*(e.X-plot.Left)/plot.Width;
        int k=Array.BinarySearch(data.X,x);
        if(k<0){
            k=Math.Min(~k,data.X.Length-1);
            if(k>0&&x-data.X[k-1]<=data.X[k]-x)k--;
        }
        SelectPoint(k);
    }
    protected override void OnMouseLeave(EventArgs e){base.OnMouseLeave(e);SelectPoint(-1);}
    protected override void OnLostFocus(EventArgs e){base.OnLostFocus(e);SelectPoint(-1);}
    protected override bool IsInputKey(Keys key){
        return key==Keys.Left||key==Keys.Right||key==Keys.Home||key==Keys.End||base.IsInputKey(key);
    }
    protected override void OnKeyDown(KeyEventArgs e){
        base.OnKeyDown(e);
        if(data==null)return;
        switch(e.KeyCode){
            case Keys.Home:SelectPoint(0);break;
            case Keys.End:SelectPoint(data.X.Length-1);break;
            case Keys.Left:SelectPoint(Math.Max(0,cursor-1));break;
            case Keys.Right:SelectPoint(Math.Min(data.X.Length-1,cursor+1));break;
            case Keys.Escape:SelectPoint(-1);break;
            default:return;
        }
        e.Handled=true;
    }
}

sealed class PassivationLab : Form {
    static readonly CultureInfo Inv=CultureInfo.InvariantCulture;
    static readonly Encoding Utf8=new UTF8Encoding(false);
    static readonly Color Ink=MosPlot.Ink,Teal=MosPlot.Teal,Slate=MosPlot.Slate,Rust=MosPlot.Rust,Blue=MosPlot.Blue;
    static readonly string[] Examples={"passivate41","divacancy41","pulse41","infrared41"};
    static readonly string[] States={"clean","before","after"};
    static readonly string[] StateNames={"Без дефектов","До обработки","После обработки"};
    static readonly Color[] Colors={Blue,Rust,Teal};
    enum Plot {
        Conversion,Reaction,Temperature,Heat,Composition,Active,ConvertedDepth,Created,Charged,Lifetime,
        Electrons,Holes,Mobility,FixedCarriers,Plasma,IV,Shift,Tail
    }
    sealed class Diagram {
        public readonly Plot Kind;
        public readonly string Name;
        public Diagram(Plot kind,string name){Kind=kind;Name=name;}
        public string FileName {get{return "anneal-"+Kind.ToString().ToLowerInvariant();}}
    }
    static readonly Diagram[] Charts={
        new Diagram(Plot.Conversion,"Доля превращённых центров"),
        new Diagram(Plot.Reaction,"Кинетика реакции"),
        new Diagram(Plot.Temperature,"Температура во времени"),
        new Diagram(Plot.Heat,"Пик температуры по глубине"),
        new Diagram(Plot.Composition,"Состав слоя по глубине"),
        new Diagram(Plot.Active,"Активные дефекты"),
        new Diagram(Plot.ConvertedDepth,"Доля превращений по глубине"),
        new Diagram(Plot.Created,"Новые центры"),
        new Diagram(Plot.Charged,"Заряженные центры   ·   ΣZ²N"),
        new Diagram(Plot.Lifetime,"Время жизни в базе"),
        new Diagram(Plot.Electrons,"Подвижность электронов"),
        new Diagram(Plot.Holes,"Подвижность дырок"),
        new Diagram(Plot.Mobility,"Δμ при рабочем токе"),
        new Diagram(Plot.FixedCarriers,"Δμ при фиксированных n и p"),
        new Diagram(Plot.Plasma,"Избыток дырок"),
        new Diagram(Plot.IV,"ВАХ   ·   напряжение на приборе"),
        new Diagram(Plot.Shift,"ВАХ   ·   сдвиг напряжения"),
        new Diagram(Plot.Tail,"Спад заряда при выключении")
    };
    Plot SelectedPlot {
        get{return Charts[view.SelectedIndex].Kind;}
        set{view.SelectedIndex=Array.FindIndex(Charts,c=>c.Kind==value);}
    }
    const AnchorStyles TR=AnchorStyles.Top|AnchorStyles.Right,LR=AnchorStyles.Left|AnchorStyles.Right;
    readonly Font heading=new Font("Segoe UI Semibold",16f),big=new Font("Segoe UI Semibold",13f),
        bold=new Font("Segoe UI Semibold",10f),regular=new Font("Segoe UI",10f),small=new Font("Segoe UI",9f);
    readonly ToolTip help=new ToolTip();
    readonly JavaScriptSerializer json=new JavaScriptSerializer{MaxJsonLength=65536,RecursionLimit=6};
    readonly Timer timer=new Timer{Interval=150};
    readonly ComboBox example=new ComboBox(),mode=new ComboBox(),species=new ComboBox(),side=new ComboBox(),view=new ComboBox(),absorption=new ComboBox();
    readonly Button open=new Button(),save=new Button(),folder=new Button(),reset=new Button(),run=new Button();
    readonly ContextMenuStrip importMenu=new ContextMenuStrip();
    readonly TabControl tabs=new TabControl();
    TabPage layerTab,deviceTab,opticsTab,modelTab;
    readonly Panel isothermal=new Panel(),laser=new Panel();
    readonly CheckBox zoom=new CheckBox(),fca=new CheckBox();
    readonly AnnealChart graph=new AnnealChart();
    readonly TextBox explanation=new TextBox();
    readonly Label[] facts=new Label[4];
    readonly Label[,] cells=new Label[3,6];
    readonly Dictionary<string,TextBox> fields=new Dictionary<string,TextBox>();
    readonly Dictionary<string,double[]> limits=new Dictionary<string,double[]>();
    readonly Options defaults;
    Label status,caption,warning,defectNote,mobilityHeading,opticalNote;
    bool loading;
    Options pending;
    Experiment current;
    Process job;
    volatile string message;
    string output;

    internal static string Num(double x){
        if(x==0)return "0";
        return x.ToString(Math.Abs(x)<.001||Math.Abs(x)>=1e5?"0.####E+0":"G6",CultureInfo.CurrentCulture);
    }
    static string Signed(double x){return x>0?"+"+Num(x):Num(x);}
    static double Value(Options p,string key){return Convert.ToDouble(p[key],Inv);}
    static bool IsPulse(Options p){return (string)p["mode"]=="pulse";}
    static bool IsVO(Options p){return (string)p["species"]=="VO";}
    static string Species(Options p){return IsVO(p)?"VO":"V₂";}
    Label TextAt(Control parent,string text,int x,int y,int w,int h,Font font,Color color){
        var l=new Label{Text=text,Font=font,ForeColor=color,TextAlign=ContentAlignment.MiddleLeft,AutoEllipsis=true};
        l.SetBounds(x,y,w,h);parent.Controls.Add(l);return l;
    }
    Button ActionAt(Control parent,Button b,string name,int x,int y,int w,Color color,EventHandler click){
        b.Text=name;b.SetBounds(x,y,w,34);b.Font=bold;b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.BackColor=color;b.ForeColor=Color.White;b.Cursor=Cursors.Hand;b.Click+=click;
        parent.Controls.Add(b);return b;
    }
    void Choice(Control parent,ComboBox combo,int x,int y,int w,params string[] names){
        combo.DropDownStyle=ComboBoxStyle.DropDownList;combo.Font=regular;
        combo.Items.AddRange(names);combo.SelectedIndex=0;combo.SetBounds(x,y,w,30);parent.Controls.Add(combo);
    }
    public PassivationLab(){
        Text="MOS Studio "+Assembly.GetExecutingAssembly().GetName().Version.ToString(2)+"    /    Пассивация дефектов в IGBT";
        AutoScaleMode=AutoScaleMode.None;StartPosition=FormStartPosition.CenterScreen;
        Font=regular;BackColor=MosPlot.Paper;ForeColor=Ink;ClientSize=new Size(1192,712);MinimumSize=Size;
        var top=new Panel{Dock=DockStyle.Top,Height=62,BackColor=Ink};Controls.Add(top);
        TextAt(top,"MOS Studio",20,5,157,50,heading,Color.White);
        TextAt(top,"IGBT    /    ПАССИВАЦИЯ",165,9,182,44,regular,Color.FromArgb(167,217,211));
        ActionAt(top,new Button(),"Сравнить пучки",350,14,159,Teal,delegate{
            using(var comparison=new CompareLab()){comparison.ShowDialog(this);}
        });
        importMenu.Items.Add("Задание JSON…",null,delegate{Open(false);});
        importMenu.Items.Add("Результаты расчёта…",null,delegate{Open(true);});
        ActionAt(top,open,"Открыть   ▾",521,14,147,Slate,delegate{importMenu.Show(open,0,open.Height);}).Anchor=TR;
        ActionAt(top,save,"Сохранить JSON",680,14,161,Slate,Save).Anchor=TR;
        ActionAt(top,new Button(),"CSV графика",853,14,157,Slate,Export).Anchor=TR;
        ActionAt(top,new Button(),"Снимок PNG",1022,14,150,Teal,ImageExport).Anchor=TR;
        Editor();Workspace();
        defaults=ReadExample(0);
        example.SelectedIndexChanged+=delegate{Preset();};
        mode.SelectedIndexChanged+=Changed;species.SelectedIndexChanged+=Changed;side.SelectedIndexChanged+=Changed;
        absorption.SelectedIndexChanged+=Changed;fca.CheckedChanged+=Changed;
        view.SelectedIndexChanged+=delegate{Redraw();};zoom.CheckedChanged+=delegate{Redraw();};
        timer.Tick+=Watch;
        Preset();
    }
    void Editor(){
        var left=new Panel{BackColor=Color.White};left.SetBounds(18,78,364,617);Controls.Add(left);
        left.Anchor=AnchorStyles.Top|AnchorStyles.Left|AnchorStyles.Bottom;
        TextAt(left,"ВСТРОЕННЫЕ ОПЫТЫ",15,5,245,27,bold,Teal);
        Choice(left,example,14,37,248,"VO   ·   отжиг 300 °C","V₂   ·   отжиг 285 °C",
            "808 нм   ·   10 нс","1550 нм   ·   200 фс");
        example.AccessibleName="Встроенный опыт";
        ActionAt(left,reset,"Сброс",270,33,80,Slate,delegate{Preset();});
        help.SetToolTip(reset,"Заново загрузить выбранный пример и его результаты");
        tabs.SetBounds(11,80,342,415);tabs.Font=small;tabs.Padding=new Point(4,4);
        tabs.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;left.Controls.Add(tabs);
        Inputs();
        ActionAt(left,run,"Рассчитать на CPU",14,505,209,Teal,Calculate).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        ActionAt(left,folder,"Результаты",231,505,119,Slate,Folder).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        help.SetToolTip(folder,"Открыть папку последнего расчёта целиком");
        status=TextAt(left,"",15,544,334,69,small,Slate);status.Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
    }
    void Workspace(){
        Choice(this,view,400,81,300,Charts.Select(c=>c.Name).ToArray());view.AccessibleName="График";view.MaxDropDownItems=Charts.Length;
        zoom.Text="Вблизи слоя";zoom.SetBounds(715,79,132,30);zoom.Checked=true;Controls.Add(zoom);
        caption=TextAt(this,"",851,76,323,36,bold,Teal);caption.TextAlign=ContentAlignment.MiddleRight;caption.Anchor=TR;
        var table=new Panel{BackColor=Color.White};table.SetBounds(400,118,774,110);table.Anchor=LR|AnchorStyles.Top;Controls.Add(table);
        TextAt(table,"Состояние",12,3,140,24,small,Slate);
        string[] labels={"Uкэ, В","Q, мкКл/см²","t₁₀, нс","μₙ / μₚ слоя","τ слоя, нс","N акт., см⁻³"};
        int[] starts={155,237,345,430,569,658,768};
        for(int j=0;j<labels.Length;j++){
            int x=starts[j],w=starts[j+1]-x;
            TextAt(table,labels[j],x,3,w,24,small,Slate);
            for(int i=0;i<3;i++)cells[i,j]=TextAt(table,"",x,28+i*26,w,25,bold,Ink);
        }
        for(int i=0;i<3;i++)TextAt(table,StateNames[i],12,28+i*26,141,25,bold,Colors[i]);
        graph.SetBounds(400,238,774,345);graph.Anchor=LR|AnchorStyles.Top|AnchorStyles.Bottom;Controls.Add(graph);
        var strip=new Panel{BackColor=Color.White};strip.SetBounds(400,593,774,61);strip.Anchor=LR|AnchorStyles.Bottom;Controls.Add(strip);
        string[] titles={"Пик в Si / в слое, К","Превращено, %","Δμₙ / Δμₚ в слое, %","ΔUкэ, мВ"};
        int[] x0={12,201,356,622,770};
        for(int i=0;i<4;i++){
            int w=x0[i+1]-x0[i]-4;
            var label=TextAt(strip,titles[i],x0[i],3,w,23,small,Slate);
            if(i==2)mobilityHeading=label;
            facts[i]=TextAt(strip,"",x0[i],24,w,31,big,Teal);
        }
        warning=TextAt(this,"",402,658,770,42,small,Rust);warning.Anchor=LR|AnchorStyles.Bottom;
    }
    TabPage Page(string name){
        var page=new TabPage(name){AutoScroll=true,BackColor=Color.White,Font=regular};tabs.TabPages.Add(page);return page;
    }
    void Field(Control parent,string key,string text,int y,double min,double max){
        var label=TextAt(parent,text,11,y,201,26,regular,Ink);
        var box=new TextBox{Font=regular,AccessibleName=text,TextAlign=HorizontalAlignment.Right};
        box.SetBounds(214,y+1,101,26);parent.Controls.Add(box);box.TextChanged+=Changed;
        string hint=key+"   ·   "+Num(min)+" … "+Num(max);
        help.SetToolTip(box,hint);help.SetToolTip(label,hint);
        fields.Add(key,box);limits.Add(key,new[]{min,max});
    }
    void Inputs(){
        var process=Page("Обработка");
        TextAt(process,"Режим",11,10,90,28,regular,Ink);
        Choice(process,mode,110,11,205,"Изотермический отжиг","Лазерный импульс");mode.AccessibleName="Режим обработки";
        isothermal.SetBounds(0,47,322,325);laser.Bounds=isothermal.Bounds;
        process.Controls.Add(isothermal);process.Controls.Add(laser);
        Field(isothermal,"bath_K","Температура, К",2,300,1600);
        Field(isothermal,"seconds","Длительность, с",37,1e-6,1e6);
        TextAt(isothermal,"КОНТРОЛЬ БЕЗ ЛАЗЕРА",11,98,303,28,bold,Teal);
        TextAt(isothermal,"Температура одинакова по глубине и постоянна в течение выдержки. Этот режим отделяет кинетику превращения центров от оптического нагрева.",11,130,302,103,regular,Slate);
        TextAt(isothermal,"На вкладке «Слой» задайте тип центров, их распределение и концентрацию кислорода.",11,246,302,63,small,Slate);
        TextAt(laser,"Освещение",11,1,118,28,regular,Ink);
        Choice(laser,side,145,3,170,"От эмиттера","От коллектора");side.AccessibleName="Сторона освещения";
        Field(laser,"wavelength_nm","Длина волны, нм",34,400,1600);
        Field(laser,"energy_nJ","Энергия, нДж",66,0,1e5);
        Field(laser,"width_ps","Длительность, пс",98,.2,1e4);
        Field(laser,"waist_um","Радиус пучка, мкм",130,.5,60);
        Field(laser,"focus_um","Фокус от эмиттера, мкм",162,0,351);
        Field(laser,"pulses","Число импульсов",194,1,1e6);
        Field(laser,"radius_um","Радиус области, мкм",226,.5,60);
        TextAt(laser,"Энергия одного импульса задана на входе в Si до отражения. Поглощение и выход новых центров настраиваются на вкладке «Оптика».",11,260,304,64,small,Slate);
        Optics();
        var layer=layerTab=Page("Слой");
        TextAt(layer,"Исходный центр",11,10,144,28,regular,Ink);
        Choice(layer,species,162,11,153,"VO","V₂");species.AccessibleName="Исходный центр";
        Field(layer,"center_um","Центр от эмиттера, мкм",48,1,315);
        Field(layer,"sigma_um","Ширина σ, мкм",83,.05,60);
        Field(layer,"density_cm3","Пик концентрации, см⁻³",118,0,1e16);
        Field(layer,"oxygen_cm3","Кислород, см⁻³",153,1e15,1e18);
        Field(layer,"hydrogen_cm3","Атомарный водород, см⁻³",188,0,1e18);
        defectNote=TextAt(layer,"",11,233,302,128,regular,Slate);
        var transport=deviceTab=Page("Прибор");
        Field(transport,"current_Acm2","Плотность тока, А/см²",12,1,300);
        Field(transport,"gate_V","Напряжение Uзэ, В",47,8,20);
        Field(transport,"tau_ns","Время жизни, нс",82,300,10000);
        Field(transport,"sigmaN_cm2","Захват электронов, см²",117,0,1e-12);
        Field(transport,"sigmaP_cm2","Захват дырок, см²",152,0,1e-12);
        Field(transport,"quality","Уровень сетки (1–3)",187,1,3);
        TextAt(transport,"Сравнение проводится при одном токе и напряжении затвора. Для проверки сходимости повторите расчёт на соседних уровнях сетки.",11,235,303,110,regular,Slate);
        var model=modelTab=Page("Модель");
        explanation.Multiline=true;explanation.ReadOnly=true;explanation.BorderStyle=BorderStyle.None;
        explanation.BackColor=Color.White;explanation.ForeColor=Ink;explanation.Font=regular;
        explanation.ScrollBars=ScrollBars.Vertical;explanation.Dock=DockStyle.Fill;
        explanation.AccessibleName="Условия и ограничения отображаемого расчёта";
        model.AutoScroll=false;model.Padding=new Padding(11,12,9,10);
        model.Controls.Add(explanation);
    }
    void Optics(){
        opticsTab=Page("Оптика");
        TextAt(opticsTab,"Поглощение",11,10,121,28,regular,Ink);
        Choice(opticsTab,absorption,132,11,183,"При 300 К","С нагревом α(T)");
        absorption.AccessibleName="Зависимость поглощения от температуры";
        fca.Text="Поглощение свободными носителями";
        fca.SetBounds(12,48,310,28);opticsTab.Controls.Add(fca);
        Field(opticsTab,"fca_cm2","Сечение FCA, см²",81,0,1e-15);
        Field(opticsTab,"yieldPair","Новых центров на пару",116,0,1);
        TextAt(opticsTab,"Выход новых центров задаётся как гипотеза. При нуле их генерация выключена.",11,151,304,47,small,Slate);
        opticalNote=TextAt(opticsTab,"",11,202,304,97,regular,Slate);
        ActionAt(opticsTab,new Button(),"Пример α(T) и FCA   ·   4000 нДж",11,305,304,Teal,delegate{OpticalExample();});
        TextAt(opticsTab,"После выбора примера запустите расчёт.",11,342,304,29,small,Slate);
    }
    void OpticalExample(){
        example.SelectedIndex=2;
        var input=ReadExample(2);
        input["alphaMode"]="thermal";input["fca_cm2"]=1e-18;input["energy_nJ"]=4000;
        Apply(Normalize(input));tabs.SelectedTab=opticsTab;
        status.ForeColor=Rust;
        status.Text="Выбрано 808 нм, 4000 нДж с α(T) и FCA. Показаны предыдущие результаты. Нажмите «Рассчитать на CPU».";
    }
    internal static StreamReader Resource(string id){
        Stream stream=Assembly.GetExecutingAssembly().GetManifestResourceStream(id);
        if(stream==null)throw new FileNotFoundException("В сборке отсутствует пример "+id);
        return new StreamReader(stream,Utf8);
    }
    Options ReadExample(int i){
        using(var reader=Resource(Examples[i]+"json"))return json.Deserialize<Options>(reader.ReadToEnd());
    }
    Options ReadInput(string file){
        if(new FileInfo(file).Length>65536)throw new InvalidDataException("Слишком большой файл параметров.");
        return Normalize(json.Deserialize<Options>(File.ReadAllText(file,Utf8)));
    }
    Options Normalize(Options source){
        if(source==null)throw new InvalidDataException("Укажите параметры опыта в формате JSON.");
        var p=new Options(defaults);
        foreach(var item in source){
            if(!defaults.ContainsKey(item.Key))throw new InvalidDataException("Неизвестный параметр опыта "+item.Key);
            p[item.Key]=item.Value;
        }
        if(!new[]{"bath","pulse"}.Contains(p["mode"] as string)||!new[]{"VO","V2"}.Contains(p["species"] as string)
            ||!new[]{"front","back"}.Contains(p["side"] as string))
            throw new InvalidDataException("Проверьте тип дефекта, режим и сторону освещения.");
        if(!new[]{"cold","thermal"}.Contains(p["alphaMode"] as string))
            throw new InvalidDataException("Неверная модель оптического поглощения.");
        if(!IsVO(p))foreach(var key in new[]{"sigmaN_cm2","sigmaP_cm2"})
            if(!source.ContainsKey(key))p[key]=1e-15;
        foreach(var item in limits){
            object v=p[item.Key];double[] range=item.Value;
            if(!(v is double||v is int||v is long||v is decimal))
                throw new InvalidDataException("Ожидается число в поле «"+fields[item.Key].AccessibleName+"».");
            double x=Value(p,item.Key);
            bool whole=item.Key=="quality"||item.Key=="pulses";
            if(!(x>=range[0]&&x<=range[1])||whole&&x!=Math.Floor(x))
                throw new InvalidDataException(fields[item.Key].AccessibleName+"   ·   "+(whole?"целое число ":"")+Num(range[0])+" … "+Num(range[1]));
            p[item.Key]=x;
        }
        if(Value(p,"hydrogen_cm3")>0&&(IsPulse(p)||!IsVO(p)))
            throw new InvalidDataException("Водород доступен только для изотермического отжига VO.");
        if(Value(p,"yieldPair")>0&&!IsPulse(p))
            throw new InvalidDataException("Выход новых центров на пару доступен только при лазерном воздействии.");
        bool thermal=(string)p["alphaMode"]=="thermal";
        double wave=Value(p,"wavelength_nm");
        if(!IsPulse(p)&&(Value(p,"fca_cm2")>0||thermal))
            throw new InvalidDataException("Оптические механизмы доступны только в лазерном режиме.");
        if(thermal&&(wave<460||wave>1064))
            throw new InvalidDataException("Для α(T) выберите длину волны 460–1064 нм или поглощение при 300 К.");
        return p;
    }
    internal static string Editable(double x){
        string text=x.ToString("R",CultureInfo.CurrentCulture);
        if(Math.Abs(x)>=1e5&&text.IndexOf('E')<0){
            string shorter=x.ToString("0.###############E+0",CultureInfo.CurrentCulture);
            if(Double.Parse(shorter,CultureInfo.CurrentCulture)==x)return shorter;
        }
        return text;
    }
    void Apply(Options p){
        loading=true;
        try{
            mode.SelectedIndex=IsPulse(p)?1:0;species.SelectedIndex=IsVO(p)?0:1;
            side.SelectedIndex=(string)p["side"]=="front"?0:1;
            absorption.SelectedIndex=(string)p["alphaMode"]=="thermal"?1:0;
            fca.Checked=Value(p,"fca_cm2")>0;
            foreach(var pair in fields)pair.Value.Text=Editable(Value(p,pair.Key));
            UpdateEditor();
        }finally{loading=false;}
    }
    void UpdateEditor(){
        bool bath=mode.SelectedIndex==0,vo=species.SelectedIndex==0;
        laser.Visible=!bath;isothermal.Visible=bath;
        fields["hydrogen_cm3"].Enabled=bath&&vo;
        absorption.Enabled=fca.Enabled=fields["yieldPair"].Enabled=!bath;
        fields["fca_cm2"].Enabled=!bath&&fca.Checked;
        opticalNote.Text=bath?"В изотермическом контроле лазер выключен. Для включения оптики выберите «Лазерный импульс» на вкладке «Обработка».":
            "Для α(T) доступны 460–1064 нм. Выше 473 К применяется экстраполяция. В примере 808 нм при 10 200 нДж возможно плавление. Снизьте энергию.";
        opticalNote.ForeColor=!bath&&absorption.SelectedIndex==1?Rust:Slate;
        defectNote.Text=vo?"Комплексы VO и VOH активны. Продукты VO₂ и VOH₂ считаются неактивными. "+
            (bath?"Водород можно задать в исходном слое толщиной 0,2 мкм у эмиттера.":"Водород учитывается только в изотермическом опыте VO."):
            "Дивакансия V₂ при взаимодействии с кислородом переходит в V₂O. Оба центра остаются электрически активными. Доля превращений не равна доле пассивации.";
    }
    void Changed(object sender,EventArgs e){
        if(loading)return;
        if(sender==mode||sender==species||sender==absorption||sender==fca){
            loading=true;
            try{
                if(mode.SelectedIndex==0){
                    absorption.SelectedIndex=0;fca.Checked=false;fields["yieldPair"].Text="0";
                }
                if(!fca.Checked)fields["fca_cm2"].Text="0";
                UpdateEditor();
                if(!fields["hydrogen_cm3"].Enabled)fields["hydrogen_cm3"].Text="0";
            }finally{loading=false;}
            if(sender==fca&&fca.Checked){fields["fca_cm2"].Focus();fields["fca_cm2"].SelectAll();}
        }
        status.ForeColor=Rust;
        status.Text="Задание изменено. Показаны предыдущие результаты. Запустите расчёт для обновления графиков.";
    }
    Options Input(){
        var p=new Options{{"mode",mode.SelectedIndex==0?"bath":"pulse"},
            {"species",species.SelectedIndex==0?"VO":"V2"},{"side",side.SelectedIndex==0?"front":"back"},
            {"alphaMode",absorption.SelectedIndex==0?"cold":"thermal"}};
        foreach(var item in fields){
            double x;
            if(!Double.TryParse(item.Value.Text.Replace(',','.'),NumberStyles.Float,Inv,out x))
                throw new InvalidDataException("Проверьте число в поле «"+item.Value.AccessibleName+"».");
            p.Add(item.Key,x);
        }
        if(fca.Checked&&Value(p,"fca_cm2")==0)
            throw new InvalidDataException("Задайте ненулевое сечение FCA либо выключите поглощение свободными носителями.");
        return Normalize(p);
    }

    // The distributed and locally computed files use the same schema.
    // Only numeric columns and the two labels state / flags are consumed.
    internal sealed class Table {
        readonly Dictionary<string,double[]> numbers=new Dictionary<string,double[]>();
        public readonly int Count;
        public Table(List<Row> rows,string columns,string axis=null){
            Count=rows.Count;
            if(Count<(axis==null?1:2))throw new InvalidDataException("В таблице недостаточно измерений.");
            foreach(string k in columns.Split(' ')){
                double[] values=new double[Count];
                for(int i=0;i<Count;i++){
                    string raw;
                    if(!rows[i].TryGetValue(k,out raw)||!Double.TryParse(raw,NumberStyles.Float,Inv,out values[i])
                       ||!(Math.Abs(values[i])<1e50))throw new InvalidDataException("Проверьте поле "+k+" в строке "+(i+2));
                    if(k==axis&&i>0&&values[i]<=values[i-1])
                        throw new InvalidDataException("Координата "+axis+" должна возрастать.");
                }
                numbers.Add(k,values);
            }
        }
        public double[] this[string key]{get{return numbers[key];}}
        public double At(string key,int i=0){return numbers[key][i];}
    }
    internal static List<Row> Rows(string source,bool embedded,string key){
        string file=embedded?null:Path.Combine(source,key+".csv");
        if(!embedded&&new FileInfo(file).Length>20000000)throw new InvalidDataException("Слишком большая таблица "+key);
        using(var reader=embedded?Resource(source+"-"+key):new StreamReader(file,Utf8)){
            string first=reader.ReadLine();
            if(String.IsNullOrWhiteSpace(first))throw new InvalidDataException("Пустая таблица "+key);
            string[] names=first.Split(',');
            if(names.Length>128||names.Distinct().Count()!=names.Length)throw new InvalidDataException("Неверные столбцы "+key);
            var result=new List<Row>();
            while(!reader.EndOfStream){
                string text=reader.ReadLine();
                if(String.IsNullOrWhiteSpace(text))continue;
                string[] cells=text.Split(',');
                if(cells.Length!=names.Length||result.Count>=50000)
                    throw new InvalidDataException("Неверный размер таблицы "+key);
                var row=new Row();
                for(int i=0;i<cells.Length;i++)row.Add(names[i],cells[i].Trim('"'));
                result.Add(row);
            }
            return result;
        }
    }
    sealed class Experiment {
        public readonly Options Input;
        public readonly Table Metrics,Depth,Thermal,Kinetics,Iv,Tail,Checks;
        public readonly string[] Flags;
        public readonly string Directory;
        public readonly bool Pulse;
        public readonly string Parent,Product;
        public Experiment(string source,bool embedded,Options input){
            Input=input;Directory=embedded?null:source;Pulse=IsPulse(input);
            Parent=Species(input);Product=IsVO(input)?Value(input,"hydrogen_cm3")>0?"VO₂ + VOH₂":"VO₂":"V₂O";
            var m=Rows(source,embedded,"metrics");
            if(m.Count!=3||!States.All(s=>m.Count(r=>r.ContainsKey("state")&&r["state"]==s)==1))
                throw new InvalidDataException("Для сравнения нужны три состояния IGBT.");
            Metrics=new Table(States.Select(s=>m.Single(r=>r["state"]==s)).ToList(),
                "Vce_V Q_uCcm2 t10_ns muN muP muBaseN muBaseP base_V channel_V muChannel Nt_cm3 charged_cm3 tauLocal_ns");
            Depth=new Table(Rows(source,embedded,"depth"),
                "x_um initial_cm3 parent_cm3 product_cm3 hydrogenated_cm3 created_cm3 active_cm3 Tmax_K converted_pct "+
                "cleanN beforeN afterN cleanP beforeP afterP cleanHoles beforeHoles afterHoles deltaN_pct deltaP_pct "+
                "deltaFixedN_pct deltaFixedP_pct beforeZ2_cm3 afterZ2_cm3 beforeTau_ns afterTau_ns","x_um");
            Thermal=new Table(Rows(source,embedded,"thermal"),"time_ns axis_K surface_K mean_K","time_ns");
            Kinetics=new Table(Rows(source,embedded,"kinetics"),
                "time_s pulse converted_pct parent_cm3 product_cm3 hydrogenated_cm3 created_cm3 active_cm3",Pulse?"pulse":"time_s");
            Iv=new Table(Rows(source,embedded,"iv"),"J_Acm2 clean_V before_V after_V","J_Acm2");
            Tail=new Table(Rows(source,embedded,"tail"),"time_ns clean before after","time_ns");
            var d=Rows(source,embedded,"diagnostics");
            if(d.Count!=1||!d[0].ContainsKey("flags"))throw new InvalidDataException("Проверьте diagnostics.csv.");
            Checks=new Table(d,"Tmax_K target_K converted_pct delta_mV deltaN_pct deltaP_pct deltaFixedN_pct deltaFixedP_pct");
            Flags=d[0]["flags"].Split(new[]{'|'},StringSplitOptions.RemoveEmptyEntries);
            Validate();
        }
        static void Near(double a,double b,string name){
            if(Math.Abs(a-b)>1e-8*Math.Max(1,Math.Max(Math.Abs(a),Math.Abs(b))))
                throw new InvalidDataException("Не совпадают данные "+name+". Загрузите один полный расчёт.");
        }
        void Validate(){
            Near(Checks.At("delta_mV"),(Metrics.At("Vce_V",2)-Metrics.At("Vce_V",1))*1000,"ΔUкэ");
            string time=Pulse?"pulse":"time_s";
            Near(Kinetics[time].Last(),Value(Input,Pulse?"pulses":"seconds"),"длительности обработки");
            if(!Pulse)Near(Checks.At("Tmax_K"),Value(Input,"bath_K"),"температуры отжига");
            for(int i=0;i<States.Length;i++){
                if(Metrics.At("muN",i)<=0||Metrics.At("muP",i)<=0||Metrics.At("tauLocal_ns",i)<=0)
                    throw new InvalidDataException("Проверьте подвижность и время жизни в metrics.csv.");
                Near(Tail.At(States[i]),1,"начального заряда");
            }
            if(Depth["active_cm3"].Any(v=>v<0)||Depth["initial_cm3"].Any(v=>v<0))
                throw new InvalidDataException("Отрицательная концентрация центров.");
            if(Kinetics["converted_pct"].Any(v=>v< -1e-8))
                throw new InvalidDataException("Отрицательная доля превращений.");
        }
        static Line[] Compare(Table table,string suffix,bool percent=false){
            var styles=new[]{DashStyle.Dot,DashStyle.Dash,DashStyle.Solid};
            return States.Select((s,i)=>new Line(s+suffix+(percent?"_pct":""),StateNames[i],Colors[i],
                percent?table[s+suffix].Select(x=>x*100).ToArray():table[s+suffix],styles[i])).ToArray();
        }
        Line[] Composition(Table t){
            var lines=new List<Line>{
                new Line("parent_cm3",Parent,Rust,t["parent_cm3"],DashStyle.Dash),
                new Line("product_cm3",Product,Teal,t["product_cm3"])
            };
            if(Value(Input,"hydrogen_cm3")>0)lines.Add(new Line("hydrogenated_cm3","VOH",Blue,t["hydrogenated_cm3"]));
            return lines.ToArray();
        }
        Data Reaction(Plot kind){
            string key=Pulse?"pulse":"time_s";
            string label=Pulse?"Номер импульса   ·   0 соответствует исходному слою":"Время изотермической выдержки, с";
            var lines=kind==Plot.Conversion?new[]{new Line("converted_pct","Превращено",Teal,Kinetics["converted_pct"])}:Composition(Kinetics);
            return new Data(key,label,kind==Plot.Conversion?"%":"см⁻³",Kinetics[key],lines){
                Note="В центре слоя на глубине "+Num(Value(Input,"center_um"))+" мкм. "+
                    (IsVO(Input)?"Комплексы VO и VOH остаются активными.":"V₂ и V₂O остаются электрически активными.")
            };
        }
        Line[] Paired(string before,string after){
            return new[]{new Line(before,StateNames[1],Rust,Depth[before],DashStyle.Dash),
                         new Line(after,StateNames[2],Teal,Depth[after])};
        }
        Data Profile(Plot kind){
            Line[] lines;
            string unit="см⁻³";
            string note="Пунктир отмечает центр исходного слоя.";
            switch(kind){
                case Plot.Composition:lines=Composition(Depth);break;
                case Plot.Active:lines=Paired("initial_cm3","active_cm3");break;
                case Plot.Lifetime:
                    unit="нс";lines=Paired("beforeTau_ns","afterTau_ns");
                    note="Эффективное время жизни определяется отношением избытка дырок к скорости рекомбинации.";
                    break;
                case Plot.Charged:
                    lines=Paired("beforeZ2_cm3","afterZ2_cm3");
                    note="Концентрации центров взвешены с квадратом заряда в единицах e.";
                    break;
                case Plot.ConvertedDepth:
                    unit="%";lines=new[]{new Line("converted_pct","Превращено",Teal,Depth["converted_pct"])};
                    note+=" Превращение центра не всегда устраняет его активность.";
                    break;
                case Plot.Created:
                    lines=new[]{new Line("created_cm3","Всего создано",Rust,Depth["created_cm3"])};
                    note=Pulse?"Сумма по всем импульсам. Новые центры включены в баланс.":"В изотермическом контроле нет лазерного источника новых центров.";
                    break;
                case Plot.Heat:
                    unit="К";lines=new[]{new Line("Tmax_K","Максимум на оси",Rust,Depth["Tmax_K"])};
                    if(Pulse)note+=" Глубина фокуса "+Num(Value(Input,"focus_um"))+" мкм.";
                    break;
                case Plot.Electrons:case Plot.Holes:
                    unit="см²/(В·с)";lines=Compare(Depth,kind==Plot.Electrons?"N":"P");
                    note+=" Показана локальная подвижность.";
                    break;
                case Plot.Mobility:case Plot.FixedCarriers:
                    string prefix=kind==Plot.Mobility?"delta":"deltaFixed";
                    unit="%";lines=new[]{new Line(prefix+"N_pct","Электроны",Teal,Depth[prefix+"N_pct"]),
                                         new Line(prefix+"P_pct","Дырки",Blue,Depth[prefix+"P_pct"],DashStyle.Dash)};
                    note=kind==Plot.Mobility?"Учтено перераспределение носителей. Пунктир по вертикали — центр слоя.":
                        "Концентрации электронов и дырок фиксированы на уровне до обработки.";
                    break;
                case Plot.Plasma:lines=Compare(Depth,"Holes");break;
                default:throw new ArgumentOutOfRangeException("kind");
            }
            return new Data("x_um","Глубина от эмиттера, мкм",unit,Depth["x_um"],lines){
                Marker=Value(Input,"center_um"),Note=note
            };
        }
        Data Temperature(){
            if(!Pulse)return new Data("time_s","Время изотермической выдержки, с","К",
                Thermal["time_ns"].Select(t=>t*1e-9).ToArray(),new Line("axis_K","Весь объём",Rust,Thermal["axis_K"])){
                    Note="Контрольный опыт при постоянной температуре без лазерного излучения."
                };
            return new Data("time_ns","Время, нс","К",Thermal["time_ns"],
                new Line("axis_K","Ось в центре слоя",Rust,Thermal["axis_K"]),
                new Line("mean_K","Средняя по пятну",Teal,Thermal["mean_K"],DashStyle.Dash),
                new Line("surface_K","Поверхность",Blue,Thermal["surface_K"],DashStyle.Dot)){
                    Note="Один импульс. Радиус усреднения на глубине слоя "+Num(Value(Input,"radius_um"))+" мкм."
                };
        }
        Data Electrical(Plot kind){
            if(kind==Plot.Tail)return new Data("time_us","Время после выключения, мкс","%",
                Tail["time_ns"].Select(t=>t*.001).ToArray(),Compare(Tail,"",true)){
                    Note="Заряд нормирован на собственное начальное значение каждого состояния."
                };
            bool shift=kind==Plot.Shift;
            var delta=Iv["after_V"].Zip(Iv["before_V"],(a,b)=>1000*(a-b)).ToArray();
            var lines=shift?new[]{new Line("delta_mV","После минус до",Teal,delta)}:Compare(Iv,"_V");
            return new Data("J_Acm2","Плотность тока коллектора, А/см²",shift?"мВ":"В",Iv["J_Acm2"],lines){
                Marker=Value(Input,"current_Acm2"),
                Note="Пунктир по вертикали — рабочая точка при Uзэ "+Num(Value(Input,"gate_V"))+" В."
            };
        }
        public Data Chart(Plot kind,bool zoom){
            if(kind==Plot.Reaction||kind==Plot.Conversion)return Reaction(kind);
            if(kind==Plot.IV||kind==Plot.Shift||kind==Plot.Tail)return Electrical(kind);
            if(kind==Plot.Temperature){
                var chart=Temperature();
                if(!zoom||!Pulse)return chart;
                int peak=Array.IndexOf(Thermal["axis_K"],Thermal["axis_K"].Max());
                // Include the rise even when the peak lattice temperature is
                // several optical pulse widths later than the excitation.
                double end=Thermal.At("time_ns",peak)+8*Value(Input,"width_ps")*.001;
                var early=chart.Window(end/2,end/2);
                if(early.X.Last()>=1)return early;
                return new Data("time_ps","Время, пс","К",early.X.Select(x=>x*1000).ToArray(),early.Lines){Note=early.Note};
            }
            var profile=Profile(kind);
            return zoom?profile.Window(Value(Input,"center_um"),4*Value(Input,"sigma_um")):profile;
        }
    }

    void Redraw(){
        if(current==null)return;
        var k=SelectedPlot;
        var data=current.Chart(k,zoom.Checked);
        zoom.Visible=data.Axis=="x_um"||k==Plot.Temperature&&current.Pulse;
        zoom.Text=k==Plot.Temperature?"Вблизи пика":"Вблизи слоя";
        graph.ShowData(data);
        bool fixedCarriers=k==Plot.FixedCarriers;
        string prefix=fixedCarriers?"deltaFixed":"delta";
        mobilityHeading.Text=fixedCarriers?"Δμₙ / Δμₚ при фикс. n и p, %":"Δμₙ / Δμₚ в слое при заданном токе, %";
        facts[2].Text=Signed(current.Checks.At(prefix+"N_pct"))+" / "+Signed(current.Checks.At(prefix+"P_pct"));
        help.SetToolTip(facts[2],fixedCarriers?"При фиксированных концентрациях носителей до обработки":"При заданном токе с перераспределением носителей");
    }
    static string Flag(string code){
        switch(code){
            case "V2O_ACTIVE":return "Комплекс V₂O остаётся активным. Превращение V₂ не гарантирует пассивацию.";
            case "STRONG_EXCITATION":return "Сильное возбуждение. Влияние плазмы и самофокусировки на нагрев требует проверки.";
            case "HOT_EXTRAPOLATION":return "Скорости реакций экстраполированы на высокую температуру. Нужна проверка на опыте.";
            case "PROFILE_INPUT":return "Исходное распределение центров задано параметрами слоя.";
            case "COOL_BETWEEN_SHOTS":return "Между импульсами предполагается полное остывание.";
            case "DILUTE_LIMIT":return "В дебаевской сфере меньше десяти носителей. Оценка экранирования неточна.";
            case "BORN_LIMIT":return "Параметр рассеяния превышает единицу. Борновское приближение требует проверки.";
            case "DEGENERATE":return "Возможное вырождение носителей ограничивает точность классической статистики.";
            case "FROZEN_CHANNEL":return "Подвижность в канале и пороговое напряжение фиксированы. Изменения относятся к базе.";
            case "QUASISTATIC_TRAPS":return "Заполнение ловушек рассчитано в квазистатическом приближении.";
            case "ASSUMED_CAPTURE":return "Сечения захвата для дивакансий приняты в модели. Проверьте значения на вкладке «Прибор».";
            case "VOH_ACTIVE":return "Промежуточный продукт VOH считается электрически активным.";
            case "BARE_SILICON":return "Распространение света рассчитано в кремнии без контактной металлизации.";
            case "COLD_OPTICS":return "Коэффициент оптического поглощения взят при 300 К.";
            case "THERMAL_OPTICS":return "Коэффициент поглощения зависит от температуры кремния в диапазоне длин волн 460–1064 нм.";
            case "FCA":return "Свободные носители поглощают часть энергии лазерного излучения.";
            case "OPTICAL_EXTRAPOLATION":return "Выше 473 К температурная зависимость поглощения экстраполирована за диапазон данных Green.";
            case "HIGH_FIELD_CURVE":return "Часть диапазона ВАХ соответствует высоким полям. Проверьте применимость низкополевой подвижности.";
            case "MIGRATION_LIMIT":return "Длина миграции составляет заметную часть ширины слоя. Локальная импульсная кинетика может быть неточной.";
            case "ELECTRICALLY_DISABLED":return "Оба сечения захвата равны нулю. Проверьте, что этот контроль задан намеренно.";
            case "REFINE_LOOKUP":return "Погрешность локального приближения или невязка нейтральности превышает 0,01 %.";
            case "INVERSION":return "В центре слоя в равновесии дырок больше, чем электронов. Проверьте применимость модели базы.";
            case "HIGH_FIELD":return "В базе достигнуто высокое поле. Низкополевая подвижность имеет ограниченную применимость.";
            case "POST_PULSE_ONLY":return "ВАХ и спад заряда относятся к состоянию после обработки. Мгновенный фототок не рассчитан.";
            case "UNCALIBRATED_YIELD":return "Число новых центров на пару задано условно и требует калибровки.";
            case "HYDROGEN":return "Атомарный водород из приповерхностного слоя участвует в образовании комплексов VOH и VOH₂.";
            case "FROZEN_CHARGE":return "Зарядовые состояния центров фиксированы.";
            default:return "Дополнительный признак ядра "+code;
        }
    }
    void Explain(Experiment x){
        var cautions=new[]{"STRONG_EXCITATION","OPTICAL_EXTRAPOLATION","HOT_EXTRAPOLATION","HIGH_FIELD","REFINE_LOOKUP","MIGRATION_LIMIT","UNCALIBRATED_YIELD"};
        string priority=cautions.FirstOrDefault(c=>x.Flags.Contains(c));
        string text=priority!=null?Flag(priority):!IsVO(x.Input)?Flag("V2O_ACTIVE"):
            x.Pulse?"Лазерный нагрев одного импульса. Между импульсами предполагается полное остывание.":
                    "Изотермический контроль без лазера. Температура задана для всего объёма.";
        if(priority=="STRONG_EXCITATION"&&x.Flags.Contains("HOT_EXTRAPOLATION"))
            text="Сильное возбуждение. При высокой температуре скорости реакций экстраполированы.";
        if(priority=="STRONG_EXCITATION"&&x.Flags.Contains("OPTICAL_EXTRAPOLATION"))
            text="Сильное возбуждение. Выше 473 К для поглощения α(T) применяется экстраполяция.";
        bool unresolved=x.Checks.At("delta_mV")==0&&x.Checks.At("deltaN_pct")==0&&x.Checks.At("deltaP_pct")==0;
        warning.Text=text+Environment.NewLine+(unresolved?
            "Изменения μ и Uкэ численно неразличимы. Ограничения расчёта приведены на вкладке «Модель».":
            "Δ отсчитаны от состояния до обработки. Подвижности в слое даны в см²/(В·с). Условия на вкладке «Модель».");
        var notes=new List<string>{
            "ОТОБРАЖАЕМЫЙ РАСЧЁТ",
            Species(x.Input)+" на глубине "+Num(Value(x.Input,"center_um"))+" мкм. Сетка "+Num(Value(x.Input,"quality"))+".",
            "В центре слоя по оси максимум "+Num(x.Checks.At("target_K"))+" К. Пиковая температура внизу графика относится ко всему объёму.",
            "Без дефектов — контрольный прибор. Состояние до обработки уже содержит заданный слой. Изменения после обработки отсчитаны от него.",
            "ОГРАНИЧЕНИЯ МОДЕЛИ"
        };
        notes.AddRange(x.Flags.Select(Flag));
        explanation.Text=String.Join(Environment.NewLine+Environment.NewLine,notes);
        explanation.SelectionStart=0;explanation.ScrollToCaret();
    }
    void Display(Experiment x,bool selectDefault,string report){
        Apply(x.Input);
        current=x;folder.Enabled=x.Directory!=null;
        for(int i=0;i<3;i++){
            Table m=x.Metrics;
            cells[i,0].Text=Num(m.At("Vce_V",i));cells[i,1].Text=Num(m.At("Q_uCcm2",i));
            cells[i,2].Text=Num(m.At("t10_ns",i));
            cells[i,3].Text=Num(m.At("muN",i))+" / "+Num(m.At("muP",i));
            cells[i,4].Text=Num(m.At("tauLocal_ns",i));cells[i,5].Text=Num(m.At("Nt_cm3",i));
            help.SetToolTip(cells[i,0],"Канал "+Num(m.At("channel_V",i))+" В, база "+Num(m.At("base_V",i))+" В");
            help.SetToolTip(cells[i,3],"В базе по заряду "+Num(m.At("muBaseN",i))+" / "+Num(m.At("muBaseP",i))+
                " см²/(В·с), в канале "+Num(m.At("muChannel",i))+" см²/(В·с)");
            help.SetToolTip(cells[i,5],"Активные центры в слое. Сумма Z²N равна "+Num(m.At("charged_cm3",i))+" см⁻³");
        }
        var d=x.Checks;
        facts[0].Text=Num(d.At("Tmax_K"))+" / "+Num(d.At("target_K"));facts[1].Text=Num(d.At("converted_pct"));
        facts[3].Text=Signed(d.At("delta_mV"));
        help.SetToolTip(facts[0],"Максимум по всему объёму. В слое на оси "+Num(d.At("target_K"))+" К");
        caption.Text=Species(x.Input)+"   ·   "+Num(Value(x.Input,"center_um"))+" мкм   ·   "+
            (x.Pulse?Num(Value(x.Input,"wavelength_nm"))+" нм":Num(Value(x.Input,"bath_K"))+" К")+
            "   ·   "+Num(Value(x.Input,"current_Acm2"))+" А/см²";
        status.ForeColor=Slate;status.Text=report;Explain(x);
        if(selectDefault){
            tabs.SelectedIndex=0;
            zoom.Checked=true;
            SelectedPlot=x.Pulse?Plot.Temperature:Plot.Reaction;
        }
        Redraw();
    }
    void Preset(){
        int i=example.SelectedIndex;
        var p=Normalize(ReadExample(i));
        Display(new Experiment(Examples[i],true,p),true,"Показан встроенный расчёт. Измените параметры и нажмите «Рассчитать на CPU», чтобы провести свой опыт.");
    }
    internal static void CheckSame(Options p,Options q){
        foreach(var item in p){
            string key=item.Key;
            bool mismatch;
            if(item.Value is string)mismatch=!Object.Equals(item.Value,q[key]);
            else{
                double a=Value(p,key),b=Value(q,key);
                mismatch=Math.Abs(a-b)>1e-12*Math.Max(Math.Abs(a),Math.Abs(b));
            }
            if(mismatch)throw new InvalidDataException("Параметр "+key+" отличается от задания. Проверьте набор файлов.");
        }
    }
    Experiment LoadRun(string path,Options expected=null){
        string file=Path.Combine(path,"summary.json");
        Options p=null;
        if(File.Exists(file)){
            var reader=new JavaScriptSerializer{MaxJsonLength=4194304,RecursionLimit=24};
            if(new FileInfo(file).Length>reader.MaxJsonLength)throw new InvalidDataException("Слишком большой файл summary.json.");
            var report=reader.Deserialize<Options>(File.ReadAllText(file,Utf8));
            if(report==null||!report.ContainsKey("parameters"))throw new InvalidDataException("В сводке нет параметров опыта.");
            p=Normalize(report["parameters"] as Options);
        }
        string input=Path.Combine(path,"input.json");
        if(p==null)p=ReadInput(input);
        else if(File.Exists(input))CheckSame(p,ReadInput(input));
        if(expected!=null)CheckSame(expected,p);
        return new Experiment(path,false,p);
    }
    void Notify(Exception error){
        MessageBox.Show(this,error.Message,"Пассивация дефектов",MessageBoxButtons.OK,MessageBoxIcon.Warning);
    }
    void Open(bool results){
        using(var dialog=new OpenFileDialog{CheckFileExists=true}){
            dialog.Title=results?"Выберите summary.json или input.json в папке результата":"Выберите задание для команды passivate";
            dialog.Filter=results?"Файлы результата|summary.json;input.json":"Задание JSON|*.json";
            if(dialog.ShowDialog(this)!=DialogResult.OK)return;
            try{
                if(results){
                    var x=LoadRun(Path.GetDirectoryName(dialog.FileName));
                    Display(x,true,"Открыт сохранённый результат. Для просмотра данных пересчёт не требуется.");
                }else{
                    var p=ReadInput(dialog.FileName);
                    Apply(p);tabs.SelectedIndex=0;
                    status.ForeColor=Rust;
                    status.Text="Загружено задание. Показаны предыдущие результаты. Для обновления нажмите «Рассчитать на CPU».";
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
        Write("passivate.json","Задание JSON|*.json",file=>File.WriteAllText(file,json.Serialize(Input()),Utf8));
    }
    void Export(object sender,EventArgs e){
        Write(Charts[view.SelectedIndex].FileName+".csv","Данные графика|*.csv",
            file=>File.WriteAllText(file,graph.Current.Csv(),Utf8));
    }
    void Screenshot(string file){
        using(var png=new Bitmap(Width,Height)){
            DrawToBitmap(png,new Rectangle(Point.Empty,Size));png.Save(file,ImageFormat.Png);
        }
    }
    void ImageExport(object sender,EventArgs e){
        Write(Charts[view.SelectedIndex].FileName+".png","Снимок окна|*.png",Screenshot);
    }
    void Folder(object sender,EventArgs e){
        try{
            if(!Directory.Exists(current.Directory))throw new DirectoryNotFoundException("Папка расчёта не найдена.");
            Process.Start(new ProcessStartInfo(current.Directory){UseShellExecute=true});
        }catch(Exception err){Notify(err);}
    }
    internal static string Solver {get{return Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"MOS-Solve.cjs");}}
    void Busy(bool busy){
        tabs.Enabled=reset.Enabled=example.Enabled=open.Enabled=save.Enabled=!busy;
        run.Text=busy?"Остановить":"Рассчитать на CPU";
        if(busy){
            status.ForeColor=Teal;
            status.Text="Идёт расчёт на CPU. Пока показаны результаты предыдущего задания.";
            timer.Start();
        }else timer.Stop();
    }
    // Both bulk-Si experiments use the same local CLI and process lifetime.
    // Input files are never sent through a shell, including paths with spaces.
    internal static Process Launch(string work,string command,string input,out string output){
        string exe=MosLab.Node();
        if(!File.Exists(Solver))throw new FileNotFoundException("Для расчёта требуется MOS-Solve.cjs рядом с программой.");
        Directory.CreateDirectory(work);
        string file=Path.Combine(work,"input.json");
        output=Path.Combine(work,"output");
        using(var stream=new FileStream(file,FileMode.CreateNew,FileAccess.Write))
        using(var writer=new StreamWriter(stream,Utf8))writer.Write(input);
        var setup=new ProcessStartInfo(exe,"\""+Solver+"\" "+command+" \""+file+"\" \""+output+"\""){
            UseShellExecute=false,CreateNoWindow=true,WorkingDirectory=work,
            RedirectStandardOutput=true,RedirectStandardError=true,StandardErrorEncoding=Utf8};
        return Process.Start(setup);
    }
    void Start(string work){
        pending=Input();
        message="Расчёт прерван.";
        job=Launch(work,"passivate",json.Serialize(pending),out output);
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
        // A failed solve, failed validation or cancelled process must never
        // replace a previously verified result or relabel its readout.
        var x=LoadRun(output,pending);
        Display(x,false,"Расчёт завершён. Все таблицы и параметры доступны по кнопке «Результаты».");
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
            bold.Dispose();big.Dispose();heading.Dispose();
        }
        base.Dispose(disposing);
    }
    void VerifyChart(string directory,string name,Plot kind){
        SelectedPlot=kind;Application.DoEvents();Refresh();
        string prefix=Path.Combine(directory,"anneal-"+name);
        File.WriteAllText(prefix+".csv",graph.Current.Csv(),Utf8);Screenshot(prefix+".png");
    }
    // Read the labels back, including comma decimals and scientific notation.
    // Native tests compare these values to the CLI tables, not to another
    // invocation of the UI formatter.
    static double Displayed(Label cell,int part=0){
        return Double.Parse(cell.Text.Split('/')[part].Trim(),NumberStyles.Float,CultureInfo.CurrentCulture);
    }
    void VerifyReadout(string directory,string id){
        var selected=SelectedPlot;
        var metrics=Enumerable.Range(0,3).Select(i=>new {
            state=States[i],Vce_V=Displayed(cells[i,0]),Q_uCcm2=Displayed(cells[i,1]),t10_ns=Displayed(cells[i,2]),
            muN=Displayed(cells[i,3]),muP=Displayed(cells[i,3],1),tauLocal_ns=Displayed(cells[i,4]),Nt_cm3=Displayed(cells[i,5])
        }).ToArray();
        SelectedPlot=Plot.Mobility;
        double deltaN_pct=Displayed(facts[2]),deltaP_pct=Displayed(facts[2],1);
        SelectedPlot=Plot.FixedCarriers;
        var diagnostics=new {
            Tmax_K=Displayed(facts[0]),target_K=Displayed(facts[0],1),converted_pct=Displayed(facts[1]),delta_mV=Displayed(facts[3]),deltaN_pct,deltaP_pct,
            deltaFixedN_pct=Displayed(facts[2]),deltaFixedP_pct=Displayed(facts[2],1)
        };
        SelectedPlot=selected;
        File.WriteAllText(Path.Combine(directory,"anneal-"+id+"-ui.json"),json.Serialize(new {metrics,diagnostics}),Utf8);
    }
    void VerifyEdits(){
        var old=graph.Current;
        fields["hydrogen_cm3"].Text="1e16";
        fields["sigmaN_cm2"].Text="1,23456789012345e-17";
        Apply(Normalize(json.Deserialize<Options>(json.Serialize(Input()))));
        if(Value(Input(),"sigmaN_cm2")!=1.23456789012345e-17||Value(Input(),"hydrogen_cm3")!=1e16)
            throw new InvalidDataException("Потеря точности в JSON.");
        mode.SelectedIndex=1;
        if(Value(Input(),"hydrogen_cm3")!=0||fields["hydrogen_cm3"].Enabled)
            throw new InvalidDataException("Недоступный механизм водорода в импульсном режиме.");
        mode.SelectedIndex=0;fields["hydrogen_cm3"].Text="1e16";species.SelectedIndex=1;
        if(Value(Input(),"hydrogen_cm3")!=0||fields["hydrogen_cm3"].Enabled)
            throw new InvalidDataException("Недоступный механизм водорода для V₂.");
        mode.SelectedIndex=1;fields["yieldPair"].Text="0,05";
        fields["wavelength_nm"].Text="808";absorption.SelectedIndex=1;fca.Checked=true;
        fields["fca_cm2"].Text="1e-18";mode.SelectedIndex=0;
        if(Value(Input(),"yieldPair")!=0||fca.Checked||absorption.SelectedIndex!=0||Value(Input(),"fca_cm2")!=0||
            Value(Normalize(new Options{{"species","V2"}}),"sigmaP_cm2")!=1e-15)
            throw new InvalidDataException("Не учтены параметры режима или типа центра.");
        foreach(var invalid in new[]{new Options{{"pulses",.5}},new Options{{"quality",1.3}},new Options{{"yieldPair",.05}},
            new Options{{"fca_cm2",1e-18}},new Options{{"mode","pulse"},{"alphaMode","thermal"},{"wavelength_nm",1550}},
            new Options{{"seconds",0}},new Options{{"unknown",1}},new Options{{"mode","pulse"},{"hydrogen_cm3",1e16}}}){
            try{Normalize(invalid);throw new InvalidOperationException("Принято некорректное задание.");}
            catch(InvalidDataException){}
        }
        if(!Object.ReferenceEquals(old,graph.Current)||Num(1e-10)==Num(0))
            throw new InvalidDataException("Изменены результаты или точность индикации.");
    }
    void VerifyLive(string directory,string id,Plot kind){
        string work=Path.Combine(directory,"anneal-"+id+"-run");
        if(Directory.Exists(work))work+="-"+Guid.NewGuid().ToString("N");
        var old=current;
        Start(work);timer.Stop();
        if(!job.WaitForExit(120000))throw new TimeoutException("Таймаут проверки passivate.");
        Finish();
        if(Object.ReferenceEquals(old,current)||!run.Enabled||!tabs.Enabled||!folder.Enabled)
            throw new InvalidDataException("Не загружены новые результаты опыта.");
        var loaded=LoadRun(output);
        CheckSame(Input(),loaded.Input);
        if(loaded.Chart(kind,false).Csv()!=current.Chart(kind,false).Csv())
            throw new InvalidDataException("Импорт изменил данные опыта.");
        var wrong=new Options(current.Input);wrong["center_um"]=300;
        try{LoadRun(output,wrong);throw new InvalidOperationException("Приняты чужие параметры задания.");}
        catch(InvalidDataException){}
        VerifyChart(directory,id,kind);
        VerifyReadout(directory,id);
    }
    void VerifyRejection(string directory){
        example.SelectedIndex=2;Preset();fields["energy_nJ"].Text="50000";
        string work=Path.Combine(directory,"anneal-overheat-run");
        if(Directory.Exists(work))work+="-"+Guid.NewGuid().ToString("N");
        var prior=current;
        Start(work);timer.Stop();
        if(!job.WaitForExit(120000))throw new TimeoutException("Таймаут проверки перегрева.");
        if(job.ExitCode==0)throw new InvalidOperationException("Не отклонён выход за область модели.");
        try{Finish();throw new InvalidOperationException("Принят результат при ошибке ядра.");}
        catch(InvalidDataException err){
            if(!err.Message.Contains("1685")||!Object.ReferenceEquals(current,prior)||File.Exists(Path.Combine(output,"iv.csv")))
                throw new InvalidOperationException("После перегрева показана новая ВАХ.");
            File.WriteAllText(Path.Combine(directory,"anneal-overheat.txt"),err.Message,Utf8);
        }
    }
    public void Verify(string path,bool runSolver){
        path=Path.GetFullPath(path);Directory.CreateDirectory(path);
        ShowInTaskbar=false;StartPosition=FormStartPosition.Manual;Location=new Point(-8100,-8100);
        Show();Application.DoEvents();
        VerifyEdits();Preset();
        for(int i=0;i<Examples.Length;i++){
            example.SelectedIndex=i;
            CheckSame(current.Input,Input());
            foreach(var chart in Charts){
                current.Chart(chart.Kind,false);current.Chart(chart.Kind,true);
            }
            if(runSolver){
                File.WriteAllText(Path.Combine(path,"anneal-"+Examples[i]+".json"),json.Serialize(Input()),Utf8);
                VerifyReadout(path,Examples[i]);
            }
            if(i==0){
                VerifyChart(path,"vo",Plot.Reaction);
                if(runSolver){
                    tabs.SelectedTab=layerTab;VerifyChart(path,"active",Plot.Active);
                    VerifyChart(path,"mobility",Plot.Mobility);
                    VerifyChart(path,"fixed",Plot.FixedCarriers);
                    tabs.SelectedTab=deviceTab;VerifyChart(path,"iv",Plot.IV);
                    VerifyChart(path,"shift",Plot.Shift);VerifyChart(path,"tail",Plot.Tail);
                    VerifyChart(path,"charged",Plot.Charged);VerifyChart(path,"lifetime",Plot.Lifetime);
                }
            }else if(runSolver&&i==1){
                tabs.SelectedTab=layerTab;VerifyChart(path,"divacancy",Plot.Composition);
                VerifyChart(path,"fraction",Plot.ConvertedDepth);zoom.Checked=false;VerifyChart(path,"plasma",Plot.Plasma);
            }else if(runSolver&&i==2){
                VerifyChart(path,"pulse",Plot.Temperature);VerifyChart(path,"heat",Plot.Heat);
                VerifyChart(path,"electrons",Plot.Electrons);VerifyChart(path,"holes",Plot.Holes);
            }else if(runSolver&&i==3){
                VerifyChart(path,"infrared",Plot.Conversion);tabs.SelectedTab=modelTab;VerifyChart(path,"created",Plot.Created);
            }
        }
        if(runSolver&&File.Exists(Solver)){
            example.SelectedIndex=0;tabs.SelectedTab=layerTab;
            fields["hydrogen_cm3"].Text="1e16";VerifyLive(path,"hydrogen",Plot.Reaction);
            Preset();fields["density_cm3"].Text="0";VerifyLive(path,"zero",Plot.Mobility);
            if(current.Checks.At("delta_mV")!=0||current.Checks.At("deltaN_pct")!=0||current.Checks.At("deltaP_pct")!=0)
                throw new InvalidDataException("Ненулевое изменение без дефектов.");
            example.SelectedIndex=3;VerifyLive(path,"laser",Plot.Temperature);
            OpticalExample();VerifyLive(path,"optics",Plot.Temperature);
            VerifyRejection(path);
        }
        Close();
    }
}
}
