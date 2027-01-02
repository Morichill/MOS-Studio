// Windows .NET Framework. No WebView, external packages or network access.
using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Imaging;
using System.Collections.Generic;
using System.Globalization;
using System.Windows.Forms;
using System.Reflection;
[assembly: AssemblyVersion("2.24.0.0")]
[assembly: AssemblyTitle("MOS Studio · Wang")]
[assembly: AssemblyProduct("MOS Studio")]
[assembly: AssemblyCompany("Morichill")]

namespace MosStudio {
static class Model {
    static double Normal(double z) {
        if(z==0) return .5;
        double x=Math.Abs(z), t=1/(1+.2316419*x);
        double v=Math.Exp(-.5*x*x)/Math.Sqrt(2*Math.PI)*t*(.319381530+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))));
        return z<0?v:1-v;
    }
    public static double[] Sites(double t,double energy,double width,double seed,double bare,double mix,double shift) {
        double f=Normal((t+shift)*Math.Sqrt(8*Math.Log(2)/(width*width+.04)));
        double a=energy*(1-f)/bare,b=energy*f/seed;
        return new double[]{a+mix*b,b+mix*a};
    }
    // Generated scalar CSV (values never contain quoted commas).
    public static List<Dictionary<string,string>> Read(string resource) {
        using(var stream=Assembly.GetExecutingAssembly().GetManifestResourceStream(resource))
        using(var reader=new StreamReader(stream,Encoding.UTF8)){
            string[] keys=reader.ReadLine().Split(',');
            var rows=new List<Dictionary<string,string>>();
            while(!reader.EndOfStream){
                string line=reader.ReadLine();
                if(String.IsNullOrWhiteSpace(line)) continue;
                string[] cells=line.Split(',');
                if(cells.Length!=keys.Length) throw new InvalidDataException(resource);
                var row=new Dictionary<string,string>();
                for(int i=0;i<keys.Length;i++)row[keys[i]]=cells[i].Trim('"');
                rows.Add(row);
            }
            return rows;
        }
    }
    public static double Number(Dictionary<string,string> r,string field){
        return Double.Parse(r[field],CultureInfo.InvariantCulture);
    }
    // Accept only finite numeric data from the field command. Do not retain
    // filenames or raw spreadsheet cells in the model or exported data.
    public static List<Dictionary<string,string>> Import(string file,string id){
        if(new FileInfo(file).Length>4000000) throw new InvalidDataException("Слишком большой файл");
        var records=new List<Dictionary<string,string>>();
        string fields="z_um,dz_um,T_K,onAxis_K,H_J_cm3,dose_J_cm3,axisDose_J_cm3,A,B,fs,ps,delay,end,nz,nr,steps,absorbed_nJ,Hratio,balance,bidirectional,selfConsistent,Tmax_K,zT_um,edgeRatio";
        string[] names=fields.Split(',');
        double end=0,peak=0,at=0;
        using(var reader=new StreamReader(file,Encoding.UTF8)){
            if(reader.ReadLine()!=fields)throw new InvalidDataException("Укажите view.csv из результата команды field");
            string line;
            while((line=reader.ReadLine())!=null){
                if(records.Count>=5000)throw new InvalidDataException("Размер сетки");
                var cells=line.Split(',');
                if(cells.Length!=names.Length)throw new InvalidDataException("Число столбцов");
                var row=new Dictionary<string,string>{{"name",id}};
                for(int i=0;i<names.Length;i++){
                    double x=Double.Parse(cells[i],NumberStyles.Float,CultureInfo.InvariantCulture);
                    if(!(Math.Abs(x)<1e15))throw new InvalidDataException("Диапазон данных");
                    row[names[i]]=x.ToString("R",CultureInfo.InvariantCulture);
                    if(i>=7 && records.Count>0 && records[0][names[i]]!=row[names[i]])
                        throw new InvalidDataException("Смешаны разные опыты");
                }
                double z=Number(row,"z_um"),h=Number(row,"dz_um"),t=Number(row,"T_K"),axis=Number(row,"onAxis_K");
                if(!(h>0 && h<=8.001 && Math.Abs(z-end-h/2)<1e-6 && t>=axis && axis>=300 && t<1e6))
                    throw new InvalidDataException("Сетка или температура");
                end+=h;
                if(t>peak){peak=t;at=z;}
                records.Add(row);
            }
        }
        if(records.Count==0)throw new InvalidDataException("Нет данных");
        var info=records[0];
        if(end<309.999 || end>550.001 || records.Count!=Number(info,"nz") || Math.Abs(end-Number(info,"end"))>1e-6 ||
           Math.Abs(peak-Number(info,"Tmax_K"))>1e-6 || Math.Abs(at-Number(info,"zT_um"))>1e-6 ||
           Number(info,"balance")<0 || Number(info,"balance")>=1e-6)
            throw new InvalidDataException("Проверьте длину профиля, максимум и баланс");
        return records;
    }
}
sealed class Figure:Panel {
    public Figure() { DoubleBuffered=true; ResizeRedraw=true; BackColor=Color.White; }
}
// Midpoint convolution of a Gaussian arrival-time difference with the
// carrier-weighted probe illumination. Cache the kernel on a 25 fs lattice.
sealed class Decay {
    const double Step=.025;
    readonly double[] memory=new double[3000];
    readonly double[] fraction=new double[3001],response=new double[3001];
    readonly double weightRatio;
    public Decay(string source) {
        var hist=Model.Read(source);
        weightRatio=source=="high"?Model.Number(hist[0],"relative"):1;
        double sum=0;
        foreach(var row in hist){
            double rate=1.7e-21*Model.Number(row,"density_cm3"),w=Model.Number(row,"weight");
            sum+=w;
            for(int i=0;i<memory.Length;i++)
                memory[i]+=w/(1+rate*Math.Max(0,(i+.5)*Step-.4));
        }
        if(Math.Abs(1-sum)>1e-10)throw new InvalidDataException("distribution");
        double sigma=Math.Sqrt(100.04/(8*Math.Log(2)));
        for(int i=0;i<fraction.Length;i++){
            double delay=(i-1500)*.02;
            int start=Math.Max(0,(int)((delay-9*sigma)/Step));
            for(int j=start;j<memory.Length;j++){
                double x=((j+.5)*Step-delay)/sigma;
                if(x>9)break;
                double f=Math.Exp(-.5*x*x)*Step/(sigma*Math.Sqrt(2*Math.PI));
                fraction[i]+=f;response[i]+=f*memory[j];
            }
        }
    }
    public double[] Sites(double delay,double energy,double seed,double bare,double mix,Decay high){
        double at=1500+delay*50;
        int i=Math.Min(2999,Math.Max(0,(int)at));
        double u=at-i,f=fraction[i]*(1-u)+fraction[i+1]*u,m=response[i]*(1-u)+response[i+1]*u;
        double m2=high.weightRatio*(high.response[i]*(1-u)+high.response[i+1]*u);
        m+=Math.Max(0,Math.Min(1,(energy-400)/300))*(m2-m);
        double gain=(bare/seed-fraction[2500])/response[2500];
        double a=energy*(1-f)/bare,b=energy*(f+gain*m)/bare;
        return new double[]{a+mix*b,b+mix*a};
    }
}
sealed class Studio:Form {
    static Color Ink=Color.FromArgb(21,46,62),Teal=Color.FromArgb(0,116,111),
        Muted=Color.FromArgb(80,104,121),Orange=Color.FromArgb(183,79,23),Paper=Color.FromArgb(241,246,247);
    static Font Regular=new Font("Segoe UI",10),Small=new Font("Segoe UI",9),
        Bold=new Font("Segoe UI Semibold",11),Title=new Font("Segoe UI Semibold",17);
    readonly NumericUpDown[] controls=new NumericUpDown[7];
    readonly Button fit=new Button(),heat=new Button(),plasma=new Button(),transistor=new Button();
    readonly Decay decay=new Decay("density"),high=new Decay("high");
    readonly Figure plot=new Figure();
    readonly Panel input=new Panel(),experiments=new Panel();
    readonly Panel devices=new Panel();
    readonly ComboBox deviceChoice=new ComboBox(),sweep=new ComboBox(),viewMode=new ComboBox();
    readonly Label properties=new Label();
    readonly List<Dictionary<string,string>> iv=Model.Read("iv");
    readonly string[] ids={"mos1550","mosVolume","mosInterface"};
    readonly ComboBox selected=new ComboBox();
    readonly CheckBox entire=new CheckBox();
    readonly Label caption=new Label();
    readonly List<Dictionary<string,string>> results=Model.Read("runs");
    readonly List<Dictionary<string,string>> axes=Model.Read("depth");
    bool thermal,withDecay,ivMode;
    static Label TextAt(Control parent,string text,int x,int y,int w,int h,Font font,Color col){
        var v=new Label{Text=text,ForeColor=col,Font=font,Location=new Point(x,y),Size=new Size(w,h),TextAlign=ContentAlignment.MiddleLeft};
        parent.Controls.Add(v);return v;
    }
    static void ActionButton(Control parent,Button b,string label,int x,int y,int width,EventHandler click){
        b.Text=label;b.Font=Regular;b.SetBounds(x,y,width,36);
        b.BackColor=Teal;b.ForeColor=Color.White;b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.Cursor=Cursors.Hand;b.Click+=click;parent.Controls.Add(b);
    }
    public Studio(){
        Text="MOS Studio 2.24   /   Объёмный кремний";
        Font=Regular;BackColor=Paper;ForeColor=Ink;
        AutoScaleMode=AutoScaleMode.None;StartPosition=FormStartPosition.CenterScreen;
        ClientSize=new Size(1160,722);MinimumSize=new Size(Width,745);
        var header=new Panel{BackColor=Ink,Height=68,Width=1160,Dock=DockStyle.Top};
        Controls.Add(header);
        TextAt(header,"MOS Studio",24,9,175,46,Title,Color.White);
        ActionButton(header,new Button(),"Кислород  ·  VO₂",208,16,167,delegate{
            using(var oxygen=new OxygenLab()){oxygen.ShowDialog(this);}
        });
        ActionButton(header,new Button(),"IGBT  ·  μ",387,16,107,delegate{
            using(var power=new PowerLab()){power.ShowDialog(this);}
        });
        ActionButton(header,new Button(),"IGBT  ·  отжиг",506,16,140,delegate{
            using(var anneal=new PassivationLab()){anneal.ShowDialog(this);}
        });
        ActionButton(header,new Button(),"Монте-Карло",658,16,146,delegate{
            using(var emc=new EmcLab()){emc.ShowDialog(this);}
        });
        ActionButton(header,new Button(),"Сравнить пучки",948,16,188,delegate{
            using(var comparison=new CompareLab()){comparison.ShowDialog(this);}
        });
        ActionButton(header,new Button(),"МОП  ·  2D",816,16,120,delegate{
            using(var mos=new MosLab()){mos.ShowDialog(this);}
        });
        ActionButton(this,fit,"Порог записи",24,88,148,delegate{Switch(false);});
        ActionButton(this,heat,"Нагрев по глубине",180,88,173,delegate{Switch(true);});
        ActionButton(this,plasma,"Распад плазмы",361,88,149,delegate{Switch(false,true);});
        ActionButton(this,transistor,"МОП  ·  ВАХ",518,88,119,delegate{Switch(false,false,true);});
        ActionButton(this,new Button(),"Накопление дефектов",645,88,193,delegate{
            using(var train=new Incubation()){train.ShowDialog(this);}
        });
        ActionButton(this,new Button(),"Экранирование",846,88,140,delegate{
            using(var optics=new Plasma()){optics.ShowDialog(this);}
        });
        ActionButton(this,new Button(),"Экспорт CSV",993,88,143,Export);
        Controls[Controls.Count-1].Anchor=AnchorStyles.Top|AnchorStyles.Right;
        foreach(var panel in new[]{input,experiments,devices}){
            panel.BackColor=Color.White;panel.SetBounds(24,141,329,550);
            panel.Anchor=AnchorStyles.Top|AnchorStyles.Left|AnchorStyles.Bottom;Controls.Add(panel);
        }
        TextAt(input,"Импульсы и пороги",18,11,290,38,Bold,Ink);
        TextAt(input,"A   140 нДж   ·   200 фс",18,48,295,26,Regular,Muted);
        string[] labels={"Энергия B, нДж","Ширина B, пс","Задержка B − A, пс","Порог с A, нДж","Порог без A, нДж","Связь областей","Сдвиг нуля, пс"};
        double[] lo={0,1,-20,1,1,0,-10},hi={1600,25,20,2000,2000,1,10},inc={5,.1,.1,5,5,.05,.1};
        for(int i=0;i<7;i++){
            int y=87+49*i;
            TextAt(input,labels[i],18,y,184,30,Regular,Ink);
            var n=new NumericUpDown{Minimum=(decimal)lo[i],Maximum=(decimal)hi[i],Increment=(decimal)inc[i],
                DecimalPlaces=i==5?2:(inc[i]<1?1:0),TextAlign=HorizontalAlignment.Right};
            n.SetBounds(207,y,100,30);
            n.ValueChanged+=delegate{
                if(controls[3]!=null && controls[4]!=null && controls[3].Value>controls[4].Value){
                    if(n==controls[4])controls[3].Value=controls[4].Value;
                    else controls[4].Value=controls[3].Value;
                }
                plot.Invalidate();
            };
            controls[i]=n;input.Controls.Add(n);
        }
        ActionButton(input,new Button(),"Контроль +20 пс",18,448,148,delegate{SetValues(400,20);});
        ActionButton(input,new Button(),"Рис. 3e",174,448,133,delegate{SetValues(700,-2);});
        TextAt(input,"Пороги оценены по рис. 2b. Для рис. 3e энергия B задана по соседней панели.",18,490,297,52,Small,Muted);
        TextAt(experiments,"Расчётная серия",18,12,294,37,Bold,Ink);
        selected.SetBounds(18,64,293,28);selected.DropDownStyle=ComboBoxStyle.DropDownList;
        selected.SelectedIndexChanged+=delegate{Choose();};experiments.Controls.Add(selected);
        caption.SetBounds(18,107,297,309);caption.Font=Regular;caption.ForeColor=Ink;experiments.Controls.Add(caption);
        entire.Text="Вся глубина от поверхности";entire.SetBounds(18,368,293,33);
        entire.CheckedChanged+=delegate{plot.Invalidate();};experiments.Controls.Add(entire);
        ActionButton(experiments,new Button(),"Открыть расчёт из view.csv",18,414,293,Import);
        TextAt(experiments,"Для своих параметров используйте команду field. Здесь показаны готовые профили максимумов за всё время.",18,466,295,72,Small,Muted);
        foreach(var r in results)selected.Items.Add(r["name"]);
        TextAt(devices,"МОП-транзистор",18,12,294,37,Bold,Ink);
        deviceChoice.Items.AddRange(new[]{"КНИ · 35 пДж","Объёмный Si · 150 пДж","Заряд на границе Si / оксид"});
        sweep.Items.AddRange(new[]{"Передаточная характеристика","Выходная характеристика"});
        viewMode.Items.AddRange(new[]{"Ток стока, мА","Изменение тока, мкА"});
        int next=58;
        foreach(var list in new[]{deviceChoice,sweep,viewMode}){
            list.SetBounds(18,next,293,28);next+=41;list.DropDownStyle=ComboBoxStyle.DropDownList;
            list.SelectedIndex=0;list.SelectedIndexChanged+=delegate{plot.Invalidate();};devices.Controls.Add(list);
        }
        deviceChoice.SelectedIndex=1;
        properties.SetBounds(18,193,296,235);properties.Font=Regular;properties.ForeColor=Ink;devices.Controls.Add(properties);
        TextAt(devices,"Три независимых примера. Для объёмного Si выход центров задан как гипотеза. Эти кривые не получены пересчётом опыта Wang.",18,414,295,115,Small,Muted);
        plot.SetBounds(371,141,765,550);
        plot.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom|AnchorStyles.Right;
        plot.Paint+=Draw;Controls.Add(plot);
        selected.SelectedIndex=Math.Max(0,selected.Items.IndexOf("closedJoint"));
        SetValues(700,-2);Switch(false);
    }
    void Switch(bool thermalMode,bool memory=false,bool device=false){
        ivMode=device;devices.Visible=device;transistor.BackColor=device?Teal:Muted;
        thermal=thermalMode;experiments.Visible=thermal;input.Visible=!thermal&&!device;
        withDecay=memory;
        if(memory)controls[1].Value=10;
        controls[1].Enabled=!memory;
        plasma.BackColor=memory?Teal:Muted;
        fit.BackColor=thermal||memory||device?Muted:Teal;heat.BackColor=thermal?Teal:Muted;plot.Invalidate();
    }
    void SetValues(int e,int t){
        int[] v={e,10,t,345,625,0,0};
        for(int i=0;i<v.Length;i++)controls[i].Value=v[i];
    }
    double V(int i){return (double)controls[i].Value;}
    double[] Scores(double t){
        return withDecay?decay.Sites(t+V(6),V(0),V(3),V(4),V(5),high):Model.Sites(t,V(0),V(1),V(3),V(4),V(5),V(6));
    }
    Dictionary<string,string> Run {get{return results[selected.SelectedIndex];}}
    IEnumerable<Dictionary<string,string>> Current {get{return axes.Where(row=>row["name"]==Run["name"]);}}
    void Import(object sender,EventArgs args){
        using(var dialog=new OpenFileDialog{FileName="view.csv",Filter="CSV|*.csv"}){
            if(dialog.ShowDialog()!=DialogResult.OK)return;
            try{
                string id="Профиль "+(results.Count+1);
                var rows=Model.Import(dialog.FileName,id);
                axes.AddRange(rows);results.Add(rows[0]);selected.Items.Add(id);selected.SelectedItem=id;
            }catch(Exception e){MessageBox.Show(this,e.Message,"Ошибка профиля");}
        }
    }
    void Choose(){
        var r=Run;
        string kind=r["bidirectional"]=="0"?"Прямая волна":r["selfConsistent"]=="1"?"Две волны, совместная итерация":"Две волны, предиктор";
        caption.Text=kind+"\n\nA   "+r["A"]+" нДж   ·   "+r["fs"]+" фс\nB   "+r["B"]+" нДж   ·   "+r["ps"]+" пс\nΔt   "+r["delay"]+" пс\n\nСетка   "+r["nz"]+" × "+r["nr"]+"   ·   "+r["steps"]+" шагов\nОкно   0 – "+r["end"]+" мкм\n\nПоглощено   "+Model.Number(r,"absorbed_nJ").ToString("F2")+" нДж\nДоля порога плавления   "+Model.Number(r,"Hratio").ToString("P2")+"\nОшибка баланса   "+Model.Number(r,"balance").ToString("E1");
        plot.Invalidate();
    }
    static void Write(Graphics g,string s,Font font,Color color,float x,float y){
        using(var b=new SolidBrush(color))g.DrawString(s,font,b,x,y);
    }
    List<Dictionary<string,string>> Curve(){
        return iv.Where(r=>r["name"]==ids[deviceChoice.SelectedIndex]&&r["kind"]==(sweep.SelectedIndex==0?"transfer":"out")).ToList();
    }
    void DrawDevice(Graphics g){
        var points=Curve();var r=points[0];bool diff=viewMode.SelectedIndex==1,gate=sweep.SelectedIndex==0;
        Func<string,double> num=k=>Model.Number(r,k);
        properties.Text=(gate?"VDS   "+num("vd"):"VGS   "+num("vg"))+" В\n\nПорог, В\n"+num("VT0_V").ToString("F6")+"   →   "+num("VT1_V").ToString("F6")+
          "\n\nПодвижность, см²/(В·с)\n"+num("mu0").ToString("F2")+"   →   "+num("mu1").ToString("F2")+
          (num("energy_nJ")>0?"\n\nДлительность   "+num("width_ps")+" пс\nПик отклика   "+num("peak_ps").ToString("F4")+" пс":"\n\nБез лазерного импульса");
        double x0=num("x"),x1=Model.Number(points.Last(),"x");
        string[] fields=diff?new[]{"photo","delta"}:new[]{"before","during","after"};
        double scale=diff?1000:1;
        var vals=fields.Select(k=>points.Select(p=>Model.Number(p,k)*scale).ToArray()).ToArray();
        double ymin=Math.Min(0,vals.Min(line=>line.Min())),ymax=Math.Max(0,vals.Max(line=>line.Max()));
        if(ymin==ymax)ymax=ymin+1;
        int w=plot.Width,h=plot.Height,left=94,right=w-28,top=119,bottom=h-126;
        Func<double,float> xmap=x=>(float)(left+(right-left)*(x-x0)/(x1-x0));
        Func<double,float> ymap=y=>(float)(bottom-(bottom-top)*(y-ymin)/(ymax-ymin));
        Write(g,gate?"Ток стока и напряжение затвора":"Выходная характеристика",Title,Ink,22,17);
        Write(g,diff?"Изменение, мкА":"Ток, мА",Regular,Muted,25,75);
        Color[] colors=diff?new[]{Orange,Teal}:new[]{Ink,Orange,Teal};
        string[] labels=diff?new[]{"На пике","После"}:new[]{"До","На пике","После"};
        using(var grid=new Pen(Color.FromArgb(220,230,232))){
            for(int i=0;i<=6;i++){
                double y=ymin+(ymax-ymin)*i/6,x=x0+(x1-x0)*i/6;
                g.DrawLine(grid,left,ymap(y),right,ymap(y));g.DrawLine(grid,xmap(x),top,xmap(x),bottom);
                Write(g,y.ToString("0.####"),Small,Muted,17,ymap(y)-9);
                Write(g,x.ToString("0.##"),Small,Muted,xmap(x)-13,bottom+9);
            }
        }
        for(int i=0;i<fields.Length;i++){
            Write(g,labels[i],Regular,colors[i],w-330+101*i,75);
            using(var pen=new Pen(colors[i],i==0?3.5f:2.1f)){
                if(i==fields.Length-1)pen.DashStyle=DashStyle.Dash;
                g.DrawLines(pen,points.Select((p,j)=>new PointF(xmap(Model.Number(p,"x")),ymap(vals[i][j]))).ToArray());
            }
        }
        Write(g,gate?"Напряжение затвора, В":"Напряжение стока, В",Regular,Muted,w/2-75,bottom+33);
        Write(g,"Сдвиг порога   "+((num("VT1_V")-num("VT0_V"))*1000).ToString("F4")+" мВ",Bold,Ink,23,h-63);
        Write(g,"Опыт   "+r["name"]+"   ·   "+points.Count+" точка   ·   изменение относительно исходной ВАХ",Small,Muted,24,h-33);
    }
    void Draw(object sender,PaintEventArgs e){
        Graphics g=e.Graphics;g.SmoothingMode=SmoothingMode.AntiAlias;
        if(ivMode){DrawDevice(g);return;}
        int w=plot.Width,h=plot.Height,left=71,top=119,right=w-35,bottom=h-126;
        bool full=thermal&&(entire.Checked||Model.Number(Run,"zT_um")<250||Model.Number(Run,"zT_um")>380);
        double low=thermal?(full?0:250):-20,high=thermal?Math.Min(full?550:380,Model.Number(Run,"end")):20;
        var xs=new List<double>();var a=new List<double>();var b=new List<double>();
        if(thermal){
            foreach(var r in Current){
                double z=Model.Number(r,"z_um");
                if(z<low||z>high)continue;
                xs.Add(z);a.Add(Model.Number(r,"T_K"));b.Add(Model.Number(r,"onAxis_K"));
            }
        }else for(int i=-400;i<=400;i++){
            double t=i*.05;var s=Scores(t);xs.Add(t);a.Add(s[0]);b.Add(s[1]);
        }
        double min=thermal?300:0,maximum=Math.Max(a.Max(),b.Max());
        double max=thermal?min+Math.Max(20,Math.Ceiling((maximum-min)/20)*20):Math.Max(1.25,Math.Ceiling(maximum*4)*.25);
        Func<double,float> xmap=x=>(float)(left+(right-left)*(x-low)/(high-low));
        Func<double,float> ymap=y=>(float)(bottom-(bottom-top)*(y-min)/(max-min));
        string title=thermal?"Нагрев решётки":withDecay?"Перекрытие с затухающей плазмой":"Модификация в двух областях";
        Write(g,title,Title,Ink,22,17);
        Write(g,thermal?"Температура, К":"Отношение к порогу",Regular,Muted,25,75);
        Write(g,thermal?"Максимум по r":"Без затравки",Regular,Teal,w-353,75);
        Write(g,thermal?"На оси":"С затравкой",Regular,Orange,w-165,75);
        if(!thermal){
            using(var shade=new SolidBrush(Color.FromArgb(220,242,235))){
                for(int i=0;i<xs.Count-1;i++)if(Math.Max(a[i],b[i])<1)
                    g.FillRectangle(shade,xmap(xs[i]),top,xmap(xs[i+1])-xmap(xs[i])+1,bottom-top);
            }
        }
        using(var grid=new Pen(Color.FromArgb(220,230,232))){
            for(int i=0;i<=5;i++){
                double y=min+(max-min)*i/5;
                g.DrawLine(grid,left,ymap(y),right,ymap(y));
                Write(g,y.ToString(thermal?"0":"0.##"),Small,Muted,20,ymap(y)-9);
            }
            for(int i=0;i<=8;i++){
                double x=low+(high-low)*i/8;
                g.DrawLine(grid,xmap(x),top,xmap(x),bottom);
                Write(g,x.ToString("0.#"),Small,Muted,xmap(x)-14,bottom+9);
            }
        }
        if(!thermal)using(var mark=new Pen(Ink,1.3f)){
            mark.DashStyle=DashStyle.Dash;g.DrawLine(mark,left,ymap(1),right,ymap(1));
        }
        using(var pa=new Pen(Teal,3.8f))using(var pb=new Pen(Orange,2.1f)){
            if(thermal)pb.DashStyle=DashStyle.Dash;
            g.DrawLines(pa,xs.Select((x,i)=>new PointF(xmap(x),ymap(a[i]))).ToArray());
            g.DrawLines(pb,xs.Select((x,i)=>new PointF(xmap(x),ymap(b[i]))).ToArray());
        }
        double target=thermal?Model.Number(Run,"zT_um"):V(2);
        double score=thermal?Model.Number(Run,"Tmax_K"):Scores(target).Max();
        if(target>=low&&target<=high){
            using(var pen=new Pen(Ink,1))g.DrawLine(pen,xmap(target),top,xmap(target),bottom);
            using(var brush=new SolidBrush(Ink))g.FillEllipse(brush,xmap(target)-5,ymap(score)-5,10,10);
        }
        Write(g,thermal?"Глубина от поверхности, мкм":"Задержка B − A, пс",Regular,Muted,w/2-79,bottom+33);
        string result=thermal?score.ToString("F2")+" К   ·   "+target.ToString("F2")+" мкм":
          (score>=1?"Порог достигнут":"Ниже порога")+"   ·   "+score.ToString("F3")+"   ·   "+target.ToString("F1")+" пс";
        Write(g,result,Bold,Ink,23,h-63);
        bool clipped=thermal&&Model.Number(Run,"edgeRatio")>.8;
        Write(g,clipped?"Максимум у края. Расширьте окно и повторите расчёт.":thermal?"Пик нагрева и остаточная модификация — разные наблюдаемые величины.":withDecay?
            "Отклик при 400 и 700 нДж. Между ними линейная интерполяция, за пределами крайний профиль.":
            "Заливка отмечает область ниже обоих порогов. Это эмпирическая модель.",Small,clipped?Orange:Muted,24,h-33);
    }
    string Csv(){
        var sb=new StringBuilder();var ci=CultureInfo.InvariantCulture;
        if(ivMode){
            var data=Curve();var keys=data[0].Keys.ToArray();
            sb.AppendLine(String.Join(",",keys));
            foreach(var row in data)sb.AppendLine(String.Join(",",keys.Select(k=>row[k])));
        }else if(thermal){
            string[] keys={"z_um","dz_um","T_K","onAxis_K","H_J_cm3","dose_J_cm3","axisDose_J_cm3"};
            sb.AppendLine(String.Join(",",keys));
            foreach(var row in Current)sb.AppendLine(String.Join(",",keys.Select(k=>row[k])));
        }else{
            sb.AppendLine("delay_ps,bare,seed,record,B_nJ,width_ps,seed_nJ,bare_nJ,mix,shift_ps,decay");
            for(int i=-400;i<=400;i++){
                double t=i/20.0;var s=Scores(t);
                sb.AppendLine(String.Format(ci,"{0},{1:R},{2:R},{3},{4},{5},{6},{7},{8},{9},{10}",t,s[0],s[1],s.Max()>=1?1:0,V(0),V(1),V(3),V(4),V(5),V(6),withDecay?1:0));
            }
        }
        return sb.ToString();
    }
    void Export(object sender,EventArgs args){
        using(var dialog=new SaveFileDialog{FileName=thermal?Run["name"]+".csv":ivMode?"iv.csv":"record.csv",Filter="CSV|*.csv"}){
            if(dialog.ShowDialog()!=DialogResult.OK)return;
            try{File.WriteAllText(dialog.FileName,Csv(),new UTF8Encoding(true));}
            catch(Exception e){MessageBox.Show(this,e.Message,"Ошибка записи");}
        }
    }
    public void Verify(string folder){
        ShowInTaskbar=false;Opacity=0;Show();PerformLayout();
        if(Scores(-4).Max()>=1||Scores(-2).Max()>=1||Scores(0).Max()<1||
           Scores(-10).Max()<1||Scores(10).Max()<1)throw new InvalidDataException("record");
        SetValues(400,20);
        if(Scores(20).Max()<1)throw new InvalidDataException("control");
        SetValues(700,-2);
        Directory.CreateDirectory(folder);
        using(var train=new Incubation()){train.Verify(folder);}
        using(var optics=new Plasma()){optics.Verify(folder);}
        using(var mos=new MosLab()){mos.Verify(folder);}
        using(var emc=new EmcLab()){emc.Verify(folder);}
        using(var anneal=new PassivationLab()){anneal.Verify(folder,false);}
        using(var comparison=new CompareLab()){comparison.Verify(folder,false);}
        using(var oxygen=new OxygenLab()){oxygen.Verify(folder,false);}
        foreach(string value in new[]{"record","depth","memory","iv"}){
            Switch(value=="depth",value=="memory",value=="iv");
            Refresh();
            string dest=Path.Combine(folder,value);
            File.WriteAllText(dest+".csv",Csv());
            using(var image=new Bitmap(Width,Height)){
                DrawToBitmap(image,new Rectangle(0,0,Width,Height));image.Save(dest+".png",ImageFormat.Png);
            }
        }
        foreach(var row in results){
            selected.SelectedItem=row["name"];
            if(Current.Count()!=Int32.Parse(row["nz"]))throw new InvalidDataException("profile");
        }
        Switch(true);entire.Checked=true;plot.Refresh();
        string sample=Path.Combine(folder,"view.csv");
        if(File.Exists(sample)){
            var profile=Model.Import(sample,"import");
            axes.AddRange(profile);results.Add(profile[0]);selected.Items.Add("import");selected.SelectedItem="import";
            plot.Refresh();File.WriteAllText(Path.Combine(folder,"import.csv"),Csv());
        }
        Switch(false,false,true);
        for(int i=0;i<3;i++)for(int j=0;j<2;j++)for(int k=0;k<2;k++){
            deviceChoice.SelectedIndex=i;sweep.SelectedIndex=j;viewMode.SelectedIndex=k;
            if(Curve().Count!=61)throw new InvalidDataException("IV size");
            plot.Refresh();
        }
    }
    [STAThread] static int Main(string[] args){
        CultureInfo.CurrentCulture=CultureInfo.GetCultureInfo("ru-RU");
        Application.EnableVisualStyles();
        Application.SetCompatibleTextRenderingDefault(false);
        try{
            if(args.Length==1&&args[0]=="--oxygen"){
                using(var lab=new OxygenLab())Application.Run(lab);
                return 0;
            }
            if(args.Length==2&&args[0]=="--verify-oxygen"){
                using(var lab=new OxygenLab())lab.Verify(args[1],true);
                return 0;
            }
            if(args.Length==1&&args[0]=="--compare"){
                using(var lab=new CompareLab())Application.Run(lab);
                return 0;
            }
            if(args.Length==2&&args[0]=="--verify-compare"){
                using(var lab=new CompareLab())lab.Verify(args[1],true);
                return 0;
            }
            if(args.Length==1&&args[0]=="--anneal"){
                using(var lab=new PassivationLab())Application.Run(lab);
                return 0;
            }
            if(args.Length==2&&args[0]=="--verify-anneal"){
                using(var lab=new PassivationLab())lab.Verify(args[1],true);
                return 0;
            }
            if(args.Length==1&&args[0]=="--igbt"){
                using(var lab=new PowerLab())Application.Run(lab);
                return 0;
            }
            if(args.Length==2&&args[0]=="--verify-igbt"){
                using(var lab=new PowerLab())lab.Verify(args[1]);
                return 0;
            }
            if(args.Length==1&&args[0]=="--emc"){
                using(var lab=new EmcLab())Application.Run(lab);
                return 0;
            }
            if(args.Length==2&&args[0]=="--verify-emc"){
                using(var lab=new EmcLab())lab.Verify(args[1]);
                return 0;
            }
            if(args.Length==1&&args[0]=="--mos"){
                using(var lab=new MosLab())Application.Run(lab);
                return 0;
            }
            using(var view=new Studio()){
                if(args.Length==2&&args[0]=="--verify")view.Verify(args[1]);
                else Application.Run(view);
            }
            return 0;
        }catch(Exception e){
            if(args.Length==2&&args[0].StartsWith("--verify",StringComparison.Ordinal)){
                try {
                    Directory.CreateDirectory(args[1]);
                    File.WriteAllText(Path.Combine(args[1],"error.txt"),e.ToString());
                } catch(IOException){} catch(UnauthorizedAccessException){}
            }
            else MessageBox.Show(e.Message,"MOS Studio");
            return 1;
        }
    }
}
}
