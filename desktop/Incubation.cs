// Standalone Windows view. Pump fields from the two-way solver. The
// point-centre map is evaluated on demand without launching a process.
using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Drawing;
using System.Drawing.Imaging;
using System.Drawing.Drawing2D;
using System.Collections.Generic;
using System.Globalization;
using System.Windows.Forms;
using Row=System.Collections.Generic.Dictionary<string,string>;

namespace MosStudio {
sealed class Incubation:Form {
    const double Atoms=2329/.0280855*6.02214076e23*1e-6;
    const double Charge=1.602176634e-19;
    const double KB=1.380649e-23/Charge;
    const double Freq=52000.0*299792458;
    readonly List<Row> runs=Model.Read("exposure"),layers=Model.Read("layers"),obs=Model.Read("observations");
    readonly ComboBox sample=new ComboBox(),mode=new ComboBox();
    readonly NumericUpDown[] pars=new NumericUpDown[5];
    readonly Label summary=new Label(),indicator=new Label();
    readonly Figure plot=new Figure();
    readonly Color ink=Color.FromArgb(21,46,62),teal=Color.FromArgb(0,116,111),orange=Color.FromArgb(183,79,23);
    readonly Font heading=new Font("Segoe UI Semibold",16),small=new Font("Segoe UI",9),bold=new Font("Segoe UI Semibold",11);
    readonly List<double> x=new List<double>(),y=new List<double>(),observed=new List<double>();
    double scale=1;
    string title,axis,unit,note;
    Row Run {get{return runs[sample.SelectedIndex];}}
    double V(int k){return (double)pars[k].Value;}
    double Number(string key){return Model.Number(Run,key);}
    static double OneMinusExp(double x){
        return x<1e-4?x*(1-x*(.5-x*(1.0/6-x/24))):1-Math.Exp(-x);
    }
    double Loss {get{return Freq/V(1)*Math.Exp(-V(4)/(KB*300));}}
    double Centres(double dose,double pulses){
        double g=V(2)*dose/(V(3)*Charge*Atoms),rate=Loss+g;
        if(g==0)return 0;
        return Atoms*OneMinusExp(g)*OneMinusExp(rate*pulses)/OneMinusExp(rate);
    }
    Label Caption(string text,int left,int top,int width,int h,Font font){
        var label=new Label{Text=text,ForeColor=ink,Font=font,TextAlign=ContentAlignment.MiddleLeft};
        label.SetBounds(left,top,width,h);Controls.Add(label);return label;
    }
    void Choice(ComboBox c,int x0,int y0,int width){
        c.DropDownStyle=ComboBoxStyle.DropDownList;c.SetBounds(x0,y0,width,30);
        c.SelectedIndex=0;c.SelectedIndexChanged+=delegate{UpdateCurve();};Controls.Add(c);
    }
    void ButtonAt(string name,int x0,int y0,int width,EventHandler click){
        var b=new Button{Text=name,BackColor=teal,ForeColor=Color.White,FlatStyle=FlatStyle.Flat};
        b.FlatAppearance.BorderSize=0;b.SetBounds(x0,y0,width,37);b.Click+=click;Controls.Add(b);
    }
    public Incubation(){
        Text="MOS Studio 2.17   /   Память материала";
        AutoScaleMode=AutoScaleMode.None;StartPosition=FormStartPosition.CenterParent;
        Font=new Font("Segoe UI",10);ClientSize=new Size(1110,678);
        FormBorderStyle=FormBorderStyle.FixedSingle;MaximizeBox=false;
        BackColor=Color.FromArgb(241,246,247);
        var banner=Caption("    Накопление дефектов в Si",0,0,1110,62,heading);
        banner.BackColor=ink;banner.ForeColor=Color.White;
        ButtonAt("Экспорт CSV",947,12,140,Export);
        Controls[Controls.Count-1].BringToFront();
        Caption("Условия облучения",24,75,320,31,bold);
        foreach(var v in runs){
            string dt=Model.Number(v,"delay_ps").ToString("+0;-0;0");
            sample.Items.Add(v["name"]+"   ·   "+v["A_nJ"]+" / "+v["B_nJ"]+" нДж"+
                (v["A_nJ"]=="0"||v["B_nJ"]=="0"?"":"    "+dt+" пс"));
        }
        Choice(sample,24,112,315);
        string[] labels={"Число пар","Частота, Гц","Доля энергии η","Энергия центра, эВ","Барьер отжига, эВ"};
        decimal[] mins={1,1,0,1,0},maxs={1000000,10000,.01m,20,4};
        decimal[] defaults={100,1000,.0001m,5,.9m},steps={10,100,.00001m,.1m,.01m};
        int[] digits={0,0,6,2,2};
        for(int i=0;i<5;i++){
            int t=160+43*i;
            Caption(labels[i],24,t,178,28,Font);
            var n=new NumericUpDown{Minimum=mins[i],Maximum=maxs[i],DecimalPlaces=digits[i],
                Increment=steps[i],Value=defaults[i],TextAlign=HorizontalAlignment.Right};
            n.SetBounds(202,t,137,28);pars[i]=n;Controls.Add(n);
            n.ValueChanged+=delegate{UpdateCurve();};
        }
        ButtonAt("Долгая память",24,384,153,delegate{pars[4].Value=.9m;});
        ButtonAt("Быстрый отжиг",186,384,153,delegate{pars[4].Value=.55m;});
        summary.Font=Font;summary.ForeColor=ink;summary.SetBounds(24,440,320,151);Controls.Add(summary);
        Caption("Параметры образования центров заданы как гипотеза. Абсолютная концентрация требует измерений. Центры и аморфная фаза различаются.",24,578,315,88,small);
        mode.Items.AddRange(new[]{"Число пар и сохранение центров","Глубина и максимум по радиусу",
            "Задержка при энергии B = 700 нДж","Wang, рис. 4b · нормировка рассеяния"});
        Choice(mode,365,83,435);
        indicator.SetBounds(812,79,276,36);indicator.ForeColor=teal;indicator.Font=bold;
        indicator.TextAlign=ContentAlignment.MiddleRight;Controls.Add(indicator);
        plot.SetBounds(365,132,722,519);plot.Paint+=PaintCurve;Controls.Add(plot);
        UpdateCurve();
    }
    void Add(double xv,double yv){x.Add(xv);y.Add(yv);}
    void UpdateCurve(){
        x.Clear();y.Clear();observed.Clear();scale=1;
        double dose=Number("dose_J_cm3"),density=Centres(dose,V(0));
        bool scan=mode.SelectedIndex==2,comparison=mode.SelectedIndex==3;
        sample.Enabled=!scan&&!comparison;pars[0].Enabled=!comparison;
        string meta="Поглощение    "+Number("absorbed_nJ").ToString("F2")+" нДж\nДоля от Hпл    "+Number("hRatio").ToString("P2")+
            "\nДоля от Nкр    "+Number("ratioLow").ToString("P2")+"\nПик нагрева    "+Number("zH_um").ToString("F2")+" мкм";
        summary.Text=(scan?"Серия из 11 задержек, шаг 2 пс\nA = 140 нДж, B = 700 нДж":
            comparison?"Фиксированы 140 / 400 нДж и +20 пс\nВторой импульс 10 пс, 9 измерений":meta)+
            (scan||comparison?"\n":"\nγ = "+Number("gammaPair").ToString("0.#E+0")+" см³/с")+"\nСохранность за период    "+Math.Exp(-Loss).ToString("P3")+
            "\nNкр = 2,6 · 10²¹ см⁻³";
        indicator.Text=density.ToString("0.000E+0")+" см⁻³";
        axis="Число лазерных пар";unit="Концентрация центров, см⁻³";
        if(scan){
            title="Отклик при перекрытии";axis="Задержка B − A, пс";
            foreach(var v in runs.Where(q=>q["name"].StartsWith("site")).OrderBy(q=>Model.Number(q,"delay_ps")))
                Add(Model.Number(v,"delay_ps"),Centres(Model.Number(v,"dose_J_cm3"),V(0)));
            indicator.Text=y.Min()==y.Max()?"Одинаковый отклик":"Минимум при "+x[y.IndexOf(y.Min())].ToString("+0;-0;0")+" пс";
            note="Рассчитаны точечные центры. Оптический порог видимости здесь не применяется.";
        }else if(comparison){
            title="Сравнение с рассеянием";unit="Интенсивность, отн. ед.";
            double d=Model.Number(runs.First(v=>v["name"]=="positive"),"dose_J_cm3");
            double sum=0,squares=0;
            foreach(var r in obs){
                double m=Model.Number(r,"count"),calc=Centres(d,m),value=Model.Number(r,"signal");
                observed.Add(value);Add(m,calc);sum+=calc*value;squares+=calc*calc;
            }
            double factor=squares>0?sum/squares:0,error=0,all=0,avg=observed.Average();
            for(int i=0;i<y.Count;i++){y[i]*=factor;error+=Math.Pow(y[i]-observed[i],2);all+=Math.Pow(observed[i]-avg,2);}
            indicator.Text=squares>0?"R² = "+(1-error/all).ToString("F4"):"Источник отключён";
            note="Точки оцифрованы с рис. 4b. Один масштаб подобран по всем точкам. Сравнивается форма.";
        }else if(mode.SelectedIndex==1){
            title="Глубина залегания";axis="Глубина в кремнии, мкм";
            foreach(var v in layers.Where(q=>q["name"]==Run["name"]))
                Add(Model.Number(v,"z_um"),Centres(Model.Number(v,"dose_J_cm3"),V(0)));
            note="Показан максимум по радиусу для каждого слоя. Отжиг между парами рассчитан при 300 К.";
        }else{
            title="Накопление между парами";
            var counts=new SortedSet<int>();
            for(int i=0;i<=300;i++)counts.Add((int)Math.Round(V(0)*i/300));
            foreach(int count in counts)Add(count,Centres(dose,count));
            note="Состояние сразу после каждой пары. Поглощение и температура фона одинаковы во всех циклах.";
        }
        if(!comparison&&y.Max()>0){
            int exponent=(int)Math.Floor(Math.Log10(y.Max()));
            string power=new string(exponent.ToString(CultureInfo.InvariantCulture).Select(c=>c=='-'?'⁻':"⁰¹²³⁴⁵⁶⁷⁸⁹"[c-'0']).ToArray());
            scale=Math.Pow(10,exponent);unit="Концентрация центров, 10"+power+" см⁻³";
        }
        plot.Invalidate();
    }
    void PaintCurve(object sender,PaintEventArgs e){
        if(!x.Any())return;
        var g=e.Graphics;g.SmoothingMode=SmoothingMode.AntiAlias;
        using(var text=new SolidBrush(ink))using(var line=new Pen(teal,3))
        using(var grid=new Pen(Color.FromArgb(220,230,232)))using(var dot=new SolidBrush(orange)){
            g.DrawString(title,heading,text,20,16);g.DrawString(unit,Font,text,22,61);
            double min=x.Min(),max=Math.Max(min+1,x.Max()),top=observed.Any()?1:Math.Max(1,1.08*y.Max()/scale);
            Func<double,float> X=v=>70+(float)(618*(v-min)/(max-min));
            Func<double,float> Y=v=>399-(float)(299*v/scale/top);
            for(int i=0;i<=5;i++){
                double v=min+(max-min)*i/5,z=top*scale*i/5;
                g.DrawLine(grid,70,Y(z),688,Y(z));g.DrawLine(grid,X(v),100,X(v),399);
                g.DrawString((z/scale).ToString("0.##"),small,text,18,Y(z)-8);
                g.DrawString(v.ToString("0.#"),small,text,X(v)-14,410);
            }
            if(x.Count>1)g.DrawLines(line,x.Select((v,i)=>new PointF(X(v),Y(y[i]))).ToArray());
            for(int i=0;i<observed.Count;i++)g.FillEllipse(dot,X(x[i])-5,Y(observed[i])-5,10,10);
            g.DrawString(axis,Font,text,270,440);
            g.DrawString(note,small,text,new RectangleF(22,477,682,42));
        }
    }
    string Csv(){
        var ci=CultureInfo.InvariantCulture;int m=mode.SelectedIndex;
        var header=new[]{"pairs","z_um","delay_ps","pairs"}[m];
        var sb=new StringBuilder(header+(m==3?",normalized,observed":",centres_cm3")+",sample,Hz,eta,cost_eV,barrier_eV,train_size\n");
        for(int i=0;i<x.Count;i++){
            sb.AppendFormat(ci,"{0:R},{1:R}",x[i],y[i]);
            if(m==3)sb.AppendFormat(ci,",{0:R}",observed[i]);
            sb.AppendFormat(ci,",{0},{1},{2},{3},{4},{5}\n",m==3?"positive":m==2?"scan":Run["name"],V(1),V(2),V(3),V(4),m==3?x[i]:m==0?x[i]:V(0));
        }
        return sb.ToString();
    }
    void Export(object sender,EventArgs args){
        using(var d=new SaveFileDialog{FileName="train.csv",Filter="CSV|*.csv"}){
            if(d.ShowDialog()!=DialogResult.OK)return;
            try{File.WriteAllText(d.FileName,Csv(),new UTF8Encoding(true));}
            catch(Exception err){MessageBox.Show(this,err.Message,"Ошибка записи");}
        }
    }
    public void Verify(string folder){
        ShowInTaskbar=false;Opacity=0;Show();PerformLayout();
        string[] names={"train","layer","delays","scatter"};
        for(int i=0;i<4;i++){
            mode.SelectedIndex=i;Refresh();var name=Path.Combine(folder,names[i]);
            File.WriteAllText(name+".csv",Csv());
            using(var bmp=new Bitmap(Width,Height)){
                DrawToBitmap(bmp,new Rectangle(0,0,Width,Height));bmp.Save(name+".png",ImageFormat.Png);
            }
        }
        mode.SelectedIndex=0;pars[4].Value=.55m;
        if(y.Last()>y[1]*1.01)throw new InvalidDataException("Short-lived centres");
        pars[2].Value=0;
        if(y.Max()!=0)throw new InvalidDataException("Nonzero generation at zero yield");
        mode.SelectedIndex=2;
        if(indicator.Text!="Одинаковый отклик")throw new InvalidDataException("Spurious minimum at zero yield");
    }
}}
