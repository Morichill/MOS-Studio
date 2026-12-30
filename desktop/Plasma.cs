// Density-dependent optics and precomputed two-way plasma comparisons.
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
sealed class Plasma:Form {
    readonly List<Row> bands=Model.Read("bands36"),study=Model.Read("runs36"),depth=Model.Read("depth36");
    readonly ComboBox comparison=new ComboBox();
    readonly ComboBox fit=new ComboBox();
    readonly List<Row> decay=Model.Read("s4curve"),scores=Model.Read("s4fit");
    readonly string[] fitted={"wang","blend","low","high","auger","fit2","fit3"};
    readonly string[] variants={"old","noGap","noPauli","noImpact","wang","auger","low","high"};
    readonly string[] labels={"Версия 2.15","Без сужения щели","Без блокировки Паули","Без ионизации","Закон Wang","Только Оже","Переход при 3·10¹⁸","Переход при 3·10¹⁹"};
    readonly Label optionTitle;
    readonly List<Row> optical=Model.Read("optics"),lines=Model.Read("line35"),
        runs=Model.Read("dense"),newLayers=Model.Read("denseLayers"),
        oldLayers=Model.Read("layers"),oldRuns=Model.Read("exposure");
    readonly ComboBox view=new ComboBox(),mode=new ComboBox(),pupil=new ComboBox();
    readonly NumericUpDown density=new NumericUpDown(),length=new NumericUpDown();
    readonly Figure plot=new Figure();
    readonly Color ink=Color.FromArgb(21,46,62),teal=Color.FromArgb(0,116,111),
        orange=Color.FromArgb(177,77,24),muted=Color.FromArgb(64,91,113);
    readonly Font heading=new Font("Segoe UI Semibold",16),small=new Font("Segoe UI",9),
        bold=new Font("Segoe UI Semibold",11);
    readonly Label caption,description,readout,tag;
    readonly string[] laws={"dynamic","static","mass","drag","wang"};
    readonly double[] apertures={.4,.4,.4,.4,.4,.25,.6},offset={0,-15,-5,5,15,0,0};
    readonly List<double> x=new List<double>(),y=new List<double>(),refY=new List<double>();
    string title,unit,xName,legend1,legend2,header;
    double marker=double.NaN;
    readonly CultureInfo inv=CultureInfo.InvariantCulture;
    static double Num(Row v,string k){return Model.Number(v,k);}
    Label TextAt(string text,int left,int top,int width,int h,Font f,Color color){
        var label=new Label{Text=text,ForeColor=color,Font=f,TextAlign=ContentAlignment.MiddleLeft};
        label.SetBounds(left,top,width,h);Controls.Add(label);return label;
    }
    void SelectAt(ComboBox c,int left,int top,int width,params string[] items){
        c.DropDownStyle=ComboBoxStyle.DropDownList;c.Items.AddRange(items);c.SelectedIndex=0;
        c.SetBounds(left,top,width,31);Controls.Add(c);
        c.SelectedIndexChanged+=delegate{UpdateCurve();};
    }
    void Input(NumericUpDown c,int top,decimal lo,decimal hi,decimal value,decimal step){
        c.DecimalPlaces=2;c.Minimum=lo;c.Maximum=hi;c.Increment=step;c.Value=value;
        c.SetBounds(218,top,112,29);c.TextAlign=HorizontalAlignment.Right;Controls.Add(c);
        c.ValueChanged+=delegate{UpdateCurve();};
    }
    public Plasma(){
        Text="MOS Studio 2.16   /   Плотная плазма в Si";
        Font=new Font("Segoe UI",10);FormBorderStyle=FormBorderStyle.FixedSingle;
        StartPosition=FormStartPosition.CenterParent;AutoScaleMode=AutoScaleMode.None;
        ClientSize=new Size(1110,678);MaximizeBox=false;BackColor=Color.FromArgb(241,246,247);
        var banner=TextAt("    Оптика и кинетика плазмы в кремнии",0,0,1110,62,heading,Color.White);
        banner.BackColor=ink;
        var export=new Button{Text="Экспорт CSV",ForeColor=Color.White,BackColor=teal,FlatStyle=FlatStyle.Flat};
        export.FlatAppearance.BorderSize=0;export.SetBounds(946,12,140,37);export.Click+=Export;
        Controls.Add(export);export.BringToFront();
        TextAt("Модель плазмы",24,78,308,30,bold,ink);
        SelectAt(mode,24,115,306,"Динамическое экранирование","Статическое экранирование",
            "Только переменная масса","Только столкновения","Постоянные параметры Wang");
        TextAt("lg N, N в см⁻³",24,165,185,28,Font,ink);
        Input(density,165,16,22,20.0m,.02m);
        TextAt("Толщина слоя, мкм",24,209,189,28,Font,ink);
        Input(length,209,.01m,100,3,.1m);
        optionTitle=TextAt("Микроскоп и расфокусировка",24,260,307,27,Font,ink);
        SelectAt(comparison,24,294,306,labels);
        SelectAt(fit,24,294,306,"Закон Wang","Переход при 10¹⁹ см⁻³","Переход при 3·10¹⁸ см⁻³",
            "Переход при 3·10¹⁹ см⁻³","Только объёмный Оже","Подбор коэффициента N²","Подбор коэффициента N³");
        SelectAt(pupil,24,294,306,"NA 0,40   ·   в фокусе","NA 0,40   ·   −15 мкм","NA 0,40   ·   −5 мкм",
          "NA 0,40   ·   +5 мкм","NA 0,40   ·   +15 мкм","NA 0,25   ·   в фокусе","NA 0,60   ·   в фокусе");
        caption=TextAt("",24,351,306,29,bold,teal);
        readout=TextAt("",24,383,313,151,Font,ink);
        description=TextAt("",24,542,310,105,small,muted);
        SelectAt(view,359,79,433,"Пропускание слоя","Масса и частота столкновений",
            "Изображение зонда через 10 и 20 пс","Нагрев при +20 пс · 2.15","Задержка и накопление центров · 2.15",
            "Сужение щели и блокировка Паули","Время рекомбинации","Нагрев при +20 пс · механизмы","Подавление записи · серия задержек",
            "Распад при 11 нДж · Wang, рис. S4-1");
        tag=TextAt("",797,75,288,36,bold,teal);tag.TextAlign=ContentAlignment.MiddleRight;
        plot.SetBounds(359,129,726,519);plot.Paint+=PaintCurve;Controls.Add(plot);
        UpdateCurve();
    }
    void Add(double x0,double y0,double ref0){x.Add(x0);y.Add(y0);refY.Add(ref0);}
    void UpdateCurve(){
        x.Clear();y.Clear();refY.Clear();marker=double.NaN;
        int panel=view.SelectedIndex;
        bool optics=panel<=1;
        density.Enabled=optics||panel==5||panel==6;
        mode.Enabled=optics;length.Enabled=panel==0;pupil.Enabled=panel==2;
        comparison.Visible=panel==7;fit.Visible=panel==9;pupil.Visible=panel!=7&&panel!=9;
        optionTitle.Text=panel==9?"Закон рекомбинации":panel==7?"Сравнить полную модель с вариантом":"Микроскоп и расфокусировка";
        if(optics)Optics(panel==0);
        else if(panel==2)Camera();
        else if(panel<=4)Compare(panel==3);
        else if(panel<=6)Bands(panel==6);
        else if(panel==9)FitDecay();
        else Heating(panel==7);
        plot.Invalidate();
    }
    void FitDecay(){
        var key=fitted[fit.SelectedIndex];
        foreach(var v in decay)Add(Num(v,"time_ps"),Num(v,key),Num(v,"observed18"));
        var row=scores.First(v=>v["name"]==key);
        legend1="Расчёт";legend2="Опыт Wang";
        title="Распад плазмы при 11 нДж";xName="Время после импульса, пс";
        header="time_ps,"+key+"_1e18,observed_1e18";unit="Плотность пар, 10¹⁸ см⁻³";
        caption.Text="Сравнение с 17 точками";
        readout.Text="Ошибка RMS    "+(Num(row,"rmse18")*1e18).ToString("0.00E+0")+" см⁻³"+
          "\nγ    "+Num(row,"gamma_cm3").ToString("0.00E+0")+" см³/с"+
          "\nC    "+Num(row,"auger_cm6").ToString("0.00E+0")+" см⁶/с"+
          "\n\nРасчёт при 780 пс    "+y.Last().ToString("F3")+"\nОпыт при 780 пс    "+refY.Last().ToString("F3");
        tag.Text="Рис. S4-1   ·   50–780 пс";
        description.Text="Начало задано по точке 50 пс. Кружки сняты с графика. Модель однородная. Коэффициенты подбора по этой кривой не переносятся в полевые опыты.";
    }
    void Bands(bool lifetime){
        int selected=(int)Math.Round((density.Value-16)*50);
        marker=16+.02*selected;
        for(int i=0;i<bands.Count;i++){
            var v=bands[i];
            if(lifetime)Add(16+.02*i,Math.Log10(Num(v,"tau_ps")),Math.Log10(Num(v,"wang_ps")));
            else Add(16+.02*i,Num(v,"betaRatio"),Num(v,"unblocked"));
        }
        var row=bands[selected];
        xName="Десятичный логарифм плотности, N в см⁻³";
        title=lifetime?"Распад однородной плазмы":"Двухфотонное поглощение";
        unit=lifetime?"lg τ, время в пс":"Коэффициент относительно β₀";
        header=lifetime?"log10_N_cm3,lg_tau_ps,lg_wang_ps":"log10_N_cm3,betaRatio,unblocked";
        legend1=lifetime?"Переход к Оже":"Обе поправки";legend2=lifetime?"Закон Wang":"Только сужение щели";
        caption.Text="Состояние при lg N = "+marker.ToString("F2");
        readout.Text="Щель    "+Num(row,"gap_eV").ToString("F3")+" эВ\nСужение    "+(Num(row,"shift_eV")*1000).ToString("F1")+" мэВ"+
          "\nФактор Паули    "+Num(row,"pauli").ToString("F3")+"\nβ / β₀    "+Num(row,"betaRatio").ToString("F3")+
          "\nВремя    "+Num(row,"tau_ps").ToString("G4")+" пс\nПо Wang    "+Num(row,"wang_ps").ToString("G4")+" пс";
        tag.Text=lifetime?"Nₛ = 10¹⁹ см⁻³":"1550 нм   ·   Si";
        description.Text=lifetime?"Мгновенное время N/R без диффузии. Плотность перехода между законами распада задана как гипотеза.":"Ширина распределения 0,160 эВ. Блокировка учитывает обратные переходы. Усиление света и сужение свыше 0,4 эВ исключены.";
    }
    void Heating(bool positive){
        legend1="Все механизмы";legend2=labels[0];
        if(positive){
            int j=comparison.SelectedIndex;
            string key=variants[j];
            legend2=labels[j];
            var chosen=(j==0?newLayers:depth).Where(v=>v["name"]==(j==0?"positive":key)).ToArray();
            var full=depth.Where(v=>v["name"]=="positive").ToArray();
            for(int i=0;i<full.Length;i++){
                double z=Num(full[i],"z_um");
                if(z>=260&&z<=340)Add(z,Num(full[i],"H_J_cm3"),Num(chosen[i],"H_J_cm3"));
            }
            var row=study.First(v=>v["name"]=="positive");
            title="Нагрев вблизи фокуса";xName="Глубина в кремнии, мкм";
            header="z_um,H_full_J_cm3,H_"+key+"_J_cm3";unit="Пик энтальпии, Дж/см³";
            caption.Text="Максимумы в окне графика";
            readout.Text="Основной пик    "+y.Max().ToString("F2")+" Дж/см³\nГлубина    "+
              x[y.IndexOf(y.Max())].ToString("F1")+" мкм\nСравнение    "+refY.Max().ToString("F2")+
              " Дж/см³\nГлубина    "+x[refY.IndexOf(refY.Max())].ToString("F1")+
              " мкм\nДоля ударных пар    "+Num(row,"impactShare").ToString("P3")+
              "\nДоля до плавления    "+Num(row,"hRatio").ToString("P2");
            tag.Text="+20 пс   ·   140 и 400 нДж";
            description.Text="Профили рассчитаны заранее на одной сетке. Поменяйте вариант сравнения слева. Порог начала плавления кремния около 2981 Дж/см³.";
        }else{
            foreach(var r in study.Where(v=>v["name"].StartsWith("site")).OrderBy(v=>Num(v,"delay_ps"))){
                var previous=runs.First(v=>v["name"]==r["name"]);
                Add(Num(r,"delay_ps"),100*Num(r,"hRatio"),100*Num(previous,"hRatio"));
            }
            title="Проверка пропусков на рис. 3e";xName="Задержка B − A, пс";
            unit="Доля энтальпии начала плавления, %";header="delay_ps,full_pct,old_pct";
            caption.Text="Серия из 11 задержек";
            readout.Text="A = 140 нДж, 200 фс\nB = 700 нДж, 10 пс\n\nМинимум    "+y.Min().ToString("F2")+
              " %\nМаксимум    "+y.Max().ToString("F2")+" %";
            tag.Text="Минимум при "+x[y.IndexOf(y.Min())].ToString("+0;-0;0")+" пс";
            description.Text="Полоса отмечает положения пропусков. Энергия B принята по соседнему опыту. По высоте пика нельзя установить оптическую видимость следа.";
        }
    }
    void Optics(bool trans){
        var chosen=optical.Where(v=>v["mode"]==laws[mode.SelectedIndex]).ToArray();
        var reference=optical.Where(v=>v["mode"]=="wang").ToArray();
        var thick=(double)length.Value;
        int selected=(int)Math.Round((density.Value-16)*50);
        marker=16+.02*selected;
        double probe=Math.Exp(-Num(chosen[selected],"alpha_cm")*thick*1e-4);
        for(int i=0;i<chosen.Length;i++){
            double a=Num(chosen[i],"alpha_cm"),b=Num(reference[i],"alpha_cm");
            if(trans)Add(16+.02*i,Math.Exp(-a*thick*1e-4),Math.Exp(-b*thick*1e-4));
            else Add(16+.02*i,Num(chosen[i],"mass"),Num(chosen[i],"nu_fs"));
        }
        var p=chosen[selected];
        caption.Text="Состояние при lg N = "+marker.ToString("F2");
        readout.Text="N    "+Num(p,"density_cm3").ToString("0.000E+0")+" см⁻³\nМасса    "+Num(p,"mass").ToString("F4")+" m₀"+
          "\nЧастота    "+Num(p,"nu_fs").ToString("F4")+" фс⁻¹\nВремя    "+Num(p,"tau_fs").ToString("F3")+" фс"+
          "\nRe ε    "+Num(p,"epsRe").ToString("F3")+"       Im ε    "+Num(p,"epsIm").ToString("F3")+
          "\nПоглощение    "+Num(p,"alpha_cm").ToString("0.00E+0")+" см⁻¹";
        tag.Text=trans?"Пропускание   "+probe.ToString("P2"):"Масса   "+Num(p,"mass").ToString("F4")+" m₀";
        description.Text="Однородный слой в кремнии, 1550 нм. Шаг по lg N равен 0,02. Точка считывается из ближайшего узла. Интерференция на границах слоя здесь исключена.";
        xName="Десятичный логарифм плотности, N в см⁻³";
        title=trans?"Прохождение света через слой":"Параметры модели Друде";
        unit=trans?"Пропускание":"Масса в m₀ и частота в фс⁻¹";
        legend1=trans?"Выбранная модель":"Масса";legend2=trans?"Wang":"Частота";
        header=trans?"log10_N_cm3,transmission,wang":"log10_N_cm3,mass,nu_fs";
    }
    void Camera(){
        int k=pupil.SelectedIndex;
        var data=lines.Where(v=>Num(v,"NA")==apertures[k]&&Num(v,"offset")==offset[k]).ToArray();
        var first=data.Where(v=>Num(v,"time_ps")==10).ToArray();
        var next=data.Where(v=>Num(v,"time_ps")==20).ToArray();
        for(int i=0;i<first.Length;i++)Add(Num(first[i],"z_um"),Num(first[i],"transmission"),Num(next[i],"transmission"));
        title="Боковой зонд после A";unit="Пропускание на оси";xName="Глубина в кремнии, мкм";
        legend1="10 пс";legend2="20 пс";header="z_um,T10,T20";
        caption.Text="Минимум на оси";
        readout.Text="10 пс     "+y.Min().ToString("P2")+"     при "+x[y.IndexOf(y.Min())].ToString("F1")+" мкм"+
          "\n20 пс     "+refY.Min().ToString("P2")+"     при "+x[refY.IndexOf(refY.Min())].ToString("F1")+" мкм"+
          "\n\nA = 140 нДж, 200 фс\nДинамическое экранирование";
        tag.Text="NA   "+apertures[k].ToString("F2");
        description.Text="Проверены оба времени зондирования из статьи. Учтены фаза и круглый зрачок. Параметры однородного слоя не участвуют в этом опыте.";
    }
    void Compare(bool heat){
        legend1="Динамическая";legend2="Постоянная";
        if(heat){
            var n=newLayers.Where(v=>v["name"]=="positive").ToArray();
            var o=oldLayers.Where(v=>v["name"]=="positive").ToArray();
            for(int i=0;i<n.Length;i++)if(Num(n[i],"z_um")>=260&&Num(n[i],"z_um")<=340)
                Add(Num(n[i],"z_um"),Num(n[i],"H_J_cm3"),Num(o[i],"H_J_cm3"));
            title="Плотность энергии решётки";xName="Глубина в кремнии, мкм";
            unit="Пик энтальпии, Дж/см³";header="z_um,H_dynamic_J_cm3,H_wang_J_cm3";
            var p=runs.First(v=>v["name"]=="positive");
            caption.Text="Два импульса, +20 пс";
            readout.Text="A = 140 нДж, 200 фс\nB = 400 нДж, 10 пс\n\nТемпература    "+Num(p,"Tmax_K").ToString("F2")+
              " К\nПик при    "+Num(p,"zH_um").ToString("F2")+" мкм\nДоля от Hпл    "+Num(p,"hRatio").ToString("P2");
            tag.Text="До плавления   ×"+(1/Num(p,"hRatio")).ToString("F2");
            description.Text="Пики в каждом слое взяты по времени и радиусу. Порог начала плавления 2981 Дж/см³. Обе серии рассчитаны на одной сетке.";
        }else{
            foreach(var r in runs.Where(v=>v["name"].StartsWith("site")).OrderBy(v=>Num(v,"delay_ps"))){
                var prev=oldRuns.First(v=>v["name"]==r["name"]);
                Add(Num(r,"delay_ps"),Num(r,"point_cm3")/1e18,Num(prev,"point_cm3")/1e18);
            }
            title="Центры после 100 пар";xName="Задержка B − A, пс";
            unit="Концентрация, 10¹⁸ см⁻³";header="delay_ps,dynamic_1e18_cm3,wang_1e18_cm3";
            caption.Text="Серия задержек";
            readout.Text="A = 140 нДж, 200 фс\nB = 700 нДж, 10 пс\n\nЧастота    1 кГц\nДоля энергии    0,0001\nБарьер    0,9 эВ";
            tag.Text="Минимум при "+x[y.IndexOf(y.Min())].ToString("+0;-0;0")+" пс";
            description.Text="Полоса между −4 и −2 пс отмечает пропуски на рис. 3e. Концентрация центров при выбранном выходе не определяет видимость следа.";
        }
    }
    void PaintCurve(object sender,PaintEventArgs e){
        if(!x.Any())return;
        var g=e.Graphics;g.SmoothingMode=SmoothingMode.AntiAlias;
        using(var text=new SolidBrush(ink))using(var grey=new SolidBrush(muted))
        using(var first=new Pen(teal,2.8f))using(var other=new Pen(orange,2))
        using(var grid=new Pen(Color.FromArgb(220,230,232)))using(var handle=new Pen(muted,1))
        using(var range=new SolidBrush(Color.FromArgb(248,233,220)))
        using(var dot=new SolidBrush(teal)){
            g.DrawString(title,heading,text,20,16);g.DrawString(unit,Font,grey,22,65);
            double min=x.Min(),max=x.Max(),low=0,top=Math.Max(y.Max(),refY.Max())*1.08;
            if(view.SelectedIndex==0)top=1;
            if(view.SelectedIndex==2)low=.3;
            Func<double,float> X=v=>70+(float)(616*(v-min)/(max-min));
            Func<double,float> Y=v=>399-(float)(288*(v-low)/(top-low));
            if(view.SelectedIndex==6)low=Math.Floor(Math.Min(y.Min(),refY.Min()));
            bool delay=view.SelectedIndex==4||view.SelectedIndex==8;
            int ticks=delay?10:view.SelectedIndex==2?7:view.SelectedIndex<=1||view.SelectedIndex==5||view.SelectedIndex==6?6:5;
            if(delay)g.FillRectangle(range,X(-4),111,X(-2)-X(-4),288);
            for(int i=0;i<=ticks;i++){
                double v=min+(max-min)*i/ticks;
                g.DrawLine(grid,X(v),111,X(v),399);
                g.DrawString(v.ToString("0.#"),small,grey,X(v)-11,410);
            }
            for(int i=0;i<=5;i++){
                double z=low+(top-low)*i/5;
                g.DrawLine(grid,70,Y(z),686,Y(z));
                g.DrawString(z.ToString("0.##"),small,grey,16,Y(z)-8);
            }
            if(!double.IsNaN(marker)){
                handle.DashStyle=DashStyle.Dash;
                g.DrawLine(handle,X(marker),103,X(marker),399);
            }
            other.DashStyle=DashStyle.Dash;
            if(view.SelectedIndex==9){
                using(var sample=new SolidBrush(orange))for(int j=0;j<x.Count;j++)
                    g.FillEllipse(sample,X(x[j])-4,Y(refY[j])-4,8,8);
            }else g.DrawLines(other,x.Select((v,i)=>new PointF(X(v),Y(refY[i]))).ToArray());
            g.DrawLines(first,x.Select((v,i)=>new PointF(X(v),Y(y[i]))).ToArray());
            if(!double.IsNaN(marker))g.FillEllipse(dot,X(marker)-5,Y(y[x.IndexOf(marker)])-5,10,10);
            if(delay)for(int j=0;j<x.Count;j++)
                g.FillEllipse(dot,X(x[j])-4,Y(y[j])-4,8,8);
            g.DrawString(xName,Font,text,200,441);
            g.DrawLine(first,107,487,144,487);g.DrawString(legend1,Font,text,153,476);
            if(view.SelectedIndex==9){
                using(var sample=new SolidBrush(orange))g.FillEllipse(sample,417,483,8,8);
            }else g.DrawLine(other,402,487,439,487);
            g.DrawString(legend2,Font,text,448,476);
        }
    }
    string Csv(){
        int v=view.SelectedIndex,j=pupil.SelectedIndex;
        var result=new StringBuilder(header+(v<=1?",mode,layer_um":v==2?",NA,offset_um":"")+"\n");
        for(int i=0;i<x.Count;i++){
            result.AppendFormat(inv,"{0:R},{1:R},{2:R}",x[i],y[i],refY[i]);
            if(v<=1)result.AppendFormat(inv,",{0},{1}",laws[mode.SelectedIndex],length.Value);
            if(v==2)result.AppendFormat(inv,",{0:R},{1:R}",apertures[j],offset[j]);
            result.Append("\n");
        }
        return result.ToString();
    }
    void Export(object sender,EventArgs args){
        using(var d=new SaveFileDialog{FileName="plasma.csv",Filter="CSV|*.csv"}){
            if(d.ShowDialog()!=DialogResult.OK)return;
            try{File.WriteAllText(d.FileName,Csv(),new UTF8Encoding(true));}
            catch(Exception err){MessageBox.Show(this,err.Message,"Ошибка записи");}
        }
    }
    public void Verify(string folder){
        ShowInTaskbar=false;Opacity=0;Show();PerformLayout();
        string[] names={"optics","screen","camera","pulse","gate","bands","lifetime","heating","suppression","s4"};
        for(int i=0;i<names.Length;i++){
            view.SelectedIndex=i;Refresh();var name=Path.Combine(folder,names[i]);
            File.WriteAllText(name+".csv",Csv());
            using(var bmp=new Bitmap(Width,Height)){
                DrawToBitmap(bmp,new Rectangle(0,0,Width,Height));bmp.Save(name+".png",ImageFormat.Png);
            }
        }
        for(int j=0;j<fitted.Length;j++){
            fit.SelectedIndex=j;
            if(x.Count!=18||y.Last()>=y.First())throw new InvalidDataException("Invalid S4-1 curve");
        }
        view.SelectedIndex=7;
        for(int j=0;j<variants.Length;j++){
            comparison.SelectedIndex=j;
            if(x.Count<50||refY.Min()<0)throw new InvalidDataException("Invalid heating profile");
        }
        view.SelectedIndex=0;
        for(int j=0;j<laws.Length;j++){
            mode.SelectedIndex=j;density.Value=22;length.Value=.01m;
            if(y.Any(v=>v<0||v>1))throw new InvalidDataException("Invalid relative intensity");
        }
        view.SelectedIndex=2;
        for(int j=0;j<apertures.Length;j++){
            pupil.SelectedIndex=j;
            if(x.Count!=141||y.Min()<=0)throw new InvalidDataException("Invalid microscope profile");
        }
    }
}}
