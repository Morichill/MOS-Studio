// Read-only convergence experiment. Changing the selected grid never
// relabels another run's curves or injects the user's unsaved parameters.
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Windows.Forms;
using Data=MosStudio.AnnealChart.Data;
using Lab=MosStudio.PassivationLab;
using Line=MosStudio.AnnealChart.Line;
using Options=System.Collections.Generic.Dictionary<string,object>;
using Table=MosStudio.PassivationLab.Table;

namespace MosStudio {
sealed partial class OxygenLab {
    sealed class MeshSeries {
        const string Schema="quality refinement nz nr nt removed_pct peak_um share_pct selective corePpmN corePpmP delta_mV peak_K atomPpmN atomPpmP";
        public readonly Table Rows=new Table(Lab.Rows("oxygen44",true,"mesh"),Schema,"refinement");
        public readonly Results BuiltIn;
        public readonly int ExampleLevel;
        public const int Levels=4;
        public MeshSeries(Options input){
            ExampleLevel=(int)Number(input,"refinement");
            if(ExampleLevel<1||ExampleLevel>Levels||Number(input,"bind_eV")!=1||Number(input,"center_um")!=8||Rows.Count!=Levels)
                throw new InvalidDataException("Проверьте параметры встроенного опыта на глубине 8 мкм.");
            for(int i=0;i<Levels;i++){
                double peak=Rows.At("peak_um",i),flag=Rows.At("selective",i);
                if(Rows.At("refinement",i)!=i+1||Rows.At("quality",i)!=Number(input,"quality")||
                   Rows.At("peak_K",i)>=1685||peak<0||Rows.At("share_pct",i)<0||Rows.At("share_pct",i)>100.000001||
                   flag!=0&&flag!=1||flag==1&&(Math.Abs(peak-8)>.5||Rows.At("share_pct",i)<50||Rows.At("removed_pct",i)<50))
                    throw new InvalidDataException("Неверные данные сетки "+(i+1)+".");
                foreach(var k in new[]{"nz","nr","nt"}){
                    double count=Rows.At(k,i);
                    if(count<2||Math.Floor(count)!=count)throw new InvalidDataException("Проверьте число узлов "+k+".");
                }
            }
            BuiltIn=new Results(input,null,"oxygen44");
            if(BuiltIn.Atom==null)throw new InvalidDataException("Нет оценок DFT для расчёта на сетках.");
            // Compare every reported response with the matching full trace.
            foreach(var k in new[]{"removed_pct","peak_um","share_pct","selective","corePpmN","corePpmP","atomPpmN","atomPpmP","delta_mV","peak_K"}){
                var source=k.StartsWith("atom",StringComparison.Ordinal)?BuiltIn.Atom:BuiltIn.Metrics;
                double a=Rows.At(k,ExampleLevel-1),b=source.At(k=="peak_K"?"Tmax_K":k,States.Length-1);
                if(Math.Abs(a-b)>1e-6*Math.Max(1,Math.Abs(b)))
                    throw new InvalidDataException("Таблица сгущения сеток не согласована с примером по полю "+k+".");
            }
        }
        public string Settings{
            get{
                var p=BuiltIn.Input;
                return Num(Number(p,"wavelength_nm"))+" нм    ·    "+Num(Number(p,"width_ps"))+" пс    ·    "+
                    Num(Number(p,"energy_nJ"))+" нДж    ·    "+Number(p,"pulses").ToString("N0",CultureInfo.CurrentCulture)+
                    " имп.    ·    Oᵢ = "+Num(Number(p,"oxygen_cm3"))+" см⁻³    ·    базовая сетка "+Num(Number(p,"quality"));
            }
        }
        public string Difference(int i){
            if(i==0)return "Начальная сетка. Выберите более подробную, чтобы увидеть разницу с предыдущей.";
            Func<string,double,double> diff=(k,factor)=>factor*(Rows.At(k,i)-Rows.At(k,i-1));
            return "Переход "+i+" → "+(i+1)+"     ·     удаление "+Num(diff("removed_pct",1))+" п. п.     ·     пик "+Num(diff("peak_um",1000))+
                " нм     ·     нагрев "+Num(diff("peak_K",1))+" К     ·     ΔU "+Num(diff("delta_mV",1000))+" мкВ";
        }
        public Data Plot(int kind,int index,bool atom){
            var lines=new List<Line>();
            Action<string,string,Color> add=(key,name,color)=>lines.Add(new Line(key,name,color,Rows[key]));
            Action<string,string,double> mark=(key,name,x)=>lines.Add(new Line(key,name,Rust,Enumerable.Repeat(x,Levels).ToArray(),DashStyle.Dash));
            string unit;
            switch(kind){
                case 0:add("removed_pct","Удалено в слое",Teal);mark("limit_pct","Порог 50 %",50);unit="%";break;
                case 1:add("peak_um","Пик удаления",Teal);mark("low_um","Ближняя граница",7.5);mark("high_um","Дальняя граница",8.5);unit="мкм";break;
                case 2:add("share_pct","Вклад слоя",Teal);mark("limit_pct","Порог 50 %",50);unit="%";break;
                case 3:add(atom?"atomPpmN":"corePpmN","Электроны",Teal);add(atom?"atomPpmP":"corePpmP","Дырки",MosPlot.Blue);unit="ppm";break;
                case 4:add("delta_mV","Сдвиг Uкэ",Teal);unit="мВ";break;
                case 5:add("peak_K","Пик температуры",Rust);unit="К";break;
                default:throw new ArgumentOutOfRangeException("kind");
            }
            return new Data("refinement","Уровень сгущения поля по z, r и времени",unit,Rows["refinement"],lines.ToArray()){
                Marker=index+1,Note="Пунктир по вертикали отмечает выбранную строку. Линии соединяют результаты отдельных расчётов."};
        }
    }

    sealed class MeshWindow : Form {
        public readonly MeshSeries Series;
        public readonly AnnealChart Chart=new AnnealChart();
        public readonly ComboBox Quantity=new ComboBox(),Model=new ComboBox();
        public readonly Button LoadChoice=new Button();
        readonly RadioButton[] choices=new RadioButton[MeshSeries.Levels];
        readonly Label difference,instruction,method;
        readonly Label[,] cells=new Label[MeshSeries.Levels,9];
        readonly ToolTip help=new ToolTip{AutoPopDelay=10000};
        public int Level {get;private set;}
        static readonly string[] Head={"Сгущение","Узлы z × r × t","Пик, К","Удалено, %","Пик, мкм","Доля, %","Δμₙ, ppm","Δμₚ, ppm","ΔUкэ, мВ","Отбор"};
        static readonly string[] Keys={"peak_K","removed_pct","peak_um","share_pct","atomPpmN","atomPpmP","delta_mV","selective"};
        static readonly string[] Meaning={"Максимальная температура в объёме Si.","Убыль активных центров в слое 7,5–8,5 мкм.",Peak,Share,
            "Подвижность электронов с нейтральным рассеянием на глубине 8 мкм.",
            "Подвижность дырок с нейтральным рассеянием на глубине 8 мкм.",
            "Изменение Uкэ при исходном токе после охлаждения.",Selection};
        public MeshWindow(OxygenLab lab,MeshSeries series){
            Series=series;
            Text="MOS Studio  ·  Сходимость расчёта VO + Oᵢ при энергии связи 1,0 эВ";
            AutoScaleMode=AutoScaleMode.None;StartPosition=FormStartPosition.CenterParent;
            ClientSize=new Size(1110,662);FormBorderStyle=FormBorderStyle.FixedDialog;
            MaximizeBox=false;MinimizeBox=false;ShowInTaskbar=false;
            BackColor=MosPlot.Paper;ForeColor=Ink;Font=lab.regular;
            var top=new Panel{BackColor=Ink};top.SetBounds(0,0,1110,78);Controls.Add(top);
            lab.LabelAt(top,"Сходимость на четырёх сетках",20,5,540,37,lab.heading,Color.White);
            lab.LabelAt(top,Series.Settings,22,42,820,27,lab.regular,Color.FromArgb(179,224,215));
            lab.ActionAt(top,new Button(),"CSV серии",803,20,129,Slate,delegate{
                lab.Write("mesh44.csv","Данные серии|*.csv",file=>{
                    using(var reader=Lab.Resource("oxygen44-mesh"))File.WriteAllText(file,reader.ReadToEnd(),Utf8);
                });
            });
            lab.ActionAt(top,new Button(),"Снимок PNG",942,20,147,Slate,delegate{
                lab.Write("mesh44.png","Снимок окна|*.png",file=>Screenshot(this,file));
            });
            var panel=new Panel{BackColor=Color.White};panel.SetBounds(20,93,1070,160);Controls.Add(panel);
            int[] x={7,110,259,351,459,559,651,755,860,966,1066};
            for(int j=0;j<Head.Length;j++){
                var title=lab.LabelAt(panel,Head[j],x[j],1,x[j+1]-x[j],30,lab.small,Slate);
                title.TextAlign=ContentAlignment.MiddleCenter;
                if(j>=2)help.SetToolTip(title,Meaning[j-2]);
            }
            for(int i=0;i<choices.Length;i++){
                int level=i+1,y=31+i*31;
                var b=choices[i]=new RadioButton{Text="     "+level+(Series.ExampleLevel==level?"  ●":""),
                    Font=lab.bold,AccessibleName="Уровень "+level,Cursor=Cursors.Hand};
                b.SetBounds(8,y,102,31);panel.Controls.Add(b);
                b.CheckedChanged+=delegate{if(b.Checked)SelectLevel(level);};
                for(int j=0;j<9;j++){
                    var row=Series.Rows;
                    string value,tip;
                    if(j==0){
                        value=row.At("nz",i)+" × "+row.At("nr",i)+" × "+row.At("nt",i);
                        tip="Число осевых и радиальных ячеек и шагов времени.";
                    }else{
                        double v=row.At(Keys[j-1],i);
                        value=j==8?(v==1?"Да":"Нет"):Num(v);
                        tip=Meaning[j-1]+"   "+Lab.Editable(v);
                    }
                    var cell=cells[i,j]=lab.LabelAt(panel,value,x[j+1],y,x[j+2]-x[j+1],31,lab.bold,Ink);
                    cell.TextAlign=ContentAlignment.MiddleCenter;cell.Cursor=Cursors.Hand;
                    cell.Click+=delegate{b.Checked=true;};help.SetToolTip(cell,tip);
                }
            }
            difference=lab.LabelAt(this,"",22,260,1060,30,lab.bold,Teal);
            lab.Choice(this,Quantity,20,300,267,"График по уровням сгущения","Удаление активных центров","Положение максимума","Вклад слоя в удаление","Подвижность с учётом VO₂","Сдвиг напряжения","Максимальная температура");
            Quantity.SelectedIndexChanged+=delegate{Redraw();};
            lab.Choice(this,Model,303,300,215,"Модель подвижности","Δμ · DFT кластера","Δμ · модельное ядро");
            const string dft="DFT кластера, m*, фикс. n и p. Для ΔU используется приборная модель.";
            method=lab.LabelAt(this,dft,539,296,548,30,lab.bold,Slate);
            help.SetToolTip(method,"Приближение эффективной массы. Для DFT используются n и p исходного режима при 100 А/см², 8 мкм, 300 К.");
            Model.SelectedIndexChanged+=delegate{
                method.Text=Model.SelectedIndex==0?dft:"Сферическая яма, модельные длины рассеяния";
                for(int i=0;i<choices.Length;i++)for(int j=5;j<=6;j++){
                    string key=Model.SelectedIndex==0?Keys[j-1]:Keys[j-1].Replace("atom","core");
                    double v=Series.Rows.At(key,i);
                    cells[i,j].Text=Num(v);help.SetToolTip(cells[i,j],method.Text+"  ·  "+Lab.Editable(v)+" ppm");
                }
                Redraw();
            };
            Chart.SetBounds(20,338,1070,244);Controls.Add(Chart);
            instruction=lab.LabelAt(this,"",22,589,680,57,lab.regular,Slate);
            lab.ActionAt(this,LoadChoice,"",711,603,250,Teal,delegate{DialogResult=DialogResult.OK;});
            CancelButton=lab.ActionAt(this,new Button(),"Закрыть",971,603,119,Slate,delegate{DialogResult=DialogResult.Cancel;});
            AcceptButton=LoadChoice;
            SelectLevel(Series.ExampleLevel);
        }
        public void SelectLevel(int level){
            int index=level-1;
            if(!choices[index].Checked){choices[index].Checked=true;return;}
            Level=level;
            for(int i=0;i<choices.Length;i++){
                var color=i==index?Color.FromArgb(220,244,238):i%2==0?Color.White:MosPlot.Paper;
                choices[i].BackColor=color;choices[i].ForeColor=i==index?Teal:Slate;
                for(int j=0;j<9;j++){
                    var label=cells[i,j];label.BackColor=color;
                    label.ForeColor=j==8?(Series.Rows.At("selective",i)==1?Teal:Rust):i==index?Teal:Ink;
                }
            }
            difference.Text=Series.Difference(index);
            bool ready=level==Series.ExampleLevel;
            LoadChoice.Text=ready?"Открыть расчёт № "+level:"В редактор  ·  сетка "+level;
            instruction.Text="●  Встроенный расчёт № "+Series.ExampleLevel+". "+
                (ready?"Выберите другую строку, чтобы загрузить её параметры.":"После переноса параметров нажмите «Рассчитать на CPU».")+
                "\r\nОба источника  ·  слой 7,5–8,5 мкм. При 500 К условно сохранено β(300 К) = 0,8 см/ГВт.";
            Redraw();
        }
        void Redraw(){Chart.ShowData(Series.Plot(Quantity.SelectedIndex,Level-1,Model.SelectedIndex==0));}
        protected override void Dispose(bool disposing){
            if(disposing)help.Dispose();
            base.Dispose(disposing);
        }
    }

    MeshSeries ReadSeries(){
        using(var reader=Lab.Resource("oxygen44json"))return new MeshSeries(Normalize(json.Deserialize<Options>(reader.ReadToEnd())));
    }
    void ShowMesh(MeshSeries series,int level){
        if(level==series.ExampleLevel){
            Choose(1,2,5);chart.SelectedIndex=0;range.SelectedIndex=0;subtract.SelectedIndex=0;
            Display(series.BuiltIn,"Встроенный расчёт при 1,0 эВ. При 500 К условно сохранено β(300 К) = 0,8 см/ГВт. Для сравнения нажмите «Сетки · 1 эВ».");
            table.SelectedIndex=Fields.Length;
        }else{
            var input=new Options(series.BuiltIn.Input);input["refinement"]=level;
            Apply(Normalize(input));
            Stale("Выбрана сетка "+level+" при 1,0 эВ.");
        }
        tabs.SelectedIndex=3;
    }
    void OpenMesh(object sender,EventArgs e){
        try{
            using(var win=new MeshWindow(this,ReadSeries())){
                if(win.ShowDialog(this)==DialogResult.OK)ShowMesh(win.Series,win.Level);
            }
        }catch(Exception error){MessageBox.Show(this,error.Message,Text,MessageBoxButtons.OK,MessageBoxIcon.Warning);}
    }
    void VerifyMesh(string directory){
        var series=ReadSeries();
        var prior=current;
        using(var win=new MeshWindow(this,series)){
            win.StartPosition=FormStartPosition.Manual;win.Location=new Point(-8100,-8100);
            win.Show();Application.DoEvents();
            string[] names={"mesh","location","share","mobility","voltage","heating"};
            for(int k=0;k<names.Length;k++){
                win.Quantity.SelectedIndex=k;
                win.SelectLevel(MeshSeries.Levels);
                Application.DoEvents();win.Refresh();
                string path=Path.Combine(directory,"oxygen-"+names[k]);
                File.WriteAllText(path+".csv",win.Chart.Current.Csv(),Utf8);Screenshot(win,path+".png");
            }
            win.Quantity.SelectedIndex=3;win.Model.SelectedIndex=1;Application.DoEvents();
            File.WriteAllText(Path.Combine(directory,"oxygen-well.csv"),win.Chart.Current.Csv(),Utf8);
            Screenshot(win,Path.Combine(directory,"oxygen-well.png"));
            for(int i=1;i<=MeshSeries.Levels;i++){
                if(i==series.ExampleLevel)continue;
                win.SelectLevel(i);ShowMesh(series,win.Level);
                if(Number(Input(),"refinement")!=i||current!=prior)throw new InvalidDataException("Сетка не перенесена в редактор.");
                var test=Input();test["refinement"]=series.ExampleLevel;Lab.CheckSame(test,series.BuiltIn.Input);
            }
            win.SelectLevel(series.ExampleLevel);win.LoadChoice.PerformClick();
            if(win.DialogResult!=DialogResult.OK)throw new InvalidOperationException("Проверьте загрузку выбранной сетки.");
            ShowMesh(series,win.Level);
        }
        if(current!=series.BuiltIn)throw new InvalidDataException("Встроенный опыт не открыт.");
        Lab.CheckSame(current.Input,Input());
        File.WriteAllText(Path.Combine(directory,"oxygen-mesh-input.json"),json.Serialize(Input()),Utf8);
        Snapshot(directory,"refined",Kind.Removed);ReadGrid(directory,"refined",States,Fields.Concat(AtomKeys).ToArray());
        table.SelectedIndex=Fields.Length+1;Snapshot(directory,"absolute",Kind.newVO);
        table.SelectedIndex=Fields.Length+2;Snapshot(directory,"nonlocal",Kind.Removed);
        tabs.SelectedIndex=1;table.SelectedIndex=6;Snapshot(directory,"fine-heat",Kind.Heat);
    }
}
}
