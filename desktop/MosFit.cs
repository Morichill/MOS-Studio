// The inverse experiment operates on observed before/after currents only.
using System;
using System.IO;
using System.Drawing;
using System.Drawing.Imaging;
using System.Linq;
using System.Text;
using System.Windows.Forms;
using System.Collections.Generic;
using System.Globalization;
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;

namespace MosStudio {
sealed partial class MosLab {
    bool pendingFit;
    readonly Button fitButton=new Button();
    internal static string NewFolder(){
        var name=DateTime.Now.ToString("yyyyMMdd-HHmmss")+"-"+Guid.NewGuid().ToString("N").Substring(0,8);
        return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),"MOS Studio","Experiments",name);
    }
    void FitData(object sender,EventArgs e){
        using(var d=new OpenFileDialog{Filter="ВАХ до и после|*.csv;*.tsv",CheckFileExists=true}){
            d.Title="Выберите CSV с полями gate_V, drain_V, before_mA, after_mA, sigmaLog, holdout";
            if(d.ShowDialog(this)!=DialogResult.OK)return;
            try{Start(NewFolder(),d.FileName);}catch(Exception err){Notify(err);}
        }
    }
    static string Formatted(Options row,string key){
        if(row==null||!row.ContainsKey(key)||row[key]==null)return "—";
        return Convert.ToDouble(row[key],CultureInfo.InvariantCulture).ToString("G4",CultureInfo.CurrentCulture);
    }
    void DisplayFit(string screenshot){
        var summary=ObjectOf(json.DeserializeObject(File.ReadAllText(Path.Combine(directory,"summary.json"))),"summary");
        var estimates=ObjectOf(summary["parameters"],"parameters");
        var std=summary["std"] as Options;
        var points=LoadTable(Path.Combine(directory,"points.csv"),"points");
        for(int i=0;i<points.Count;i++)points[i]["ordinal"]=(i+1).ToString();
        int rank=Convert.ToInt32(summary["rank"]);
        string reason=(string)summary["reason"];
        bool ok=rank==3&&reason!="ITERATION_LIMIT"&&reason!="STALLED";
        lastResult=directory;folder.Enabled=true;
        status.ForeColor=Slate;
        status.Text="Результаты подбора сохранены в отдельной папке. Основной график не пересчитан.";
        using(var w=new Form{Text="MOS Studio    /    Подбор по ВАХ",BackColor=MosPlot.Paper,StartPosition=FormStartPosition.CenterParent,
            Font=Regular,ClientSize=new Size(944,694),AutoScaleMode=AutoScaleMode.None,FormBorderStyle=FormBorderStyle.FixedSingle,
            MinimizeBox=false,MaximizeBox=false}){
            var band=new Panel{BackColor=Ink};band.SetBounds(0,0,944,62);w.Controls.Add(band);
            LabelAt(band,"Подбор по ВАХ",19,4,272,53,Title,Color.White);
            LabelAt(band,"Точек для подбора    "+summary["training"]+"       /       Для проверки    "+summary["holdout"]+
                "       /       Ранг    "+rank+" из 3",392,5,540,50,Regular,Color.White);
            string[] symbols={"volumeFraction","interfaceFraction","oxideSheet_cm2"};
            string[] names={"Выход объёмных центров","Выход поверхностных центров","ΔQ оксида / q, см⁻²"};
            for(int i=0;i<3;i++){
                var spot=new Panel{BackColor=Color.White};spot.SetBounds(18+i*305,76,298,92);w.Controls.Add(spot);
                LabelAt(spot,names[i],12,4,278,22,Small,Slate);
                LabelAt(spot,Formatted(estimates,symbols[i]),12,24,280,38,Title,Ink);
                LabelAt(spot,"Стандартная ошибка     "+Formatted(std,symbols[i]),12,61,280,25,Small,Slate);
            }
            var choice=new ComboBox();
            Choice(w,choice,18,181,300,"Изменение тока после воздействия","Нормированная невязка","Ток до воздействия, мкА","Ток после воздействия, мкА");
            LabelAt(w,"СКО в единицах σ     "+Formatted(summary,"rms")+"    /    проверка     "+Formatted(summary,"validation")+
              "    /    κ     "+Formatted(summary,"condition"),342,177,580,32,Bold,Slate);
            var view=new MosPlot{Data=points,Axis="ordinal",XName="Номер измерения    /    заливкой отмечены контрольные точки",Message="Наведите указатель на график, чтобы увидеть напряжения и значения"};
            view.SetBounds(18,218,908,306);w.Controls.Add(view);
            EventHandler change=delegate{
                int k=choice.SelectedIndex;
                view.Keys=new[]{"logMeasured logModel","residual","before_mA pre_mA","after_mA post_mA"}[k].Split(' ');
                view.Names=k==1?new[]{"Невязка"}:new[]{"Данные","Модель"};
                view.Mult=k>1?1000:1;view.Units=k==0?"ln |I₂/I₁|":k==1?"σ":"мкА";
                view.Invalidate();
            };
            choice.SelectedIndexChanged+=change;change(null,null);
            string diagnostic="Погрешность исходной ВАХ в логарифмах     "+Formatted(summary,"darkLogRms")+
                "      /      Шагов     "+summary["iterations"]+"      /      "+reason;
            LabelAt(w,diagnostic,22,525,903,31,Small,Slate);
            string warning;
            if(!ok)warning="Параметры не разделены или подбор не сошёлся. Проверьте сетку и набор рабочих точек.";
            else if(std==null)warning="Решение на границе допустимых значений. Оценка ошибок по линейному приближению недоступна.";
            else if(Convert.ToDouble(summary["darkLogRms"])>.03)warning="Исходная ВАХ имеет заметную ошибку. Проверьте параметры необлучённой структуры и сетку.";
            else warning="Оценки условны и зависят от геометрии, сетки и энергии одного центра. Обязательно проверьте исходную ВАХ.";
            LabelAt(w,warning,22,553,892,50,Regular,MosPlot.Rust);
            ActionAt(w,new Button(),"К результатам",18,629,165,Slate,OpenFolder);
            ActionAt(w,new Button(),"Закрыть",500,629,145,Slate,delegate{w.Close();});
            var use=ActionAt(w,new Button(),"Перенести в «Центры»",657,629,269,Teal,delegate{
                foreach(var k in symbols)fields["aging."+k].Text=F(Convert.ToDouble(estimates[k],CultureInfo.InvariantCulture));
                tabs.SelectedIndex=3;w.Close();
            });
            use.Enabled=ok;
            if(screenshot==null){w.ShowDialog(this);return;}
            if(!ok||Convert.ToDouble(summary["validation"])>1.3||Convert.ToInt32(summary["iterations"])<1)
                throw new InvalidDataException("Calibration verification");
            w.Show(this);Application.DoEvents();
            for(int i=0;i<4;i++){choice.SelectedIndex=i;w.Refresh();Application.DoEvents();}
            choice.SelectedIndex=0;w.Refresh();Application.DoEvents();
            using(var bitmap=new Bitmap(w.Width,w.Height)){
                w.DrawToBitmap(bitmap,new Rectangle(0,0,w.Width,w.Height));
                bitmap.Save(Path.Combine(screenshot,"mos-fit.png"),ImageFormat.Png);
            }
            File.Copy(Path.Combine(directory,"points.csv"),Path.Combine(screenshot,"mos-fit.csv"),true);
            use.PerformClick();
        }
    }
    void VerifyFit(string path){
        scenario.SelectedIndex=1;Reference(true);
        fields["aging.oxideSheet_cm2"].Text="1e9";
        var s=new StringBuilder("gate_V,drain_V,before_mA,after_mA,sigmaLog,holdout\n");
        foreach(int i in new[]{6,8,10,12,14,16,19,24}){
            Row a=data["transfer"][i];
            double offset=i==6?.012:i==12?-.01:i==24?.008:0;
            s.AppendLine(a["gate_V"]+","+a["drain_V"]+","+a["before_mA"]+","+F(N(a,"after_mA")*Math.Exp(offset))+",0.01,"+(i%3==0?"1":"0"));
        }
        string curve=Path.Combine(path,"test input.csv");
        File.WriteAllText(curve,s.ToString(),new UTF8Encoding(false));
        Start(Path.Combine(path,"fit-"+Guid.NewGuid().ToString("N")),Path.GetFullPath(curve));
        if(!job.WaitForExit(180000)){Stop();throw new TimeoutException("Fit experiment");}
        Finish(path);
        if(tabs.SelectedIndex!=3)throw new InvalidDataException("Missing fit transfer");
    }
}
}
