// Offline reference data and optional local recalculation with MOS-Solve.
using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Diagnostics;
using System.Drawing;
using System.Drawing.Imaging;
using System.Windows.Forms;
using System.Collections.Generic;
using System.Globalization;
using System.Web.Script.Serialization;
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;

namespace MosStudio {
sealed partial class MosLab : Form {
    readonly string[] ids={"bulk","soi","tie","pbulk","psoi","ptie"};
    readonly string[] tables={"metrics","trace","fields","transfer","output","post"};
    readonly Color Ink=MosPlot.Ink,Teal=MosPlot.Teal,Slate=MosPlot.Slate;
    readonly Font Regular=new Font("Segoe UI",10f),Bold=new Font("Segoe UI Semibold",10f);
    readonly Font Title=new Font("Segoe UI Semibold",16f),Small=new Font("Segoe UI",9f);
    readonly MosPlot plot=new MosPlot();
    readonly Dictionary<string,List<Row>> archive=new Dictionary<string,List<Row>>();
    Dictionary<string,List<Row>> data;
    readonly ComboBox scenario=new ComboBox(),chart=new ComboBox();
    readonly TabControl tabs=new TabControl();
    readonly Dictionary<string,Control> fields=new Dictionary<string,Control>();
    readonly Dictionary<string,string> labels=new Dictionary<string,string>();
    readonly Label[] facts=new Label[4];
    readonly Label status=new Label(),description=new Label(),caption=new Label();
    readonly Button calculate=new Button(),folder=new Button();
    readonly JavaScriptSerializer json=new JavaScriptSerializer();
    readonly Timer ticker=new Timer();
    Process job;
    string directory,lastResult;
    bool updating,modified,isP;
    static double N(Row r,string k){return Model.Number(r,k);}
    static string Num(double a){return MosPlot.Num(a);}
    static string F(double a){return a.ToString("R",CultureInfo.InvariantCulture);}
    Label LabelAt(Control c,string text,int x,int y,int w,int h,Font f,Color color){
        var label=new Label{Text=text,Font=f,ForeColor=color,TextAlign=ContentAlignment.MiddleLeft,AutoEllipsis=true};
        label.SetBounds(x,y,w,h);c.Controls.Add(label);return label;
    }
    void Choice(Control c,ComboBox box,int x,int y,int w,params string[] items){
        box.DropDownStyle=ComboBoxStyle.DropDownList;box.Font=Regular;box.SetBounds(x,y,w,30);
        box.Items.AddRange(items);box.SelectedIndex=0;c.Controls.Add(box);
    }
    Button ActionAt(Control c,Button b,string name,int x,int y,int w,Color color,EventHandler click){
        b.Text=name;b.SetBounds(x,y,w,36);b.FlatStyle=FlatStyle.Flat;b.FlatAppearance.BorderSize=0;
        b.BackColor=color;b.ForeColor=Color.White;b.Cursor=Cursors.Hand;b.Font=Bold;
        b.Click+=click;c.Controls.Add(b);return b;
    }
    TabPage Page(string name){
        var page=new TabPage(name){AutoScroll=true,BackColor=Color.White,Font=Regular,Padding=new Padding(8)};
        tabs.Controls.Add(page);return page;
    }
    void Parameter(Control page,string key,string text,string initial,params string[] items){
        int y=9+page.Controls.Count/2*35;
        LabelAt(page,text,11,y,184,30,Regular,Ink);
        Control c;
        if(items.Length>0){
            var box=new ComboBox();Choice(page,box,197,y+2,126,items);
            box.SelectedIndex=Int32.Parse(initial);
            box.SelectedIndexChanged+=Changed;c=box;
        }else{
            c=new TextBox{Text=initial,Font=Regular,TextAlign=HorizontalAlignment.Right};
            c.SetBounds(197,y+2,126,27);page.Controls.Add(c);c.TextChanged+=Changed;
        }
        c.Tag=initial;fields.Add(key,c);labels.Add(key,text);
    }
    void Beam(Control page,string prefix,string energy,string width,string focus,string waist){
        Parameter(page,prefix+"energy_pJ","Энергия, пДж",energy);
        Parameter(page,prefix+"fwhm_ps","Длительность, пс",width);
        Parameter(page,prefix+"waist_um","Радиус 1/e², мкм",waist);
        Parameter(page,prefix+"focus_um","Фокус от затвора, мкм",focus);
        Parameter(page,prefix+"offset_um","Сдвиг к стоку, мкм","0");
        var choices=new[]{"Гаусс","Кольцо","Супергаусс","Диск","Антигаусс","Под затвором"};
        Parameter(page,prefix+"shape","Форма пятна","0",prefix=="light."?choices:choices.Take(5).ToArray());
        Parameter(page,prefix+"order","Порядок супергаусса","3");
    }
    void ControlsForRun(){
        var a=Page("Свет");
        Parameter(a,"light.side","Ввод света","0","С подложки","От затвора");
        Parameter(a,"light.lambda_nm","Длина волны, нм","1550");
        Beam(a,"light.","35","0.43","0.06","1.63");
        Parameter(a,"light.transmission","Пропускание оптики","0.88");
        Parameter(a,"light.handle_um","Путь до слоёв, мкм","40");
        Parameter(a,"light.cap_n","Над затвором, n","1");
        Parameter(a,"light.cap_k","Над затвором, k","0");
        Parameter(a,"light.alpha_cm","α, см⁻¹   (−1 авто)","-1");
        Parameter(a,"light.beta_cm_GW","β, см/ГВт   (−1 авто)","-1");
        Parameter(a,"light.objective","Модель пучка","0","Параксиальная","Векторная");
        Parameter(a,"light.pupilNA","Апертура NA","0.85");
        Parameter(a,"light.polarization","Поляризация","0","Круговая","Вдоль x","Вдоль y");
        Parameter(a,"light.spectralNodes","Спектральные узлы","1");
        Parameter(a,"light.sphericalWaves","Аберрация, волн","0");
        LabelAt(a,"Векторная модель применима к гауссовым пучкам. Узлы спектра 1, 9, 15 или 25. В параксиальной модели последние четыре поля не используются.",11,725,307,98,Small,Slate);
        LabelAt(a,"«Под затвором» задаёт один прямоугольный импульс со стороны затвора. Энергия распределена равномерно по площади затвора. Смещение должно быть нулевым.",11,835,307,106,Small,Slate);
        var b=Page("Пара");
        Parameter(b,"second","Импульс B","0","Отключён","Включён");
        Parameter(b,"light.delay_ps","Задержка B − A, пс","20");
        Beam(b,"second.","35","1","0.35","1.2");
        LabelAt(b,"Знак плюс соответствует запаздыванию B. Складываются интенсивности. Длина волны и направление ввода общие.",12,335,300,88,Small,Slate);
        var d=Page("МОП");
        Parameter(d,"device.gate_V","Затвор, В","0.55");
        Parameter(d,"device.drain_V","Сток, В","0.5");
        Parameter(d,"device.body_V","Контакт тела, В","0");
        Parameter(d,"device.back_V","Задний затвор, В","0");
        Parameter(d,"device.gate_nm","Длина затвора, нм","600");
        Parameter(d,"device.width_um","Ширина, мкм","3");
        Parameter(d,"device.extension_nm","Длина S или D, нм","180");
        Parameter(d,"device.oxide_nm","Подзатворный слой, нм","6");
        Parameter(d,"device.film_nm","Плёнка КНИ, нм","120");
        Parameter(d,"device.box_nm","Скрытый оксид, нм","145");
        Parameter(d,"device.bulk_nm","Объёмный Si, нм","800");
        Parameter(d,"device.junction_nm","Глубина перехода, нм","48");
        Parameter(d,"device.gradient_nm","Размытие профиля, нм","12");
        Parameter(d,"device.acceptors_cm3","Акцепторы, см⁻³","8e16");
        Parameter(d,"device.donors_cm3","Доноры, см⁻³","1.6e18");
        Parameter(d,"device.work_V","Разность работ, В","-0.72");
        Parameter(d,"device.temperature_K","Температура, К","300");
        Parameter(d,"device.tie_ps","Связь с телом, пс","25");
        Parameter(d,"device.wellDepth_nm","Отвод в Si, нм (0 выкл.)","0");
        Parameter(d,"device.mobility_n","μₙ, см²/(В·с)","340");
        Parameter(d,"device.mobility_p","μₚ, см²/(В·с)","130");
        Parameter(d,"device.srh_ns","Время SRH, нс","20");
        Parameter(d,"device.fixed_cm2","Заряд оксида / q, см⁻²","1e10");
        Parameter(d,"device.interface_cm2","Граница, см⁻²","1e10");
        Parameter(d,"device.volume_cm3","Объём, см⁻³","0");
        Parameter(d,"device.backInterface_cm2","Граница с BOX, см⁻²","0");
        var age=Page("Центры");
        Parameter(age,"aging.pulses","Число воздействий","1e6");
        Parameter(age,"aging.rate_Hz","Частота, Гц","1000");
        Parameter(age,"aging.volumeFraction","Энергия в объём, доля","0.0001");
        Parameter(age,"aging.interfaceFraction","На границу, доля","0.001");
        Parameter(age,"aging.cost_eV","На один центр, эВ","5");
        Parameter(age,"aging.depth_nm","Слой сбора, нм","5");
        Parameter(age,"aging.saturation_cm3","Предел в Si, см⁻³","1e17");
        Parameter(age,"aging.saturation_cm2","На границе, см⁻²","1e12");
        Parameter(age,"aging.anneal_s","Отжиг, с   (0 выкл.)","0");
        Parameter(age,"aging.read_s","До считывания, с","0");
        Parameter(age,"aging.oxideSheet_cm2","ΔQₒₓ / q, см⁻²","0");
        LabelAt(age,"Условный сценарий для ВАХ. Чтобы отключить создание центров, задайте обе доли и дополнительный заряд равными нулю.",12,400,300,95,Small,Slate);
        var t=Page("Расчёт");
        Parameter(t,"time.cycles","Импульсов или пар","1");
        Parameter(t,"time.period_ps","Период, пс","10000");
        Parameter(t,"time.tail_ps","После 3 FWHM, пс","10000");
        Parameter(t,"time.bandwidth_GHz","Полоса, ГГц (0 выкл.)","20");
        Parameter(t,"time.terminal","Нагрузка","0","Сток","Исток");
        Parameter(t,"time.resistance_ohm","Сопротивление, Ом","0");
        Parameter(t,"time.capacitance_fF","Ёмкость, фФ","0");
        Parameter(t,"device.nx","Ячейки под затвором","20");
        Parameter(t,"device.access","Ячейки в S и D","6");
        Parameter(t,"device.nz","Ячейки по глубине","16");
        Parameter(t,"time.samples","Шагов на FWHM","8");
        Parameter(t,"time.growth","Рост шага","1.16");
        Parameter(t,"aging.points","Точек по VGS","25");
        Parameter(t,"aging.vg0_V","Начало VGS, В","0");
        Parameter(t,"aging.vg1_V","Конец VGS, В","1.2");
        Parameter(t,"aging.outputPoints","Точек по VDS","11");
        Parameter(t,"aging.vd1_V","Конец VDS, В","1");
        Parameter(t,"heat.source","Тепловой источник","0","Избыток","Вся энергия");
        Parameter(t,"heat.diffusion_cm2_s","Перенос энергии, см²/с","15");
        Parameter(t,"heat.relax_ps","Релаксация, пс","0.5");
        Parameter(t,"heat.conductivity","Теплопроводн., Вт/м·К","130");
        Parameter(t,"heat.interface_m2K_GW","Граница, м²·К/ГВт","5");
        Parameter(t,"heat.mobilityExponent","Показатель μ(T)","0");
        Parameter(t,"aging.criterion_uA","Ток порога L/W, мкА","0.1");
        MoreSettings();
    }
    void Changed(object sender,EventArgs e){
        if(updating)return;
        modified=true;
        status.ForeColor=MosPlot.Rust;
        status.Text="Изменены входные данные. На графике сохранён предыдущий расчёт.";
    }
    Options Input(){
        var options=new Options();
        var panels=new Dictionary<string,Options>();
        foreach(var name in new[]{"light","second","device","time","aging","heat","partition","fca"})panels[name]=new Options();
        bool pair=((ComboBox)fields["second"]).SelectedIndex==1;
        bool split=((ComboBox)fields["partition.axis"]).SelectedIndex>0;
        bool fca=((ComboBox)fields["fca.mode"]).SelectedIndex>0;
        foreach(var entry in fields){
            if(entry.Key=="second")continue;
            var parts=entry.Key.Split('.');
            var k=parts[1];var v=entry.Value;
            if(parts[0]=="second"&&!pair)continue;
            if(parts[0]=="partition"&&!split)continue;
            if(parts[0]=="fca"&&!fca)continue;
            object value;
            if(v is ComboBox){
                int i=((ComboBox)v).SelectedIndex;
                value=Choices(k)[i];
            }else{
                double number;
                if(!Double.TryParse(v.Text.Trim().Replace(',','.'),NumberStyles.Float,CultureInfo.InvariantCulture,out number)
                    ||Double.IsNaN(number)||Double.IsInfinity(number)){
                    tabs.SelectedTab=(TabPage)v.Parent;v.Focus();
                    throw new InvalidDataException("Проверьте поле «"+labels[entry.Key]+"»");
                }
                value=number;
            }
            if(entry.Key=="partition.bins"&&((double)value<2||Math.Truncate((double)value)!=(double)value))
                throw new InvalidDataException("Для графика нужно целое число областей от 2");
            panels[parts[0]][k]=value;
        }
        panels["aging"]["testPulse"]=true;
        if(pair)panels["light"]["second"]=panels["second"];
        if(fca)panels["heat"]["fca"]=panels["fca"];
        panels["device"]["channel"]=isP?"p":"n";
        panels["device"]["stack"]=scenario.SelectedIndex%3==0?"bulk":"soi";
        panels["device"]["body"]=scenario.SelectedIndex%3==1?"floating":"tied";
        foreach(var name in new[]{"light","device","time","aging","heat"})options[name]=panels[name];
        if(split)options["partition"]=panels["partition"];
        return options;
    }
    public MosLab(){
        Text="MOS Studio 2.23    /    Лазерный отклик МОП";
        StartPosition=FormStartPosition.CenterScreen;AutoScaleMode=AutoScaleMode.None;
        BackColor=MosPlot.Paper;ForeColor=Ink;Font=Regular;ClientSize=new Size(1192,748);
        MinimumSize=Size;
        var top=new Panel{Height=63,BackColor=Ink,Dock=DockStyle.Top};Controls.Add(top);
        LabelAt(top,"MOS Studio",22,6,170,49,Title,Color.White);
        ActionAt(top,new Button(),"Монте-Карло",192,14,174,Teal,delegate{
            using(var emc=new EmcLab()){emc.ShowDialog(this);}
        });
        ActionAt(top,fitButton,"Подбор по ВАХ",378,14,174,Teal,FitData).Anchor=AnchorStyles.Top|AnchorStyles.Right;
        ActionAt(top,openInput,"Открыть JSON",564,14,156,Slate,LoadInput).Anchor=AnchorStyles.Top|AnchorStyles.Right;
        ActionAt(top,new Button(),"Сброс",732,14,106,Slate,delegate{if(job==null)Reference(true);}).Anchor=AnchorStyles.Top|AnchorStyles.Right;
        ActionAt(top,folder,"К результатам",850,14,144,Slate,OpenFolder).Anchor=AnchorStyles.Top|AnchorStyles.Right;
        ActionAt(top,new Button(),"Экспорт CSV",1006,14,164,Teal,Export).Anchor=AnchorStyles.Top|AnchorStyles.Right;
        var left=new Panel{BackColor=Color.White};left.SetBounds(18,80,368,650);
        left.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;Controls.Add(left);
        Choice(left,scenario,12,13,342,"n-МОП   ·   объёмный кремний","n-МОП   ·   КНИ, плавающее тело","n-МОП   ·   КНИ, контакт тела",
            "p-МОП   ·   объёмный кремний","p-МОП   ·   КНИ, плавающее тело","p-МОП   ·   КНИ, контакт тела");
        tabs.SetBounds(9,53,350,479);tabs.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Bottom;
        tabs.Font=Small;left.Controls.Add(tabs);ControlsForRun();
        ActionAt(left,calculate,"Рассчитать",12,541,173,Teal,Calculate).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        ActionAt(left,new Button(),"Сохранить JSON",194,541,159,Slate,SaveInput).Anchor=AnchorStyles.Left|AnchorStyles.Bottom;
        status.SetBounds(14,582,342,63);status.Font=Small;status.ForeColor=Slate;
        status.TextAlign=ContentAlignment.MiddleLeft;status.Anchor=AnchorStyles.Left|AnchorStyles.Bottom;left.Controls.Add(status);
        Choice(this,chart,402,83,336,"Ток стока и полоса прибора","Токи четырёх выводов","Заряд на выводах","Баланс носителей",
            "Передаточная характеристика","Подпороговая область","Выходная характеристика","Подвижность в канале",
            "Плотность созданных пар","Потенциал при пике тока","Остаточные центры в Si","Нагрузка и напряжение",
            "Teng   ·   исток при 1 В","Teng   ·   исток при 0 В",
            "Оптический нагрев","Энергия и работа источников","Температура в сечении","Повторный тест после выдержки",
            "Электроны при пике тока","Дырки при пике тока","Электроны в конце окна","Дырки в конце окна");
        caption.SetBounds(748,79,422,34);caption.TextAlign=ContentAlignment.MiddleRight;
        caption.Font=Bold;caption.ForeColor=Slate;caption.Anchor=AnchorStyles.Top|AnchorStyles.Right;Controls.Add(caption);
        for(int i=0;i<4;i++){
            int x=402+i*195;
            var spot=new Panel{BackColor=Color.White};spot.SetBounds(x,124,186,74);Controls.Add(spot);
            string[] headings={"Создано пар","Пик ΔI стока","Заряд стока","ΔVₜ   ·   сценарий"};
            LabelAt(spot,headings[i],12,4,162,25,Small,Slate);
            facts[i]=LabelAt(spot,"",11,25,172,40,Title,i==3?MosPlot.Rust:Ink);
        }
        plot.SetBounds(402,211,771,428);plot.Anchor=AnchorStyles.Left|AnchorStyles.Top|AnchorStyles.Right|AnchorStyles.Bottom;
        Controls.Add(plot);
        description.SetBounds(406,646,763,83);description.Font=Regular;description.ForeColor=Slate;
        description.TextAlign=ContentAlignment.MiddleLeft;description.Anchor=AnchorStyles.Bottom|AnchorStyles.Left|AnchorStyles.Right;
        Controls.Add(description);
        foreach(var name in tables)archive[name]=Model.Read(name+"37");
        archive["comparison"]=Model.Read("comparison37");
        scenario.SelectedIndexChanged+=delegate{if(!updating)Reference(false);};
        chart.SelectedIndexChanged+=delegate{ShowChart();};
        ticker.Interval=350;ticker.Tick+=Watch;
        FormClosing+=delegate{Stop();};FormClosed+=delegate{ticker.Dispose();};
        scenario.SelectedIndex=1;
    }
    void Reference(bool reset){
        if(reset){
            updating=true;
            foreach(var c in fields.Values){
                if(c is ComboBox)((ComboBox)c).SelectedIndex=Int32.Parse((string)c.Tag);
                else c.Text=(string)c.Tag;
            }
            updating=false;
        }
        if(reset)isP=false;
        if(isP!=(scenario.SelectedIndex>=3)){
            updating=true;isP=!isP;
            foreach(string k in new[]{"device.gate_V","device.drain_V","device.body_V","device.back_V","device.work_V","aging.vg0_V","aging.vg1_V","aging.vd1_V"}){
                double v;
                if(Double.TryParse(fields[k].Text.Trim().Replace(',','.'),NumberStyles.Float,CultureInfo.InvariantCulture,out v))fields[k].Text=F(-v);
            }
            string value=fields["device.acceptors_cm3"].Text;
            fields["device.acceptors_cm3"].Text=fields["device.donors_cm3"].Text;fields["device.donors_cm3"].Text=value;
            updating=false;
        }
        var id=ids[scenario.SelectedIndex];
        data=tables.ToDictionary(k=>k,k=>archive[k].Where(r=>r["name"]==id).ToList());
        LayerChoices(null);
        lastResult=null;folder.Enabled=false;
        if(!modified||reset){
            modified=false;status.ForeColor=Slate;
            status.Text="Встроенный пример. Для нового расчёта нужен локальный Node.js 22 или новее.";
        }else Changed(null,null);
        ShowChart();
    }
    void ShowChart(){
        if(data==null||chart.SelectedIndex<0)return;
        Row s=data["metrics"].First();int i=chart.SelectedIndex;
        string time="Время, пс    /    шкала sign(t) · log₁₀(1 + |t|)";
        string table="trace",axis="t_ps",keys="",titles="",unit="",txt="";
        double factor=1;
        switch(i){
            case 0:keys="dID_mA readD_mA";titles="Сток|Измеритель";unit="мкА";factor=1000;
                txt="Показаны приращения относительно темнового тока. Полоса измерителя "+Num(N(s,"bandwidth_GHz"))+" ГГц. Нулевая полоса отключает фильтр.";break;
            case 1:keys="dID_mA dIS_mA dIG_mA dIB_mA";titles="Сток|Исток|Затвор|Тело";unit="мкА";factor=1000;
                txt="Положительный ток направлен в прибор. На затворе течёт ток смещения. В КНИ контакт тела и задний затвор объединены в одном канале измерения.";break;
            case 2:keys="QD_fC QS_fC QG_fC QB_fC";titles="Сток|Исток|Затвор|Тело";unit="фКл";
                txt="Интегралы добавочного тока за конечное окно. Первичный заряд пар равен "+Num(N(s,"charge_fC"))+" фКл. Источники смещения могут вносить дополнительный заряд.";break;
            case 3:keys="excess_e excess_h captured";titles="Электроны|Дырки|Захват";unit="частиц";
                txt="Показано изменение числа свободных электронов, дырок и занятых центров в расчётной области.";break;
            case 4:case 5:
                table="transfer";axis="gate_V";time="Напряжение затвора, В";keys="before_mA after_mA";
                titles="До|После";unit=i==4?"мкА":"lg |I|, А";factor=i==4?1000:.001;
                txt="Порог определяется при заданном токе. Сдвиг ВАХ зависит от долей создания центров и добавочного заряда оксида. Эти параметры требуют калибровки.";break;
            case 6:table="output";axis="drain_V";time="Напряжение стока, В";keys="before_mA after_mA";
                titles="До|После";unit="мкА";factor=1000;txt="После релаксации пересчитаны потенциал, заполнение центров и ток при VGS = "+Num(N(s,"gate_V"))+" В.";break;
            case 7:table="transfer";axis="gate_V";time="Напряжение затвора, В";keys="beforeMu afterMu";
                titles="До|После";unit="см²/В·с";txt="Низкополевая подвижность носителей усреднена по концентрации под затвором. Рассеяние на центрах задаётся отдельно.";break;
            case 8:table="fields";keys="generated_cm3";unit="см⁻³";txt="Генерация за всю серию. Усреднение по ширине прибора. Координата фокуса задана от верхней границы Si.";break;
            case 9:table="fields";keys="peakPhi_mV";unit="мВ";txt="Изменение потенциала относительно темнового состояния в момент максимума модуля добавочного тока стока.";break;
            case 10:table="fields";keys="created_cm3";unit="см⁻³";txt="Только дополнительные объёмные центры для заданного сценария. Поверхностные центры приводятся в отдельном столбце CSV.";break;
            case 11:keys="load_mV";titles="Напряжение";unit="мВ";txt="Отклонение от заданного смещения нагруженного вывода. При нулевом сопротивлении источник фиксирует напряжение.";break;
            case 17:keys="dID_mA postD_mA";titles="До|После";unit="мкА";factor=1000;
                txt="Одинаковое воздействие до и после образования центров по сценарию. Из каждой кривой вычтен собственный темновой ток.";break;
            case 18:case 19:case 20:case 21:
                table="fields";unit="см⁻³";keys=(i<20?"peak":"final")+(i%2==0?"Dn_cm3":"Dp_cm3");
                txt="Изменение концентрации "+(i%2==0?"электронов":"дырок")+" относительно темнового состояния "+
                    (i<20?"при максимуме модуля добавочного тока стока.":"в конце расчёта.")+" Синим показано уменьшение, рыжим — рост.";break;
            case FirstLayer:case FirstLayer+2:table="layers";axis="mid_nm";time=splitAxis=="z"?"Глубина в кремнии, нм":"Координата вдоль канала, нм";
                keys=i==FirstLayer?"QD_fC":"per_um";titles="Вклад области";unit=i==FirstLayer?"фКл":"фКл/мкм";
                txt=i==FirstLayer?"Генерация включена в одной области. Ширины интервалов различны. Сравните с графиком «Вклад на единицу длины».":"Заряд стока от генерации в каждой области разделён на её ширину. Точки расположены в серединах интервалов. Границы приведены в CSV.";break;
            case FirstLayer+1:table="currents";keys="full_mA sum_mA";titles="Весь прибор|Сумма по областям";unit="мкА";factor=1000;
                txt="Сравнение полного расчёта и суммы отдельных откликов. Разница интегралов "+Num(N(data["currents"].Last(),"error_fC"))+" фКл. Различие показывает нарушение суперпозиции.";break;
            case 14:keys="dT_K channel_K";titles="Максимум|Под затвором";unit="мК";factor=1000;
                txt="Нагрев от оптического источника. Учитываются перенос энергии возбуждения, передача её решётке и теплоотвод к контактам.";break;
            case 15:keys="hot_fJ lattice_fJ outHeat_fJ work_fJ";titles="Возбуждение|Решётка|Отвод|Работа";unit="фДж";
                txt="Работа смещения показана отдельно. В ней есть изменение энергии электрического поля. Тепловой источник задаётся на вкладке «Расчёт».";
                if(data["trace"][0].ContainsKey("fca_fJ")){
                    keys="hot_fJ lattice_fJ outHeat_fJ fca_fJ";titles="Возбуждение|Решётка|Отвод|Друде";
                    txt="Друде — накопленная энергия, поглощённая свободными носителями в Si. Она уже включена в тепловой баланс. Работа источников доступна в CSV.";
                }
                break;
            case 16:table="fields";keys="peakTemperature_K";unit="мК";factor=1000;
                txt="Пиковое повышение температуры от оптического источника. В каждой ячейке максимум ищется независимо.";break;
            case 12:case 13:table="comparison";axis="time_ps";time="Время, пс";keys="signal_mA fit_mA";titles="Опыт|Аппроксимация";unit="мА";
                txt="Teng и соавт., рис. 1. Исток КНИ, 1260 нм, 150 фс, 121 пДж. Подгонка до 1500 пс. Справа проверка на отложенных данных. Панель не зависит от настроек слева.";break;
        }
        bool measured=table=="comparison";
        plot.Data=measured?archive["comparison"].Where(r=>N(r,"gate_V")==13-i).ToList():data[table];
        if(i==17){
            var joint=new List<Row>();
            for(int j=0;j<data["trace"].Count;j++){
                var row=new Row(data["trace"][j]);
                row.Add("postD_mA",data["post"][j]["dID_mA"]);
                joint.Add(row);
            }
            plot.Data=joint;
        }
        plot.Kind=i;plot.Time=table=="trace"||table=="currents";plot.Map=table=="fields";plot.Signed=i==9||(i>=18&&i<FirstLayer);
        plot.Axis=axis;plot.XName=time;plot.Units=unit;plot.Mult=factor;
        plot.Keys=keys.Split(' ');plot.Names=titles.Split('|');
        plot.Message="Наведите указатель на кривую, чтобы увидеть значения";
        string info=N(s,"strong")!=0?"Проверьте приближение слабого поля. ":"";
        if(N(s,"open")!=0&&i<4)info+="К концу окна ток ещё не восстановился. ";
        if(N(s,"born")<100&&N(s,"born")>0&&i<4)info+="Мало пар, показано среднее. ";
        description.Text=(measured?"":info)+txt;description.ForeColor=(!measured&&info.Length>0)?MosPlot.Rust:Slate;
        caption.Text=measured?"Архив измерений   /   VGS = "+(13-i)+" В":
            Num(N(s,"lambda_nm"))+" нм    ·    "+Num(N(s,"energy_pJ"))+
            (N(s,"second_pJ")>0?" + "+Num(N(s,"second_pJ")):"")+" пДж    ·    "+Num(N(s,"tail_ps")/1000)+" нс";
        facts[0].Text=N(s,"born").ToString("G4");
        facts[1].Text=(N(s,"peak_mA")*1e3).ToString("G4")+" мкА";
        facts[2].Text=N(s,"QD_fC").ToString("G4")+" фКл";
        facts[3].Text=String.IsNullOrEmpty(s["shift_mV"])?"Вне ВАХ":N(s,"shift_mV").ToString("G4")+" мВ";
        for(int j=0;j<4;j++)facts[j].Parent.Visible=!measured;
        plot.Top=measured?124:211;plot.Height=ClientSize.Height-109-plot.Top;
        plot.Invalidate();
    }
    internal static string Csv(List<Row> rows){
        var keys=rows.First().Keys.Where(k=>k!="name").ToArray();
        var text=new StringBuilder();text.AppendLine(String.Join(",",keys));
        foreach(var r in rows)text.AppendLine(String.Join(",",keys.Select(k=>r[k])));
        return text.ToString();
    }
    void Notify(Exception error){MessageBox.Show(this,error.Message,"МОП",MessageBoxButtons.OK,MessageBoxIcon.Warning);}
    void SaveInput(object sender,EventArgs e){
        try{
            string s=json.Serialize(Input());
            using(var d=new SaveFileDialog{Filter="MOS 2D|*.json",FileName="experiment.json"})
                if(d.ShowDialog(this)==DialogResult.OK)File.WriteAllText(d.FileName,s,new UTF8Encoding(false));
        }catch(Exception err){Notify(err);}
    }
    void Export(object sender,EventArgs e){
        try{
            using(var d=new SaveFileDialog{Filter="CSV|*.csv",FileName="mos-"+chart.SelectedIndex+".csv"})
                if(d.ShowDialog(this)==DialogResult.OK)File.WriteAllText(d.FileName,Csv(plot.Data),new UTF8Encoding(false));
        }catch(Exception err){Notify(err);}
    }
    void OpenFolder(object sender,EventArgs e){
        try{if(Directory.Exists(lastResult))Process.Start(new ProcessStartInfo(lastResult){UseShellExecute=true});}
        catch(Exception err){Notify(err);}
    }
    internal static string Node(){
        foreach(string value in (Environment.GetEnvironmentVariable("PATH")??"").Split(';')){
            string dir=value.Trim().Trim('"');
            if(dir.Length<3||dir[1]!=':'||dir[2]!='\\')continue;
            string file=Path.Combine(dir,"node.exe");
            if(File.Exists(file))return file;
        }
        throw new FileNotFoundException("Для пересчёта нужен локальный Node.js 22+ в PATH. Можно сохранить задание JSON.");
    }
    static string Quote(string s){return "\""+s+"\"";}
    void Busy(bool busy){
        scenario.Enabled=tabs.Enabled=openInput.Enabled=fitButton.Enabled=!busy;
        calculate.Text=busy?"Остановить":"Рассчитать";
        if(busy)ticker.Start();else ticker.Stop();
    }
    void Start(string target,string curve=null){
        bool fit=curve!=null;
        var source=Input();
        if(fit){
            source.Remove("time");source.Remove("heat");source.Remove("partition");
            ((Options)source["aging"]).Remove("testPulse");
        }
        string payload=json.Serialize(source);
        string exe=Node(),solver=Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"MOS-Solve.cjs");
        if(!File.Exists(solver))throw new FileNotFoundException("Положите MOS-Solve.cjs рядом с приложением.");
        Directory.CreateDirectory(target);
        string file=Path.Combine(target,"experiment.json");
        directory=Path.Combine(target,"result");
        File.WriteAllText(file,payload,new UTF8Encoding(false));
        string args=Quote(solver)+(fit?" identify ":" mos2d ")+Quote(file)+" "+Quote(directory);
        if(fit)args+=" "+Quote(curve);
        var setup=new ProcessStartInfo(exe,args){
            UseShellExecute=false,CreateNoWindow=true,WorkingDirectory=target,
            RedirectStandardOutput=true,RedirectStandardError=true,StandardErrorEncoding=Encoding.UTF8};
        pendingFit=fit;job=Process.Start(setup);
        job.OutputDataReceived+=delegate{};job.BeginOutputReadLine();
        Busy(true);status.ForeColor=Slate;
        status.Text=fit?"Подбор по измеренным токам на CPU. В зависимости от сетки займёт несколько минут.":"Расчёт на CPU. Отображается предыдущий результат.";
    }
    void Calculate(object sender,EventArgs e){
        if(job!=null){Stop();return;}
        try{
            Start(NewFolder());
        }catch(Exception err){Notify(err);}
    }
    void Stop(){
        Busy(false);
        if(job==null)return;
        try{if(!job.HasExited)job.Kill();}
        catch(InvalidOperationException){}
        finally{job.Dispose();job=null;}
        status.ForeColor=MosPlot.Rust;status.Text="Расчёт остановлен. Отображаются предыдущие данные.";
    }
    List<Row> LoadTable(string path,string key){
        if(new FileInfo(path).Length>32000000)throw new InvalidDataException("Слишком большая таблица");
        var output=new List<Row>();
        var needed=key=="points"?new[]{"gate_V","drain_V","holdout","logMeasured","logModel","residual"}:
            key=="layers"?new[]{"mid_nm","QD_fC","per_um"}:key=="currents"?new[]{"t_ps","sum_mA","full_mA","error_fC"}:
            archive[key][0].Keys.Where(k=>k!="name").ToArray();
        using(var reader=new StreamReader(path,Encoding.UTF8)){
            string head=reader.ReadLine();if(head==null)throw new InvalidDataException(key);
            var keys=head.Split(',');
            if(needed.Except(keys).Any()||keys.Distinct().Count()!=keys.Length)throw new InvalidDataException("Столбцы "+key);
            while(!reader.EndOfStream){
                string line=reader.ReadLine();
                if(String.IsNullOrWhiteSpace(line))continue;
                var cells=line.Split(',');var row=new Row();
                if(cells.Length!=keys.Length||output.Count>=100000)throw new InvalidDataException(key);
                for(int i=0;i<keys.Length;i++){
                    if((key=="metrics"||key=="layers"&&!needed.Contains(keys[i]))&&cells[i]==""){row[keys[i]]="";continue;}
                    double number=Double.Parse(cells[i],NumberStyles.Float,CultureInfo.InvariantCulture);
                    if(Double.IsNaN(number)||Double.IsInfinity(number))throw new InvalidDataException(key);
                    row[keys[i]]=F(number);
                }
                output.Add(row);
            }
        }
        if(output.Count<(key=="metrics"?1:2))throw new InvalidDataException(key);
        return output;
    }
    void Finish(string verifyFit=null){
        job.WaitForExit();int code=job.ExitCode;
        string error=job.StandardError.ReadToEnd();
        job.Dispose();job=null;Busy(false);
        if(code!=0)throw new InvalidDataException("Проверьте параметры. "+error.Trim());
        if(pendingFit){DisplayFit(verifyFit);return;}
        var next=tables.ToDictionary(k=>k,k=>LoadTable(Path.Combine(directory,k+".csv"),k));
        if(next["post"].Count!=next["trace"].Count)throw new InvalidDataException("Проверьте сетку повторного измерения");
        string split=LoadLayers(next);
        data=next;LayerChoices(split);lastResult=directory;folder.Enabled=true;modified=false;
        status.ForeColor=Teal;status.Text="Расчёт завершён. Таблицы CSV и условия опыта доступны по кнопке «К результатам».";
        if(chart.SelectedIndex==12||chart.SelectedIndex==13)chart.SelectedIndex=0;
        ShowChart();
    }
    void Watch(object sender,EventArgs e){
        if(job==null||!job.HasExited)return;
        try{Finish();}
        catch(Exception ex){Stop();status.ForeColor=MosPlot.Rust;status.Text="Ошибка расчёта. Сохранены предыдущие данные.";Notify(ex);}
    }
    void Snapshot(string file){
        using(var bitmap=new Bitmap(Width,Height)){
            DrawToBitmap(bitmap,new Rectangle(0,0,Width,Height));
            bitmap.Save(file,ImageFormat.Png);
        }
    }
    public void Verify(string path){
        Show();Application.DoEvents();
        string[] names={"current","terminals","charge","balance","transfer","log","out","mobility","pairs","potential","sites","load","teng","teng-off","thermal","work","heatmap","retest","dn","dp","end-n","end-p"};
        for(int k=0;k<ids.Length;k++){
            scenario.SelectedIndex=k;
            for(int i=0;i<names.Length;i++){
                chart.SelectedIndex=i;Refresh();Application.DoEvents();
                if(plot.Data.Count<2||plot.Keys.Any(s=>!plot.Data[0].ContainsKey(s)))throw new InvalidDataException(names[i]);
                if(k!=1&&!(k==0&&(i==8||i==9))&&!(k==4&&i==4))continue;
                if(k==1&&(i==8||i==9))continue;
                tabs.SelectedIndex=i==10||i==17?3:i==8||i==9||i==7?2:i==14||i==15?4:0;
                Refresh();
                string file=Path.Combine(path,k==4?"mos-pmos":"mos-"+names[i]);
                Snapshot(file+".png");
                File.WriteAllText(file+".csv",Csv(plot.Data));
            }
        }
        chart.SelectedIndex=0;scenario.SelectedIndex=0;Reference(true);
        fields["device.nx"].Text="10";fields["device.access"].Text="3";fields["device.nz"].Text="8";
        fields["light.energy_pJ"].Text="20,5";fields["aging.points"].Text="5";
        fields["aging.outputPoints"].Text="4";fields["time.resistance_ohm"].Text="50";
        ((ComboBox)fields["second"]).SelectedIndex=1;
        ((ComboBox)fields["partition.axis"]).SelectedIndex=1;
        ((ComboBox)fields["fca.mode"]).SelectedIndex=2;
        fields["partition.bins"].Text="4";
        string payload=json.Serialize(Input());
        Restore("{\"device\":{\"channel\":\"p\"}}");
        if(!isP||fields["aging.volumeFraction"].Text!="0")throw new InvalidDataException("pMOS defaults");
        bool rejected=false;
        try{Restore("{\"light\":{\"unknown\":1}}");}catch(InvalidDataException){rejected=true;}
        if(!rejected||!isP)throw new InvalidDataException("Import validation");
        Restore(payload);
        if(json.Serialize(Input())!=payload)throw new InvalidDataException("MOS JSON roundtrip");
        Start(Path.Combine(path,"live-"+Guid.NewGuid().ToString("N")));
        if(!job.WaitForExit(120000)){Stop();throw new TimeoutException("MOS experiment");}
        Finish();
        if(data["transfer"].Count!=5||N(data["metrics"][0],"energy_pJ")!=20.5||N(data["metrics"][0],"second_pJ")!=35)
            throw new InvalidDataException("Failed live experiment");
        if(chart.SelectedIndex!=FirstLayer+2||plot.Data.Count!=4)throw new InvalidDataException("Missing layer result");
        tabs.SelectedIndex=5;
        for(int i=FirstLayer;i<=FirstLayer+2;i++){
            chart.SelectedIndex=i;Refresh();Application.DoEvents();
            string file=Path.Combine(path,i==FirstLayer?"mos-layers":i==FirstLayer+1?"mos-superposition":"mos-density");
            Snapshot(file+".png");
            File.WriteAllText(file+".csv",Csv(plot.Data));
        }
        chart.SelectedIndex=0;
        File.WriteAllText(Path.Combine(path,"mos-live.csv"),Csv(data["trace"]));
        chart.SelectedIndex=15;Refresh();Application.DoEvents();
        Snapshot(Path.Combine(path,"mos-fca.png"));
        tabs.SelectedIndex=1;chart.SelectedIndex=11;Refresh();Application.DoEvents();
        Snapshot(Path.Combine(path,"mos-load.png"));
        VerifyFit(path);
        Restore(File.ReadAllText(Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"examples","borzdov37.json")));
        Start(Path.Combine(path,"gate-"+Guid.NewGuid().ToString("N")));
        if(!job.WaitForExit(120000)){Stop();throw new TimeoutException("Gate illumination");}
        Finish();
        tabs.SelectedIndex=0;chart.SelectedIndex=0;Refresh();Application.DoEvents();
        Snapshot(Path.Combine(path,"mos-borzdov.png"));
        File.WriteAllText(Path.Combine(path,"mos-borzdov.csv"),Csv(data["trace"]));
        chart.SelectedIndex=19;tabs.SelectedIndex=2;Refresh();Application.DoEvents();
        Snapshot(Path.Combine(path,"mos-channel.png"));
        File.WriteAllText(Path.Combine(path,"mos-channel.csv"),Csv(plot.Data));
        Hide();
    }
}
}
