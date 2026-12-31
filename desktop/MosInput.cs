// Input editor and optional partition diagnostics for the desktop laboratory.
using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Windows.Forms;
using System.Collections.Generic;
using System.Globalization;
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;

namespace MosStudio {
sealed partial class MosLab {
    readonly Button openInput=new Button();
    string splitAxis;
    void MoreSettings(){
        var e=Page("Ещё");
        Parameter(e,"partition.axis","Разложение","0","Выкл.","Глубина z","Вдоль x");
        Parameter(e,"partition.bins","Число областей","8");
        Parameter(e,"light.interference","Отражения","0","Волны","Лучи, β = 0");
        Parameter(e,"light.quadrature","Узлы квадратуры","8");
        Parameter(e,"light.angleOrder","Угловые узлы","24");
        Parameter(e,"light.radialSamples","Радиальные узлы","32");
        Parameter(e,"light.oxide_n","Показатель оксида","1.45");
        Parameter(e,"device.dielectric","Диэлектрик, εᵣ","3.9");
        Parameter(e,"device.speed_n","Скорость e, см/с","1e7");
        Parameter(e,"device.speed_p","Скорость h, см/с","8e6");
        Parameter(e,"device.scatter_cm2","Рассеяние, см⁻²","1e12");
        Parameter(e,"device.scatter_cm3","Рассеяние, см⁻³","3e17");
        Parameter(e,"device.auger_cm6","Оже, см⁶/с","3.8e-31");
        Parameter(e,"device.radiative_cm3","Излучение, см³/с","1e-14");
        Parameter(e,"device.level_eV","Уровень Et − Ei, эВ","0");
        Parameter(e,"device.sigma_n","Сечение e, см²","1e-15");
        Parameter(e,"device.sigma_p","Сечение h, см²","1e-15");
        Parameter(e,"device.thermalSpeed","Тепловая скорость, см/с","1e7");
        Parameter(e,"heat.capacity","Теплоёмк., Дж/(см³·К)","1.63");
        Parameter(e,"heat.oxideConductivity","Оксид, Вт/(м·К)","1.4");
        Parameter(e,"heat.gate","Затвор","0","Теплоотвод","Изоляция");
        Parameter(e,"heat.back","Тыльная сторона","0","Теплоотвод","Изоляция");
        Parameter(e,"heat.contacts","Исток и сток","0","Теплоотвод","Изоляция");
        Parameter(e,"fca.mode","Поглощение носит.","0","Выкл.","Темновое","Динамика");
        Parameter(e,"fca.mass_n","Масса e / m₀","0.26");
        Parameter(e,"fca.mass_p","Масса h / m₀","0.39");
        Parameter(e,"fca.tau_n_fs","Столкновения e, фс","50");
        Parameter(e,"fca.tau_p_fs","Столкновения h, фс","25");
        LabelAt(e,"Разложение добавляет отдельное решение для каждой группы ячеек. Три новых графика появятся после расчёта. Число областей от 2 до числа ячеек по выбранной оси.",11,1000,313,107,Small,Slate);
    }
    static string[] Choices(string k){
        switch(k){
            case "shape":return new[]{"gauss","ring","super","flat","inverse","gate"};
            case "side":return new[]{"back","front"};
            case "objective":return new[]{"paraxial","vector"};
            case "interference":return new[]{"wave","rays"};
            case "polarization":return new[]{"circular","x","y"};
            case "source":return new[]{"excess","total"};
            case "terminal":return new[]{"D","S"};
            case "gate":case "back":case "contacts":return new[]{"sink","adiabatic"};
            case "axis":return new[]{"","z","x"};
            case "mode":return new[]{"","dark","dynamic"};
            default:throw new InvalidDataException(k);
        }
    }
    string LoadLayers(Dictionary<string,List<Row>> next){
        int axis=((ComboBox)fields["partition.axis"]).SelectedIndex;
        if(axis==0)return null;
        foreach(string name in new[]{"layers","currents"})next[name]=LoadTable(Path.Combine(directory,name+".csv"),name);
        return Choices("axis")[axis];
    }
    const int FirstLayer=22;
    void LayerChoices(string axis){
        if(chart.SelectedIndex>=FirstLayer)chart.SelectedIndex=0;
        splitAxis=axis;
        while(chart.Items.Count>FirstLayer)chart.Items.RemoveAt(chart.Items.Count-1);
        if(axis==null)return;
        chart.Items.Add(axis=="z"?"Вклад областей по глубине":"Вклад областей вдоль канала");
        chart.Items.Add("Проверка суммы откликов");
        chart.Items.Add("Вклад на единицу длины");
        chart.SelectedIndex=FirstLayer+2;
    }
    void LoadInput(object sender,EventArgs e){
        try{
            using(var d=new OpenFileDialog{Filter="MOS 2D|*.json",CheckFileExists=true}){
                if(d.ShowDialog(this)!=DialogResult.OK)return;
                if(new FileInfo(d.FileName).Length>262144)throw new InvalidDataException("Слишком большой файл задания");
                Restore(File.ReadAllText(d.FileName,Encoding.UTF8));
            }
        }catch(Exception err){Notify(err);}
    }
    static Options ObjectOf(object item,string name){
        var v=item as Options;
        if(v==null)throw new InvalidDataException("Ожидается объект JSON в поле "+name);
        return v;
    }
    static string Option(Options options,string k,string preset,params string[] allowed){
        object value;
        if(!options.TryGetValue(k,out value))return preset;
        string key=value as string;
        if(!allowed.Contains(key))throw new InvalidDataException("Проверьте "+k);
        return key;
    }
    // Parse and validate every value before replacing a pending experiment.
    void Restore(string text){
        var raw=ObjectOf(json.DeserializeObject(text),"JSON");
        string mode=Option(raw,"mode","all","all","pulse");
        if(mode=="pulse"&&raw.ContainsKey("aging"))throw new InvalidDataException("pulse и aging несовместимы");
        var dev=raw.ContainsKey("device")?ObjectOf(raw["device"],"device"):new Options();
        bool holes=Option(dev,"channel","n","n","p")=="p";
        bool bulk=Option(dev,"stack","soi","soi","bulk")=="bulk";
        bool tied=Option(dev,"body",bulk?"tied":"floating","floating","tied")=="tied";
        if(bulk&&!tied)throw new InvalidDataException("Объёмному Si требуется контакт тела");
        var input=new Dictionary<string,string>();
        // JSON without a damage model must not introduce the demonstration yields.
        input["aging.pulses"]="1";
        input["aging.volumeFraction"]="0";input["aging.interfaceFraction"]="0";
        foreach(var group in raw){
            if(group.Key=="mode")continue;
            if(!new[]{"device","time","light","aging","heat","partition"}.Contains(group.Key))
                throw new InvalidDataException("Ожидается задание mos2d. Проверьте раздел "+group.Key);
            var section=ObjectOf(group.Value,group.Key);
            if(group.Key=="partition"){
                if(!section.ContainsKey("axis"))input["partition.axis"]="1";
                if(!section.ContainsKey("bins"))throw new InvalidDataException("Для окна МОП укажите partition.bins");
            }
            foreach(var pair in section){
                string key=group.Key+"."+pair.Key;
                if(key=="device.channel"||key=="device.stack"||key=="device.body")continue;
                if(key=="light.second"){
                    input["second"]="1";input["second.fwhm_ps"]="0.43";
                    input["second.waist_um"]="1.63";input["second.focus_um"]="0.06";
                    foreach(var node in ObjectOf(pair.Value,key))Assign(input,"second."+node.Key,node.Value);
                }else if(key=="heat.fca"){
                    input["fca.mode"]="2";
                    foreach(var node in ObjectOf(pair.Value,key))Assign(input,"fca."+node.Key,node.Value);
                }else if(key=="time.detail")Option(section,"detail","full","trace","full","summary");
                else if(key=="time.shotSeed"&&Object.Equals(pair.Value,0))continue;
                else if(key=="aging.testPulse"&&pair.Value is bool)continue;
                else Assign(input,key,pair.Value);
            }
        }
        updating=true;
        scenario.SelectedIndex=(holes?3:0)+(bulk?0:tied?2:1);
        Reference(true);
        updating=true;
        try{
            foreach(var item in input){
                Control c=fields[item.Key];
                if(c is ComboBox)((ComboBox)c).SelectedIndex=Int32.Parse(item.Value);
                else c.Text=item.Value;
            }
        }finally{updating=false;}
        modified=true;status.ForeColor=MosPlot.Rust;
        status.Text="Задание загружено. Нажмите «Рассчитать». Пока показан встроенный пример. Окно всегда включает ВАХ и повторную пробу.";
    }
    void Assign(Dictionary<string,string> input,string key,object value){
        Control c;
        if(!fields.TryGetValue(key,out c))throw new InvalidDataException("Параметр доступен только в консоли или неизвестен — "+key);
        if(c is ComboBox){
            int index=Array.IndexOf(Choices(key.Split('.')[1]),value as string);
            if(index<0||index>=((ComboBox)c).Items.Count||index==0&&(key=="partition.axis"||key=="fca.mode"))throw new InvalidDataException(key);
            input[key]=index.ToString();
        }else{
            if(!(value is int||value is long||value is double||value is decimal))throw new InvalidDataException(key);
            double number=Convert.ToDouble(value,CultureInfo.InvariantCulture);
            if(Double.IsInfinity(number)||Double.IsNaN(number)||key=="partition.bins"&&(number<2||Math.Truncate(number)!=number))
                throw new InvalidDataException(key);
            input[key]=F(number);
        }
    }
}
}
