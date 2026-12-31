using System;
using System.IO;
using System.Linq;
using System.Text;
using System.Diagnostics;
using System.Globalization;
using System.Drawing;
using System.Windows.Forms;
using System.Reflection;
using System.Web.Script.Serialization;
using System.Collections.Generic;
using Row=System.Collections.Generic.Dictionary<string,string>;
using Options=System.Collections.Generic.Dictionary<string,object>;

namespace MosStudio {
sealed partial class EmcLab {
    readonly JavaScriptSerializer json=new JavaScriptSerializer{MaxJsonLength=2000000};
    readonly Dictionary<string,TextBox> edits=new Dictionary<string,TextBox>();
    readonly Dictionary<string,string> captions=new Dictionary<string,string>();
    readonly Dictionary<string,List<Row>> current=new Dictionary<string,List<Row>>();
    readonly Timer ticker=new Timer();
    Options basis;
    readonly CheckBox relax=new CheckBox();
    readonly CheckBox split=new CheckBox(),frozen=new CheckBox();
    readonly ComboBox repeats=new ComboBox(),workers=new ComboBox(),pairs=new ComboBox();
    readonly ComboBox reservoir=new ComboBox();
    static readonly string[] pairModes={"none","packets","electrons","mobile"};
    static readonly string[] contactModes={"mb","fd"};
    Process job;
    string pending,last;
    string personalBias;
    volatile string message;
    bool filling;
    void Entry(TabPage page,string key,string text){
        int y=9+page.Controls.Count/2*38;
        TextAt(page,text,11,y,190,27,regular,ink);
        var edit=new TextBox{Font=regular};edit.SetBounds(202,y+1,108,27);
        page.Controls.Add(edit);edits[key]=edit;captions[key]=text;
        edit.TextChanged+=delegate{Edited();};
    }
    void Parameters(){
        var device=Page("Прибор");
        Entry(device,"device.gate_V","Затвор, В");
        Entry(device,"device.drain_V","Сток, В");
        Entry(device,"device.gate_nm","Длина затвора, нм");
        Entry(device,"device.extension_nm","Длина S или D, нм");
        Entry(device,"device.width_um","Ширина секции, мкм");
        Entry(device,"device.film_nm","Кремний, нм");
        Entry(device,"device.box_nm","Скрытый оксид, нм");
        Entry(device,"device.junction_nm","Переход, нм");
        Entry(device,"device.oxide_nm","Под затвором, нм");
        Entry(device,"device.acceptors_cm3","Акцепторы, см⁻³");
        Entry(device,"device.donors_cm3","Доноры, см⁻³");
        Entry(device,"fingers","Секций");
        Entry(device,"pitch_um","Шаг секций, мкм");
        Entry(device,"groups","Групп засветки");
        Entry(device,"device.work_V","Разность работ, В");
        Entry(device,"device.srh_ns","Время SRH в ДД, нс");
        var light=Page("Свет");
        Entry(light,"light.lambda_nm","Длина волны, нм");
        Entry(light,"light.energy_pJ","Энергия, пДж");
        Entry(light,"light.fwhm_ps","Длительность, пс");
        Entry(light,"light.waist_um","Радиус 1/e², мкм");
        Entry(light,"light.focus_um","Фокус, мкм");
        Entry(light,"light.offset_um","Смещение, мкм");
        Entry(light,"emc.bandwidth_GHz","Полоса, ГГц");
        Entry(light,"emc.resistance_ohm","Нагрузка, Ом");
        Entry(light,"emc.capacitance_fF","Ёмкость, фФ");
        TextAt(light,"Пустое поле оставляет стандартное значение решателя. В примере ICMNE задаётся равномерная засветка затвора. Радиус и фокус при этом не используются.",12,355,297,82,small,slate);
        var grid=Page("Сетка");
        Entry(grid,"device.nx","Ячеек под затвором");
        Entry(grid,"device.access","Ячеек по краям");
        Entry(grid,"device.nz","Ячеек по глубине");
        Entry(grid,"emc.dt_fs","Шаг, фс");
        Entry(grid,"emc.weight","Вес частицы");
        Entry(grid,"emc.seed","Номер генератора");
        Entry(grid,"emc.end_ps","Конец МК, пс");
        Entry(grid,"emc.relax_ps","Выход на режим, пс");
        Entry(grid,"emc.holeRate","Рассеяние дырок, ×");
        Entry(grid,"emc.bin_fs","Окно отсчёта, фс");
        relax.SetBounds(12,390,300,32);relax.Text="Продолжение дрейфом и диффузией";
        grid.Controls.Add(relax);
        relax.CheckedChanged+=delegate{Edited();};
        TextAt(grid,"Продолжение допустимо при нулевой внешней нагрузке. По умолчанию до 10 нс.",12,427,297,53,small,slate);
        var collision=Page("Кинетика");
        Entry(collision,"emc.acoustic","Акустические, ×");
        Entry(collision,"emc.phonons","Неупругие, ×");
        Entry(collision,"emc.impurities","Примесные, ×");
        Entry(collision,"emc.screen_cm3","Экранирование, см⁻³");
        Entry(collision,"emc.diffuse","Доля диффузных");
        Entry(collision,"emc.bin_meV","Шаг энергии, мэВ");
        Entry(collision,"emc.minPhoto","Мин. фотопар");
        Entry(collision,"emc.capacity","Лимит на ансамбль");
        split.SetBounds(12,317,305,32);split.Text="Два полушага поля и пролёт";
        frozen.SetBounds(12,354,305,32);frozen.Text="Фиксировать поле темнового расчёта";
        collision.Controls.Add(split);collision.Controls.Add(frozen);
        split.CheckedChanged+=delegate{Edited();};frozen.CheckedChanged+=delegate{Edited();};
        TextAt(collision,"Темновое поле служит для проверки обратной связи. В этом режиме задайте нагрузку 0 Ом.",12,391,301,59,small,slate);
        var series=Page("Серии");
        TextAt(series,"Независимые повторы",12,8,194,35,regular,ink);
        Choice(series,repeats,229,13,78,Enumerable.Range(1,12).Select(v=>v.ToString()).ToArray());
        TextAt(series,"Параллельные потоки CPU",12,50,203,35,regular,ink);
        Choice(series,workers,229,55,78,Enumerable.Range(1,8).Select(v=>v.ToString()).ToArray());
        TextAt(series,"Для сравнения с архивом Teng задайте 4 повтора с начальным номером 2027. Число потоков не меняет порядок усреднения.",12,90,298,81,small,slate);
        TextAt(series,"Столкновения носителей",12,173,297,32,bold,ink);
        Choice(series,pairs,12,212,296,"Выключены","Равные веса, без столкновений","Только электрон-электронные","Все типы пар");
        TextAt(series,"Для парного оператора используются частицы равного веса. Дробный остаток участвует в расчёте поля и фототока. Вклад остатка в статистику столкновений исключён.",12,251,300,99,small,slate);
        TextAt(series,"Снимок карты, пс",12,353,195,27,regular,ink);
        var when=new TextBox{Font=regular};when.SetBounds(218,355,90,27);
        edits["emc.snapshot_ps"]=when;captions["emc.snapshot_ps"]="Снимок карты, пс";
        when.TextChanged+=delegate{Edited();};series.Controls.Add(when);
        TextAt(series,"Укажите время от 0 до конца расчёта Монте-Карло для экспорта карт и спектров.",12,387,300,45,small,slate);
        repeats.SelectedIndexChanged+=delegate{
            if(!filling&&workers.SelectedIndex>repeats.SelectedIndex)workers.SelectedIndex=repeats.SelectedIndex;
            Edited();
        };
        workers.SelectedIndexChanged+=delegate{Edited();};
        pairs.SelectedIndexChanged+=delegate{
            if(!filling&&pairs.SelectedIndex>0)edits["emc.minPhoto"].Text="1";
            edits["emc.minPhoto"].Enabled=pairs.SelectedIndex==0;Edited();
        };
        var contacts=Page("Контакты");
        Entry(contacts,"emc.contactDonors_cm3","Доноры у контакта, см⁻³");
        Entry(contacts,"emc.contact_nm","Длина контакта, нм");
        TextAt(contacts,"Инжекция",11,85,96,28,regular,ink);
        Choice(contacts,reservoir,110,85,200,"Максвелл–Больцман","Ферми–Дирак");
        reservoir.AccessibleName="Распределение входящих носителей";
        reservoir.SelectedIndexChanged+=delegate{Edited();};
        TextAt(contacts,"Профиль доноров",12,133,296,29,bold,teal);
        TextAt(contacts,"Ноль сохраняет легирование n⁺. Другую концентрацию задайте выше уровня акцепторов, до 2·10¹⁹ см⁻³. Длина профиля с каждой стороны должна охватывать хотя бы две ячейки и помещаться в области истока или стока.",12,163,302,132,small,slate);
        TextAt(contacts,"Входящие носители",12,306,296,29,bold,teal);
        TextAt(contacts,"Выбор меняет распределение электронов и дырок, поступающих в прибор. Кинетика внутри образца остаётся классической. Параметры применяются при новом расчёте.",12,336,302,95,small,slate);
    }
    static string Format(double value){return value.ToString("R",CultureInfo.InvariantCulture);}
    void Edited(){
        if(filling)return;
        status.ForeColor=rust;status.Text="Задание изменено. График остаётся прежним до нового расчёта.";
    }
    static Options Section(Options root,string[] path){
        if(path.Length==1)return root;
        if(!root.ContainsKey(path[0]))root[path[0]]=new Options();
        var result=root[path[0]] as Options;
        if(result==null)throw new InvalidDataException("Проверьте раздел "+path[0]);
        return result;
    }
    static double ValueOr(Options values,string key,double fallback){
        object item;
        if(!values.TryGetValue(key,out item))return fallback;
        if(item==null||item is bool||item is string)throw new InvalidDataException("Проверьте число "+key+".");
        return Convert.ToDouble(item,CultureInfo.InvariantCulture);
    }
    static int CheckContacts(Options raw){
        var control=(Options)raw["emc"];
        int mode=control.ContainsKey("reservoir")?Array.IndexOf(contactModes,control["reservoir"] as string):0;
        if(mode<0)throw new InvalidDataException("Для инжекции выберите mb или fd.");
        double donors=ValueOr(control,"contactDonors_cm3",0),width=ValueOr(control,"contact_nm",25);
        if(!(donors>=0&&donors<=2e19&&width>=1&&width<=1000))
            throw new InvalidDataException("Доноры у контакта от 0 до 2·10¹⁹ см⁻³, длина от 1 до 1000 нм.");
        if(donors>0){
            var device=(Options)raw["device"];
            if(device.ContainsKey("acceptors_cm3")&&donors<=ValueOr(device,"acceptors_cm3",0))
                throw new InvalidDataException("У контакта концентрация доноров должна быть выше концентрации акцепторов.");
            if(device.ContainsKey("extension_nm")){
                double length=ValueOr(device,"extension_nm",0);
                if(width>length||device.ContainsKey("access")&&width<2*length/ValueOr(device,"access",0))
                    throw new InvalidDataException("Профиль контакта должен охватывать минимум две ячейки и помещаться в области истока или стока.");
            }
        }
        return mode;
    }
    void Apply(Options raw){
        if(raw==null||!raw.ContainsKey("device")||!raw.ContainsKey("light"))throw new InvalidDataException("Ожидается задание Монте-Карло.");
        var copy=new Dictionary<string,string>();
        foreach(var pair in edits){
            string[] keys=pair.Key.Split('.');
            var part=Section(raw,keys);
            object value;
            copy[pair.Key]=part.TryGetValue(keys.Last(),out value)?Format(Convert.ToDouble(value,CultureInfo.InvariantCulture)):"";
        }
        var control=(Options)raw["emc"];
        int injection=CheckContacts(raw);
        if(!control.ContainsKey("contactDonors_cm3"))copy["emc.contactDonors_cm3"]="0";
        if(!control.ContainsKey("contact_nm"))copy["emc.contact_nm"]="25";
        int gas=control.ContainsKey("pairs")?Array.IndexOf(pairModes,Convert.ToString(control["pairs"])):0;
        if(gas<0||gas>0&&copy["emc.minPhoto"]!="1")throw new InvalidDataException("Проверьте режим пар и minPhoto = 1.");
        int count=1,threads=1;
        if(raw.ContainsKey("replicas")){
            var plan=raw["replicas"] as Options;
            if(plan==null||plan.Keys.Any(k=>k!="count"&&k!="workers")||!plan.ContainsKey("count")||
               !Int32.TryParse(Convert.ToString(plan["count"]),out count)||count<2||count>12||
               plan.ContainsKey("workers")&&(!Int32.TryParse(Convert.ToString(plan["workers"]),out threads)||
               threads<1||threads>8||threads>count))throw new InvalidDataException("Проверьте число повторов и потоков CPU.");
        }
        string mode=control.ContainsKey("integrator")?Convert.ToString(control["integrator"]):"explicit";
        string fieldMode=control.ContainsKey("fieldMode")?Convert.ToString(control["fieldMode"]):"coupled";
        if((mode!="explicit"&&mode!="split")||(fieldMode!="dark"&&fieldMode!="coupled"))
            throw new InvalidDataException("Проверьте выбор интегратора и поля.");
        filling=true;
        try{
            basis=raw;
            foreach(var pair in edits)pair.Value.Text=copy[pair.Key];
            relax.Checked=raw.ContainsKey("continuation");
            split.Checked=mode=="split";frozen.Checked=fieldMode=="dark";
            reservoir.SelectedIndex=injection;
            repeats.SelectedIndex=count-1;workers.SelectedIndex=threads-1;pairs.SelectedIndex=gas;
        }finally{filling=false;}
    }
    Options Input(){
        var raw=json.Deserialize<Options>(json.Serialize(basis));
        foreach(var pair in edits){
            var path=pair.Key.Split('.');
            var obj=Section(raw,path);
            string text=pair.Value.Text.Trim().Replace(',','.');
            if(text==""){obj.Remove(path.Last());continue;}
            double v;
            if(!Double.TryParse(text,NumberStyles.Float,CultureInfo.InvariantCulture,out v)||Double.IsNaN(v)||Double.IsInfinity(v))
                throw new InvalidDataException("Проверьте поле «"+captions[pair.Key]+"»");
            obj[path.Last()]=v;
        }
        var controls=(Options)raw["emc"];
        controls["integrator"]=split.Checked?"split":"explicit";
        controls["fieldMode"]=frozen.Checked?"dark":"coupled";
        controls["pairs"]=pairModes[pairs.SelectedIndex];
        controls["reservoir"]=contactModes[reservoir.SelectedIndex];
        CheckContacts(raw);
        if(controls.ContainsKey("snapshot_ps")&&Convert.ToDouble(controls["snapshot_ps"])>=0)controls["detail"]="full";
        if(workers.SelectedIndex>repeats.SelectedIndex)throw new InvalidDataException("Число потоков не должно превышать число повторов.");
        if(repeats.SelectedIndex>0)raw["replicas"]=new Options{{"count",repeats.SelectedIndex+1},{"workers",workers.SelectedIndex+1}};
        else raw.Remove("replicas");
        if(relax.Checked){
            if(!raw.ContainsKey("continuation"))raw["continuation"]=new Options{{"end_ps",10000}};
        }else raw.Remove("continuation");
        return raw;
    }
    void Preset(string key,bool bias){
        using(var stream=Assembly.GetExecutingAssembly().GetManifestResourceStream(key+"38json"))
        using(var reader=new StreamReader(stream,Encoding.UTF8)){
            var raw=json.Deserialize<Options>(reader.ReadToEnd());
            if(bias){
                var d=(Options)raw["device"];d["gate_V"]=Gate;d["drain_V"]=Drain;
            }
            Apply(raw);
        }
        status.ForeColor=slate;
        status.Text=(key=="borzdov"?"ICMNE  ·  532 нм":(key=="relax"?"Teng + релаксация":"Teng")+"  ·  Uз "+Num(Gate)+" В  ·  Uст "+Num(Drain)+" В")+
            Environment.NewLine+"Ввод и архивные графики независимы.";
    }
    void Notify(Exception error){MessageBox.Show(this,error.Message,"Монте-Карло",MessageBoxButtons.OK,MessageBoxIcon.Warning);}
    void Open(object sender,EventArgs e){
        try{
            using(var d=new OpenFileDialog{Filter="EMC|*.json"}){
                if(d.ShowDialog(this)!=DialogResult.OK)return;
                if(new FileInfo(d.FileName).Length>262144)throw new InvalidDataException("Слишком большой файл.");
                Apply(json.Deserialize<Options>(File.ReadAllText(d.FileName,Encoding.UTF8)));
                status.ForeColor=slate;status.Text="Загружено задание "+Path.GetFileName(d.FileName)+". Нажмите «Рассчитать на CPU».";
            }
        }catch(Exception err){Notify(err);}
    }
    void Write(string mask,string name,Func<string> value){
        try{
            using(var d=new SaveFileDialog{Filter=mask,FileName=name}){
                if(d.ShowDialog(this)==DialogResult.OK)File.WriteAllText(d.FileName,value(),new UTF8Encoding(false));
            }
        }catch(Exception err){Notify(err);}
    }
    void Save(object sender,EventArgs e){Write("EMC|*.json","emc.json",delegate{return json.Serialize(Input());});}
    void Export(object sender,EventArgs e){Write("CSV|*.csv","emc-"+chart.SelectedIndex+".csv",delegate{return MosLab.Csv(plot.Data);});}
    void OpenFolder(object sender,EventArgs e){
        try{if(Directory.Exists(last))Process.Start(new ProcessStartInfo(last){UseShellExecute=true});}
        catch(Exception err){Notify(err);}
    }
    void Busy(bool busy){
        open.Enabled=tabs.Enabled=save.Enabled=!busy;
        run.Text=busy?"Остановить":"Рассчитать на CPU";
        if(busy)ticker.Start();else ticker.Stop();
    }
    void Calculate(object sender,EventArgs e){
        if(job!=null){Stop();return;}
        try{
            var input=Input();
            var controls=(Options)input["emc"];
            if(controls.ContainsKey("detail")&&Convert.ToString(controls["detail"])=="summary")controls["detail"]="trace";
            string exe=MosLab.Node(),solver=Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"MOS-Solve.cjs");
            if(!File.Exists(solver))throw new FileNotFoundException("Рядом с программой требуется MOS-Solve.cjs.");
            string work=MosLab.NewFolder(),file=Path.Combine(work,"input.json");
            pending=Path.Combine(work,"output");
            Directory.CreateDirectory(work);
            File.WriteAllText(file,json.Serialize(input),new UTF8Encoding(false));
            var setup=new ProcessStartInfo(exe,"\""+solver+"\" emc \""+file+"\" \""+pending+"\""){
                UseShellExecute=false,CreateNoWindow=true,WorkingDirectory=work,
                RedirectStandardOutput=true,RedirectStandardError=true,StandardErrorEncoding=Encoding.UTF8};
            message="Запуск численного ядра";
            job=Process.Start(setup);
            job.OutputDataReceived+=delegate{};
            job.ErrorDataReceived+=delegate(object src,DataReceivedEventArgs v){if(v.Data!=null)message=v.Data;};
            job.BeginOutputReadLine();job.BeginErrorReadLine();
            Busy(true);status.ForeColor=teal;status.Text=message;
        }catch(Exception ex){if(job!=null)Stop();Notify(ex);}
    }
    void Stop(){
        Busy(false);
        if(job==null)return;
        try{if(!job.HasExited)job.Kill();}
        catch(InvalidOperationException){}
        finally{job.Dispose();job=null;}
        status.ForeColor=rust;status.Text="Выполнение остановлено. Предыдущий результат сохранён.";
    }
    void Watch(object sender,EventArgs e){
        if(job==null)return;
        try{
            if(!job.HasExited){status.Text=message+Environment.NewLine+"Расчёт на CPU. Показаны предыдущие данные.";return;}
            job.WaitForExit();int code=job.ExitCode;job.Dispose();job=null;Busy(false);
            if(code!=0)throw new InvalidDataException(message);
            DisplayRun(pending);
        }catch(Exception err){Stop();status.ForeColor=rust;status.Text="Ошибка расчёта. Предыдущий результат сохранён.";Notify(err);}
    }
    static List<Row> Numeric(string dir,string key){
        string path=Path.Combine(dir,key+".csv");
        if(new FileInfo(path).Length>100000000)throw new InvalidDataException("Таблица слишком велика для просмотра.");
        var result=new List<Row>();
        using(var stream=new StreamReader(path,Encoding.UTF8)){
            string first=stream.ReadLine();
            if(first==null)throw new InvalidDataException("Пустая таблица.");
            var keys=first.Split(',');
            while(!stream.EndOfStream){
                string line=stream.ReadLine();
                if(String.IsNullOrWhiteSpace(line))continue;
                var cells=line.Split(',');
                if(cells.Length!=keys.Length)throw new InvalidDataException("Неверное число столбцов.");
                var row=new Row();
                for(int j=0;j<cells.Length;j++){
                    double value;
                    if(cells[j]!=""&&(!Double.TryParse(cells[j],NumberStyles.Float,CultureInfo.InvariantCulture,out value)||
                       Double.IsNaN(value)||Double.IsInfinity(value)))throw new InvalidDataException("Неверное число в "+key);
                    row.Add(keys[j],cells[j]);
                }
                result.Add(row);
            }
        }
        if(result.Count<(key=="metrics"?1:2))throw new InvalidDataException("Слишком мало отсчётов. Уменьшите окно отсчёта.");
        return result;
    }
    void DisplayRun(string path){
        var result=new Dictionary<string,List<Row>>();
        foreach(var k in new[]{"metrics","trace","valleys"})result[k]=Numeric(path,k);
        if(File.Exists(Path.Combine(path,"relaxation.csv")))result["relaxation"]=Numeric(path,"relaxation");
        if(File.Exists(Path.Combine(path,"fields.csv")))result["fields"]=Numeric(path,"fields").Where(r=>N(r,"group")==0).ToList();
        if(File.Exists(Path.Combine(path,"spectrum.csv")))result["spectrum"]=Numeric(path,"spectrum").Where(r=>N(r,"group")==0).ToList();
        var summary=json.Deserialize<Options>(File.ReadAllText(Path.Combine(path,"summary.json")));
        var device=(Options)((Options)summary["parameters"])["device"];
        string bias="Uз "+Num(Convert.ToDouble(device["gate_V"]))+" В   ·   Uст "+Num(Convert.ToDouble(device["drain_V"]))+" В";
        var flags=((System.Collections.IEnumerable)summary["flags"]).Cast<string>();
        string warning=null;
        if(flags.Contains("ENERGY_TABLE_EXCEEDED"))warning="Превышено 4 эВ. Частоты рассеяния ограничены краем таблицы. Количественный вывод ненадёжен.";
        else if(flags.Contains("CHECK_KCL"))warning="Проверьте баланс токов в metrics.csv. Уменьшите шаг и повторите расчёт.";
        else if(N(result["metrics"][0],"peak_ps")>=N(result["trace"].Last(),"time_ps"))
            warning="Наибольший ток в последнем отсчёте. Увеличьте время расчёта для поиска пика.";
        else if(flags.Contains("TAIL_OPEN")&&!result.ContainsKey("relaxation"))
            warning="Ток ещё не затух. Заряд относится к выбранному временному окну.";
        personalBias=bias;
        current.Clear();foreach(var pair in result)current.Add(pair.Key,pair.Value);
        last=path;folder.Enabled=true;chart.SelectedIndex=0;
        while(chart.Items.Count>archiveCount)chart.Items.RemoveAt(chart.Items.Count-1);
        chart.Items.AddRange(new[]{"Мой расчёт   ·   токи","Мой расчёт   ·   заряд","Мой расчёт   ·   носители"});
        if(current.ContainsKey("relaxation"))chart.Items.Add("Мой расчёт   ·   продолжение");
        if(current.ContainsKey("fields"))chart.Items.AddRange(new[]{"Мой расчёт   ·   потенциал","Мой расчёт   ·   электроны",
            "Мой расчёт   ·   дырки","Мой расчёт   ·   кинетическая энергия","Мой расчёт   ·   продольный ток"});
        if(current.ContainsKey("spectrum"))chart.Items.Add("Мой расчёт   ·   спектр энергий");
        chart.SelectedIndex=archiveCount;status.ForeColor=warning==null?teal:rust;
        status.Text=warning??"Расчёт завершён. Таблицы CSV и условия доступны через «К результатам».";
    }
    void Personal(int k){
        var row=current["metrics"][0];var values=current["trace"];
        Fact(0,"Создано пар",Num(Math.Round(N(row,"pairs"),2)));
        Fact(1,"Пик истока, мА",Fixed(N(row,"peak_mA")));
        Fact(2,"Заряд, фКл",Fixed(N(row,"source_fC")));
        Fact(3,"Невязка, мА",Num(N(row,"kcl_mA")));
        caption.Text=personalBias+"   /   "+Num(N(row,"dt_fs"))+" фс   /   вес "+Num(N(row,"weight"))+
            "   /   генератор "+row["seed"];
        note.Text="Одна реализация. Для оценки статистической ошибки повторите расчёт с другими номерами генератора. Заряд и пик вычислены за время кинетического расчёта.";
        if(row.ContainsKey("replicas")){
            note.Text="Число повторов "+row["replicas"]+". Пик на карточке взят по средней кривой. Среднее отдельных пиков "+
                Fixed(N(row,"peakMean_mA"))+" ± "+Fixed(N(row,"peakHalf_mA"))+" мА. Указана полуширина интервала Стьюдента 95%.";
        }
        if(k==0){
            if(row.ContainsKey("replicas"))Graph(values,"time_ps","Время, пс","мА","read_mA|std_mA","Исток, прибор|Разброс, σ",false);
            else Graph(values,"time_ps","Время, пс","мА","read_mA|deltaD_mA","Исток, прибор|Сток, исходный",false);
        }
        if(k==1)Graph(values,"end_ps","Время, пс","фКл","source_fC|read_fC","Исток|Измеритель",false);
        if(k==2)Graph(values,"end_ps","Время, пс","шт.","pairs|deltaN|deltaH","Создано пар|Электроны|Дырки",false);
        int maps=current.ContainsKey("relaxation")?4:3;
        if(k>=maps){PersonalField(k-maps);return;}
        if(k==3){
            var rows=current["relaxation"];
            Graph(rows,"time_ps","Время после центра импульса, пс   ·   логарифмический масштаб","мА","read_mA","Продолжение ДД",false);
            plot.Time=true;
            note.Text="Показан ток после переключения на дрейф и диффузию. Карточки относятся к предшествующему расчёту частиц. Конечный заряд на выходе измерителя "+Num(N(rows.Last(),"read_fC"))+" фКл.";
        }
    }
    void PersonalField(int k){
        var first=current["fields"][0];
        caption.Text=personalBias+"   /   группа 0    ·    "+Num(N(first,"time_ps"))+" пс    /    Карточки за всё окно МК";
        if(k==5){
            var spectrum=current["spectrum"];
            Graph(spectrum,"from_eV","Нижняя граница интервала энергии, эВ","шт.","N|H","Электроны|Дырки",false);
            note.Text="Число носителей в одной секции. Ширина интервала 50 мэВ. Последняя точка суммирует энергии от 4 эВ. Все группы доступны в spectrum.csv.";
            return;
        }
        string[] fields={"delta_V","n_cm3","p_cm3","excess_J_cm3","deltaJx_A_cm2"};
        string[] units={"В","см⁻³","см⁻³","Дж/см³","А/см²"};
        string[] names={"Изменение потенциала","Электроны","Дырки","Кинетическая энергия","Ток вдоль канала"};
        string[] explanation={"Изменение потенциала после вычитания темнового состояния.",
            "Абсолютная концентрация электронов в освещённой секции.","Абсолютная концентрация дырок в освещённой секции.",
            "Избыток кинетической энергии электронов и дырок. Энергия решётки сюда не входит.",
            "Изменение локальной плотности тока переноса вдоль x. Ток смещения здесь исключён."};
        plot.Map=true;plot.Signed=k==0||k>=3;
        Graph(current["fields"],"x_nm","x, нм",units[k],fields[k],names[k],false);
        note.Text=explanation[k]+" Показана одна секция группы 0. Все группы доступны в fields.csv. Для снижения шума увеличьте число повторов.";
    }
}
}
