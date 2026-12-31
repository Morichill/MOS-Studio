// Numeric plots in the Windows client. All time traces use signed,
// piecewise-linear sampling on the actual solver grid.
using System;
using System.IO;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.Globalization;
using System.Linq;
using System.Collections.Generic;
using System.Windows.Forms;
using Row=System.Collections.Generic.Dictionary<string,string>;

namespace MosStudio {
sealed class MosPlot : Control {
    public static readonly Color Ink=Color.FromArgb(21,46,61),Teal=Color.FromArgb(0,116,110),
        Rust=Color.FromArgb(198,78,38),Blue=Color.FromArgb(49,95,170),Slate=Color.FromArgb(84,106,120),
        Paper=Color.FromArgb(240,245,246),Rule=Color.FromArgb(215,226,229);
    readonly Font Small=new Font("Segoe UI",9f);
    readonly Font Bold=new Font("Segoe UI Semibold",10f);
    public List<Row> Data;
    public string[] Keys,Names;
    public string XName,Axis,Units;
    public bool Time,Map,Signed;
    public bool Observations;
    // Optional on a linear plot. A half-width belongs to one named series,
    // never to maxima or reference values displayed alongside that series.
    public string IntervalSeries,IntervalHalf;
    public bool SampleTicks;
    public double? MarkedX {get;set;}
    public double Mult=1;
    public int Kind;
    public string Message;
    int mouseX=-1,mouseY=-1;
    public MosPlot(){
        DoubleBuffered=true;ResizeRedraw=true;BackColor=Color.White;
        MouseMove+=delegate(object sender,MouseEventArgs e){mouseX=e.X;mouseY=e.Y;Invalidate();};
        MouseLeave+=delegate{mouseX=mouseY=-1;Invalidate();};
    }
    protected override void Dispose(bool disposing){
        if(disposing){Small.Dispose();Bold.Dispose();}
        base.Dispose(disposing);
    }
    public static string Num(double a){
        return a.ToString(Math.Abs(a)>=1e5||(Math.Abs(a)<.001&&a!=0)?"0.##E+0":"0.####",CultureInfo.CurrentCulture);
    }
    public static double N(Row r,string k){return Model.Number(r,k);}
    static double Clock(double x){return Math.Sign(x)*Math.Log10(1+Math.Abs(x));}
    double X(Row r){double a=N(r,Axis);return Time?Clock(a):a;}
    double Y(Row r,int i){
        double y=N(r,Keys[i])*Mult;
        if(Kind==5)return Math.Log10(Math.Max(Math.Abs(y),1e-18));
        return y;
    }
    double Half(Row r){return N(r,IntervalHalf)*Math.Abs(Mult);}
    void TextAt(Graphics g,string label,Color c,float x,float y,float width,ContentAlignment where,bool bold=false){
        var align=where==ContentAlignment.MiddleRight?TextFormatFlags.Right:
            where==ContentAlignment.MiddleCenter?TextFormatFlags.HorizontalCenter:TextFormatFlags.Left;
        TextRenderer.DrawText(g,label,bold?Bold:Small,new Rectangle((int)x,(int)y,(int)width,24),c,
            align|TextFormatFlags.VerticalCenter|TextFormatFlags.EndEllipsis|TextFormatFlags.NoPadding|TextFormatFlags.NoPrefix);
    }
    static Color Mix(Color a,Color b,double u){
        u=Math.Max(0,Math.Min(1,u));
        return Color.FromArgb((int)(a.R+u*(b.R-a.R)),(int)(a.G+u*(b.G-a.G)),(int)(a.B+u*(b.B-a.B)));
    }
    Color Shade(double u){
        if(Signed)return u<.5?Mix(Blue,Paper,2*u):Mix(Paper,Rust,2*u-1);
        return u<.5?Mix(Ink,Teal,2*u):Mix(Teal,Color.FromArgb(252,207,96),2*u-1);
    }
    void DrawMap(Graphics g,Rectangle area){
        double x0=Data.Min(r=>N(r,"x_nm")-.5*N(r,"dx_nm")),x1=Data.Max(r=>N(r,"x_nm")+.5*N(r,"dx_nm"));
        double end=Data.Max(r=>N(r,"z_nm")+.5*N(r,"dz_nm"));
        double lo=Data.Min(r=>Y(r,0)),hi=Data.Max(r=>Y(r,0));
        if(Signed){hi=Math.Max(Math.Abs(lo),Math.Abs(hi));lo=-hi;}
        if(!(hi>lo))hi=lo+1;
        double scale=area.Width/(x1-x0);
        Func<double,double> Z=z=>area.Top+area.Height*Math.Log(1+z/10)/Math.Log(1+end/10);
        Row hit=null;
        foreach(var r in Data){
            double x=N(r,"x_nm")-.5*N(r,"dx_nm"),z=N(r,"z_nm")-.5*N(r,"dz_nm");
            int left=(int)Math.Round(area.Left+(x-x0)*scale),top=(int)Math.Round(Z(z));
            int right=(int)Math.Round(area.Left+(x+N(r,"dx_nm")-x0)*scale),bottom=(int)Math.Round(Z(z+N(r,"dz_nm")));
            var rect=new Rectangle(left,top,Math.Max(1,right-left),Math.Max(1,bottom-top));
            if(rect.Contains(mouseX,mouseY))hit=r;
            using(var brush=new SolidBrush(Shade((Y(r,0)-lo)/(hi-lo))))g.FillRectangle(brush,rect);
        }
        for(int i=0;i<=5;i++){
            double z=10*(Math.Pow(1+end/10,i/5.0)-1);
            TextAt(g,Num(Math.Round(z,1)),Slate,0,(float)Z(z)-12,area.Left-9,ContentAlignment.MiddleRight);
        }
        for(int i=0;i<=4;i++)TextAt(g,Num(x0+(x1-x0)*i/4),Slate,area.Left+area.Width*i/4-42,area.Bottom+2,84,ContentAlignment.MiddleCenter);
        for(int i=0;i<180;i++)using(var pen=new Pen(Shade(i/179.0)))g.DrawLine(pen,area.Left+i,17,area.Left+i,30);
        TextAt(g,Num(lo)+"   →   "+Num(hi)+"   "+Units,Ink,area.Left+192,11,area.Width-192,ContentAlignment.MiddleLeft,true);
        TextAt(g,"z, нм",Slate,0,10,area.Left-8,ContentAlignment.MiddleRight);
        TextAt(g,"x, нм     /     исток слева, сток справа",Slate,area.Left,area.Bottom+26,area.Width,ContentAlignment.MiddleCenter);
        string label=hit==null?"Глубина от затвора. Шкала log (1 + z / 10 нм).":
          "x = "+Num(N(hit,"x_nm"))+" нм      z = "+Num(N(hit,"z_nm"))+" нм      "+Num(Y(hit,0))+" "+Units;
        TextAt(g,label,Teal,10,Height-31,Width-20,ContentAlignment.MiddleCenter,true);
    }
    protected override void OnPaint(PaintEventArgs e){
        base.OnPaint(e);
        if(Data==null||Data.Count<2||Width<300||Height<200)return;
        Graphics g=e.Graphics;
        Rectangle area=new Rectangle(86,55,Width-130,Height-142);
        if(Map){DrawMap(g,area);return;}
        g.SmoothingMode=SmoothingMode.AntiAlias;
        Color[] colors={Teal,Rust,Blue,Color.FromArgb(135,85,157)};
        double low=Double.PositiveInfinity,high=Double.NegativeInfinity;
        double a=Data.Min(r=>X(r)),b=Data.Max(r=>X(r));
        for(int i=0;i<Keys.Length;i++){
            if(Keys[i]==IntervalSeries){
                low=Math.Min(low,Data.Min(r=>Y(r,i)-Half(r)));
                high=Math.Max(high,Data.Max(r=>Y(r,i)+Half(r)));
            }else{
                low=Math.Min(low,Data.Min(r=>Y(r,i)));high=Math.Max(high,Data.Max(r=>Y(r,i)));
            }
        }
        if(!(b>a))b=a+1;
        if(!(high>low)){low-=.5;high+=.5;}
        double pad=(high-low)*.055;low-=pad;high+=pad;
        Func<double,float> px=x=>(float)(area.Left+(x-a)*area.Width/(b-a));
        Func<double,float> py=y=>(float)(area.Bottom-(y-low)*area.Height/(high-low));
        using(var line=new Pen(Rule,1)){
            for(int j=0;j<=5;j++){
                double y=low+j*(high-low)/5;
                g.DrawLine(line,area.Left,py(y),area.Right,py(y));
                TextAt(g,y.ToString("G3"),Slate,1,py(y)-12,area.Left-10,ContentAlignment.MiddleRight);
            }
            var axis=new List<double>();
            if(Time){
                if(a<=0&&b>=0)axis.Add(0);
                for(double u=1;u<1e8;u*=10){
                    if(Clock(u)>=a-1e-10&&Clock(u)<=b+1e-10)axis.Add(u);
                    if(Clock(-u)>=a-1e-10&&Clock(-u)<=b+1e-10)axis.Insert(0,-u);
                }
                if(axis.Count>10)axis=axis.Where((v,k)=>k%2==0||v==0).ToList();
            }
            bool ordinal=Axis=="ordinal";
            bool samples=SampleTicks&&!Time&&!ordinal;
            int ticks=Time?axis.Count-1:samples?Data.Count-1:ordinal?Math.Min(10,Data.Count-1):6;
            int by=1;float last=-100;
            for(int j=0;j<=ticks;j+=by){
                double x=Time?Clock(axis[j]):samples?X(Data[j]):a+(b-a)*j/ticks;
                if(ordinal)x=Math.Round(x);
                if(px(x)<last+38)continue;last=px(x);
                g.DrawLine(line,px(x),area.Top,px(x),area.Bottom);
                double val=Time?axis[j]:x;
                TextAt(g,Num(val),Slate,px(x)-43,area.Bottom+3,86,ContentAlignment.MiddleCenter);
            }
        }
        if(MarkedX.HasValue){
            float x=px(Time?Clock(MarkedX.Value):MarkedX.Value);
            using(var mark=new Pen(Slate,1.3f)){
                mark.DashStyle=DashStyle.Dash;
                g.DrawLine(mark,x,area.Top,x,area.Bottom);
            }
        }
        if(Axis=="ordinal"){
            using(var band=new SolidBrush(Color.FromArgb(22,51,103,153))){
                float span=Math.Max(2,Math.Min(36,area.Width/(float)Data.Count));
                foreach(Row row in Data)if(N(row,"holdout")!=0){
                    float x=px(X(row));
                    float left=Math.Max(area.Left,x-span/2);
                    g.FillRectangle(band,left,area.Top,Math.Min(area.Right,x+span/2)-left,area.Height);
                }
            }
        }
        if(low<0&&high>0)using(var zero=new Pen(Color.FromArgb(150,171,180),1))g.DrawLine(zero,area.Left,py(0),area.Right,py(0));
        TextAt(g,Units,Slate,5,11,area.Left-12,ContentAlignment.MiddleRight,true);
        int dx=Math.Min(181,area.Width/Keys.Length);
        for(int i=0;i<Keys.Length;i++){
            var pts=Data.Select(r=>new PointF(px(X(r)),py(Y(r,i)))).ToArray();
            using(var pen=new Pen(colors[i],i==0?2.5f:2)){
                pen.LineJoin=LineJoin.Round;
                if(i==1&&Keys.Length<=2)pen.DashPattern=new float[]{4,2};
                if(!Observations||i!=0)g.DrawLines(pen,pts);
                if(Keys[i]==IntervalSeries){
                    using(var bar=new Pen(colors[i],1.6f)){
                        foreach(var row in Data){
                            double y=Y(row,i),half=Half(row);
                            float at=px(X(row)),top=py(y+half),bottom=py(y-half);
                            g.DrawLine(bar,at,top,at,bottom);
                            g.DrawLine(bar,at-6,top,at+6,top);
                            g.DrawLine(bar,at-6,bottom,at+6,bottom);
                        }
                    }
                }
                int x=area.Left+dx*i;
                g.DrawLine(pen,x,22,x+20,22);TextAt(g,Names[i],Ink,x+26,10,dx-26,ContentAlignment.MiddleLeft,true);
                if(Observations&&i==0){
                    using(var dot=new SolidBrush(colors[0])){
                        foreach(var p in pts)g.FillEllipse(dot,p.X-4,p.Y-4,8,8);
                        g.FillEllipse(dot,x+6,18,8,8);
                    }
                }else if(pts.Length<60)foreach(var point in pts)g.DrawEllipse(pen,point.X-2,point.Y-2,4,4);
            }
        }
        TextAt(g,XName,Slate,area.Left,area.Bottom+26,area.Width,ContentAlignment.MiddleCenter);
        if(area.Contains(mouseX,mouseY)){
            Row row=Data.OrderBy(r=>Math.Abs(px(X(r))-mouseX)).First();
            float x=px(X(row));
            using(var pen=new Pen(Slate,1)){pen.DashStyle=DashStyle.Dot;g.DrawLine(pen,x,area.Top,x,area.Bottom);}
            string pos=Axis=="ordinal"?"VGS "+Num(N(row,"gate_V"))+" В   VDS "+Num(N(row,"drain_V"))+" В":Num(N(row,Axis));
            string values=pos+"   |   "+String.Join("   ·   ",Names.Select((s,i)=>s+"  "+Num(Y(row,i))+
                (Keys[i]==IntervalSeries?" ± "+Num(Half(row)):"")));
            TextAt(g,values,Teal,10,Height-31,Width-20,ContentAlignment.MiddleCenter,true);
        }else TextAt(g,Message,Slate,10,Height-31,Width-20,ContentAlignment.MiddleCenter);
    }
}
}
