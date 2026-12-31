"""Shared vector layout and table readers for the silicon studies."""
import csv
import math
import os
from types import SimpleNamespace

from pathlib import Path
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen.canvas import Canvas

root=Path(__file__).resolve().parents[1]
def rows(name):
    with (root/'data'/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def n(row,key):
    return float(row[key])
def f(x,d=2):
    return f'{float(x):.{d}f}'.replace('.',',').replace('-','−')
def only(data,**values):
    return [r for r in data if all(r[k]==str(v) for k,v in values.items())]

W,H=A4
L=47
R=W-L
D=R-L
ink='#102f41'
teal='#007369'
rust='#ac491b'
blue='#336799'
grey='#496375'
light='#f1f5f7'
line='#d1dfe4'
for font,file in [('A','segoeui.ttf'),('B','segoeuib.ttf')]:
    pdfmetrics.registerFont(TTFont(font,str(Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'/file)))

def values(records,xkey,ykey,unit=1):
    return [(n(r,xkey),n(r,ykey)/unit) for r in records]
def grid(r):
    return r['nz']+' × '+r['nr']
def peak(data,key):
    return max(data,key=lambda r:n(r,key))


def open_report(pdf,version,title,code,footer):
    p=Canvas(str(pdf),pagesize=A4,pageCompression=1,invariant=1)
    p.setTitle(title)
    p.setAuthor('MOS Studio · численный эксперимент')
    page=0
    y=0
    def label(x,t,s,size=10,color=ink,font='A',right=False):
        w=pdfmetrics.stringWidth(s,font,size)
        if right:x-=w
        if x<4 or x+w>W-4:raise ValueError((page,s))
        p.setFillColor(HexColor(color));p.setFont(font,size);p.drawString(x,H-t-size,s)
    def rect(x,t,w,h,c):
        p.setFillColor(HexColor(c));p.rect(x,H-t-h,w,h,fill=1,stroke=0)
    def rule(x,t,u,v,color=line,width=.6):
        p.setStrokeColor(HexColor(color));p.setLineWidth(width);p.line(x,H-t,u,H-v)
    def done():
        if page:
            print(page,round(y))
            if y>790:raise ValueError(('overflow',page,y))
            p.showPage()
    def head(section,title):
        nonlocal page,y
        done();page+=1
        p.bookmarkPage('P'+str(page));p.addOutlineEntry(title,'P'+str(page))
        rect(0,0,W,7,teal)
        label(L,25,'MOS STUDIO     /     '+version,9,teal,'B')
        label(R,25,section.upper(),9,grey,'B',True)
        rule(L,48,R,48)
        size=min(20.5,20.5*D/pdfmetrics.stringWidth(title,'B',20.5))
        label(L,63,title,size,ink,'B')
        rule(L,797,R,797)
        label(L,805,footer,8.5,grey)
        label(R,804,f'{code}    /    {page:02}',9,teal,'B',True)
        y=107
    def para(s,size=10.4,font='A',c=ink,gap=10):
        nonlocal y
        for part in simpleSplit(s,font,size,D):
            label(L,y,part,size,c,font);y+=1.38*size
        y+=gap
    def sub(s):
        para(s,12,'B',teal,7)
    def note(s):
        para(s,9.3,'A',grey,10)
    def box(s):
        nonlocal y
        lines=simpleSplit(s,'A',10.4,D-28);height=15*len(lines)+20
        rect(L,y,D,height,'#e6f4f2');rect(L,y,3,height,teal)
        for i,part in enumerate(lines): label(L+14,y+8+15*i,part,10.4)
        y+=height+13
    def eq(s):
        nonlocal y
        size=min(10.8,(D-24)/pdfmetrics.stringWidth(s,'B',1))
        rect(L,y,D,31,light);label(L+11,y+8,s,size,teal,'B');y+=41
    def table(header,records,width=None,h=22):
        nonlocal y
        if not width:width=[1]*len(header)
        for i,row in enumerate([header]+records):
            assert len(row)==len(header)==len(width)
            rect(L,y,D,h,ink if not i else light if i%2 else '#ffffff')
            x=L
            for j,(r,a) in enumerate(zip(row,width)):
                w=a*D/sum(width);font='B' if not i or not j else 'A'
                sz=min(9.2,(w-12)/max(1,pdfmetrics.stringWidth(str(r),font,1)))
                if sz<7:raise ValueError((page,r,sz))
                label(x+w-6 if j else x+6,y+(h-sz)/2-1,str(r),sz,'#ffffff' if not i else ink,font,j>0)
                x+=w
            y+=h
        rule(L,y,R,y);y+=12
    def graph(curves,xx,yy,xt,yt,xunit,yunit,h=150,points=False):
        nonlocal y
        if not curves or any(not data for _,_,data in curves):
            raise ValueError(('missing curve',page))
        a=L+40;b=R-12;top=y+24;bottom=top+h
        u=lambda x:a+(x-xx[0])*(b-a)/(xx[1]-xx[0])
        v=lambda z:bottom-(z-yy[0])*h/(yy[1]-yy[0])
        label(L,y,yunit,9,grey,'B')
        pos=b
        for name,color,data in reversed(curves):
            label(pos,y,name,8.7,color,'B',True)
            pos-=pdfmetrics.stringWidth(name,'B',8.7)+14
            rule(pos,y+6,pos+9,y+6,color,2)
            pos-=12
        if pos<L+pdfmetrics.stringWidth(yunit,'B',9):raise ValueError(('legend',page))
        for k in xt:
            rule(u(k),top,u(k),bottom)
            label(u(k)-6,bottom+5,str(k).replace('.',','),8,grey)
        for k in yt:
            rule(a,v(k),b,v(k))
            label(a-6,v(k)-5,str(k).replace('.',','),8,grey,'A',True)
        for j,(name,color,data) in enumerate(curves):
            last=None
            for x,z in data:
                if x<xx[0] or x>xx[1]:continue
                if z<yy[0]-1e-6 or z>yy[1]+1e-6:raise ValueError(('graph',page,x,z))
                if last and not (points and j==1):rule(*last,u(x),v(z),color,1.55)
                if (points and j==1) or (not points and len(data)<30):
                    p.setFillColor(HexColor(color));p.circle(u(x),H-v(z),2.6,fill=1,stroke=0)
                last=(u(x),v(z))
        label(b,bottom+21,xunit,8.6,grey,'A',True);y=bottom+40
    def save():
        done()
        p.save()
        return page
    def example(file):
        nonlocal y
        from reportlab.lib.utils import ImageReader
        img=ImageReader(str(file))
        w,h=img.getSize()
        height=D*h/w
        p.drawImage(img,L,H-y-height,width=D,height=height)
        y+=height+11
    def reference(title,url):
        nonlocal y
        start=y
        para(title,9.7,'A',blue,7)
        p.linkURL(url,(L,H-y+6,R,H-start),relative=0,thickness=0)
    return SimpleNamespace(head=head,para=para,box=box,note=note,sub=sub,eq=eq,table=table,graph=graph,
                           save=save,example=example,reference=reference)
