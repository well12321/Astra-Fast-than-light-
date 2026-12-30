"""Rebuild the five paper figures for each language. Standard library only.
Usage: python manuscript/figures.py [alternative-results-directory]
SVG coordinates are in print-layout units. Points are sampled data.
"""
from pathlib import Path
from html import escape
import sys,csv
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parent
DATA=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT.parent/'results'
ink='#132f43'
teal='#007768'
red='#ae4823'
slate='#496173'
grid='#d9e2e6'
mark='#e2f2ef'
line0='#8d9da7'
class SVG:
    def __init__(self,lang,title,width,height):
        self.lang=lang
        self.nodes=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img">',
            f'<title>{escape(title)}</title>',
            '<style>text{font-family:Arial,"Microsoft YaHei","Noto Sans SC",sans-serif;font-variant-numeric:tabular-nums}</style>',
            f'<rect width="{width}" height="{height}" fill="white"/>']
    def text(self,x,y,txt,color=ink,anchor='start',size=13,bold=400):
        self.nodes.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" font-weight="{bold}" text-anchor="{anchor}">{escape(txt)}</text>')
    def line(self,x,y,xx,yy,c=ink,w=1,dash=''):
        d=f' stroke-dasharray="{dash}"' if dash else ''
        self.nodes.append(f'<path d="M{x:.2f},{y:.2f} L{xx:.2f},{yy:.2f}" stroke="{c}" stroke-width="{w}"{d}/>')
    def rect(self,x,y,w,h,c):
        self.nodes.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{c}"/>')
    def dot(self,x,y,c,r=3.25):
        self.nodes.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}" stroke="white" stroke-width=".9"/>')
    def trace(self,points,c,w=2,dash=''):
        d=f' stroke-dasharray="{dash}"' if dash else ''
        coord=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
        self.nodes.append(f'<polyline points="{coord}" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" fill="none"{d}/>')
    def save(self,name):
        doc='\n'.join(self.nodes+['</svg>'])+'\n'
        ET.fromstring(doc)
        (ROOT/(name+'-'+self.lang+'.svg')).write_bytes(doc.encode('utf8'))
def data(name):
    with (DATA/(name+'.csv')).open(newline='',encoding='utf8') as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
def diagram(lang):
    zh=lang=='zh'
    s=SVG(lang,'两个光程与两只钟' if zh else 'Two light legs and two clocks',672,166)
    a,b=151,526
    s.line(a,31,a,149,grid,3)
    s.line(b,31,b,149,grid,3)
    s.text(a,17,'A   发射钟' if zh else 'A   Emitter',ink,'middle',14,600)
    s.text(b,17,'B   反射端' if zh else 'B   Reflector',ink,'middle',14,600)
    s.line(a+58,13,b-68,13,grid)
    s.rect(293,1,90,23,'white')
    s.text(338,17,'30 m',slate,'middle',14,600)
    s.line(a,40,b,90,teal,2.4)
    s.line(b,90,a,140,red,2.4)
    for x,y,sign,c in [(397,72.8,1,teal),(276,123.3,-1,red)]:
        s.nodes.append(f'<path d="M{x+sign*7},{y+1} l{-sign*14},-7 l{-sign*1},10 Z" fill="{c}"/>')
    for x,y,c in [(a,40,teal),(b,90,ink),(a,140,red)]:s.dot(x,y,c,5)
    s.text(a-14,45,'发射   u' if zh else 'Emit   u',teal,'end',14,600)
    s.text(b+14,95,'反射   u + 3' if zh else 'Reflect   u + 3',ink,'start',14,600)
    s.text(a-14,145,'接收   u + 6' if zh else 'Receive   u + 6',red,'end',14,600)
    s.text(337,52,'去程' if zh else 'Outbound',teal,'middle',13)
    s.text(337,137,'回程' if zh else 'Inbound',red,'middle',13)
    s.line(19,45,19,130,slate,1.1)
    s.nodes.append(f'<path d="M15,127 L19,134 L23,127" fill="{slate}"/>')
    s.text(19,36,'s',slate,'middle',15)
    s.save('arm')
def plots(lang,train):
    zh=lang=='zh'
    rows=data('train' if train else 'single')
    s=SVG(lang,'回波差' if zh else 'Echo shift',672,315)
    lo,hi=(0,380) if train else (25,105)
    ticks=[0,64,128,192,256,320,380] if train else [25,35,45,55,65,75,85,95,105]
    X=lambda u:58+596*(u-lo)/(hi-lo)
    s.text(6,15,'回波系数 E' if zh else 'Echo coefficient E',ink,'start',13,600)
    for x,c,label,dash in [(245,ink,'自由落体' if zh else 'Free fall',''),
          (375,teal,'近端补偿' if zh else 'Near correction',''),
          (530,red,'远端补偿' if zh else 'Far correction','6 4')]:
        s.line(x,11,x+23,11,c,2.5,dash)
        s.text(x+29,15,label,c,'start',13,600)
    points=[r for r in rows if lo<=r['u']<=hi]
    for panel,ranges in enumerate(([(.10,-1.3,[0,-.6,-1.2]),(.022,-.022,[.02,.01,0,-.01,-.02])] if train else
                                [(.7,-7.7,[0,-2,-4,-6]),(.46,-.25,[.4,.2,0,-.2])])):
        top,bottom=(41,134) if not panel else (165,265)
        high,low,ys=ranges
        Y=lambda v:top+(bottom-top)*(high-v)/(high-low)
        if train:
            s.rect(X(127),top,X(252)-X(127),bottom-top,mark)
        else:s.line(X(67),top,X(67),bottom,slate,1,'3 3')
        for t in ticks:
            s.line(X(t),top,X(t),bottom,grid,.65)
            if panel:s.text(X(t),283,str(t),slate,'middle',12.8)
        for v in ys:
            s.line(X(lo),Y(v),X(hi),Y(v),line0 if v==0 else grid,1.1 if v==0 else .8)
            s.text(48,Y(v)+4.1,('%g'%v).replace('-','−'),slate,'end',12.5)
        for key,c,dash in ([('far_E',red,'6 4'),('near_E',teal,'')] if panel else [('free_E',ink,'')]):
            if not all(low<=r[key]<=high for r in points):raise ValueError(key)
            s.trace([(X(r['u']),Y(r[key])) for r in points],c,2.1,dash)
            if not train:s.dot(X(67),Y(next(r[key] for r in points if r['u']==67)),c,3.7)
        if not panel:
            if train:s.text(X(189.5),34,'周期区间  127–252' if zh else 'Periodic region  127–252',teal,'middle',12)
            else:s.text(X(67),34,'u = 67',slate,'middle',12)
    s.text(356,308,'发射时刻 u   (R/c)' if zh else 'Emission time u   (R/c)',ink,'middle',13)
    s.save('train' if train else 'echo')
def support(lang):
    zh=lang=='zh'
    s=SVG(lang,'被动弹性杆' if zh else 'Passive rod echo',672,222)
    rows=data('rod_5000')
    for right in [False,True]:
        if not right:
            left,width=43,252
            part=[r for r in rows if 0<=r['u']<=150]
            x=lambda r:1000*r['time_from_u0_ms']
            xmax=5.02
            ymax,ymin=.55,-7.8
            xt=[0,1,2,3,4,5]
            yt=[0,-2,-4,-6]
            title='脉冲经过时' if zh else 'During the pulse'
            axis='发射时刻（微秒）' if zh else 'Emission time (μs)'
        else:
            left,width=382,273
            part=[r for r in rows if r['u']>=150]
            x=lambda r:r['time_from_u0_ms']
            xmax=12.035
            ymax,ymin=.0118,-.0118
            xt=[0,3,6,9,12]
            yt=[.01,.005,0,-.005,-.01]
            title='脉冲消失后' if zh else 'After the pulse'
            axis='发射时刻（毫秒）' if zh else 'Emission time (ms)'
        X=lambda u:left+width*u/xmax
        Y=lambda v:38+132*(ymax-v)/(ymax-ymin)
        s.text(left,16,title,ink,'start',14,600)
        s.text(left+width,16,'E',slate,'end',14,600)
        for t in xt:
            s.line(X(t),38,X(t),170,grid,.75)
            s.text(X(t),188,str(t),slate,'middle',12.5)
        for v in yt:
            s.line(left,Y(v),left+width,Y(v),line0 if v==0 else grid,1.15 if v==0 else .75)
            s.text(left-8,Y(v)+4,('%g'%v).replace('-','−'),slate,'end',12.5)
        if not all(ymin<=r['E']<=ymax for r in part):raise ValueError('rod data outside axes')
        s.trace([(X(x(r)),Y(r['E'])) for r in part],teal if right else ink,2.2)
        for r in part:
            if (right and any(abs(r['u']-u)<1e-6 for u in (150,180025.4748,359900.9496))) or (not right and r['u']==67):
                s.dot(X(x(r)),Y(r['E']),red,4)
        s.text(left+width/2,213,axis,ink,'middle',13)
    s.save('rod')
def delay(lang):
    zh=lang=='zh'
    s=SVG(lang,'单次脉冲下的指令延迟' if zh else 'Command latency with one pulse',672,217)
    rows=data('latency_curve')
    s.text(4,14,'回波系数 E' if zh else 'Echo coefficient E',ink,'start',13,600)
    for x,c,label,dash in [(415,red,'u = 50','6 3'),(557,teal,'u = 67','')]:
        s.line(x,10,x+27,10,c,2.3,dash)
        s.text(x+34,14,label,c,'start',13,600)
    for right in (False,True):
        left,wide=(392.,263.) if right else (53.,259.)
        xmax,high,low=(300.25,.76,-.55) if right else (12.03,.07,-.11)
        xt=[0,75,150,225,300] if right else [0,3,6,9,12]
        yt=[-.4,0,.4] if right else [-.1,-.05,0,.05]
        X=lambda t:left+t*wide/xmax
        Y=lambda d:50+(high-d)*112/(high-low)
        s.text(left,37,('单个发射时刻' if zh else 'One emission time') if right else
            ('反转附近' if zh else 'Early transitions'),ink,'start',13,600)
        for t in xt:
            s.line(X(t),50,X(t),162,grid,.75)
            s.text(X(t),179,str(t),slate,'middle',12.5)
        for v in yt:
            s.line(left,Y(v),left+wide,Y(v),line0 if v==0 else grid,1.1 if v==0 else .75)
            s.text(left-7,Y(v)+4,('%g'%v).replace('-','−'),slate,'end',12)
        for u,c,dash in [(50,red,'6 3'),(67,teal,'')]:
            if right and u==50:continue
            pts=[(r['delay_ns'],r['E']) for r in rows if r['u']==u and r['delay_ns']<=xmax]
            assert all(low<=v<=high for t,v in pts)
            s.trace([(X(t),Y(v)) for t,v in pts],c,2.25,dash)
        for t,c in ([(6.309361,teal),(258.964212,teal)] if right else [(3.527727,red),(6.309361,teal)]):
            s.dot(X(t),Y(0),c,4.)
        if right:s.text(X(258.964212)-6,Y(0)+21,'258.96',teal,'end',12,600)
        else:
            s.text(X(3.527727),Y(0)-15,'3.53',red,'middle',12,600)
            s.text(X(6.309361),Y(0)-15,'6.31',teal,'middle',12,600)
    s.text(336,207,'近端指令延迟（纳秒）' if zh else 'Near-end command delay (ns)',ink,'middle',13,500)
    s.save('delay')
if __name__=='__main__':
    for lang in ('zh','en'):
        diagram(lang)
        plots(lang,False)
        plots(lang,True)
        support(lang)
        delay(lang)
    print('Ten SVGs regenerated from',DATA.name)
