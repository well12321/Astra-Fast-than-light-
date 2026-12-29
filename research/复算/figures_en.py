"""Reproduce the English edition figures from the same data as figures.py."""
from pathlib import Path
import math, csv, functools
from PIL import Image, ImageDraw, ImageFont
pkg=Path(__file__).resolve().parent
input_dir=pkg/'结果'
work=pkg/'figures-en'
preview=False
S=6
W=434
@functools.cache
def font(name,size):
    for path in ('C:/Windows/Fonts/times.ttf',
                 '/System/Library/Fonts/Supplemental/Times New Roman.ttf',
                 '/usr/share/fonts/truetype/liberation2/LiberationSerif-Regular.ttf',
                 '/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf',
                 '/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf'):
        if Path(path).is_file():
            return ImageFont.truetype(path,round(size*S))
    raise FileNotFoundError("Install Times New Roman, Liberation Serif or DejaVu Serif.")
def pt(x):return round(x*S)
def begin(h):
    global pic,d
    pic=Image.new('L',(int(W*S),int(h*S)),255)
    d=ImageDraw.Draw(pic)
def end(name):
    pic.save(work/(name+'.png'),optimize=True,dpi=(432,432))
    if preview:pic.resize((round(pic.width/2.5),round(pic.height/2.5)),Image.Resampling.LANCZOS).save(work/(name+'_prev.png'))
def line(points,w=.6,col=15,dash=None):
    if not dash:
        d.line([(pt(a),pt(b)) for a,b in points],fill=col,width=max(1,pt(w)),joint='curve')
    else:
        first=0; seg=dash[first]
        for (a,b),(x,y) in zip(points,points[1:]):
            l=math.hypot(x-a,y-b)
            if not l:continue
            for_step=0
            while for_step<l-1.e-9:
                end=min(l,for_step+seg)
                if first%2==0:
                    line([(a+(x-a)*for_step/l,b+(y-b)*for_step/l),(a+(x-a)*end/l,b+(y-b)*end/l)],w,col)
                seg-=end-for_step
                for_step=end
                if seg<1.e-8:
                    first=(first+1)%len(dash);seg=dash[first]
def poly(pts,color=222):
    d.polygon([(pt(x),pt(y)) for x,y in pts],fill=color)
def dot(x,y,r=1.65,fill=15):
    d.ellipse((pt(x-r),pt(y-r),pt(x+r),pt(y+r)),fill=fill)
def text(x,y,msg,sz=9.5,face='en',pos='mm',col=10):
    d.text((pt(x),pt(y)),msg,font=font(face,sz),anchor=pos,fill=col)
def data(s):
    with (input_dir/(s+'.csv')).open(encoding='utf-8-sig',newline='') as handle:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(handle)]
class Axis:
    def __init__(self,loc,span):
        self.left,self.top,self.right,self.bottom=loc
        self.x0,self.y0,self.x1,self.y1=span
    def __call__(self,x,y):
        return (self.left+(self.right-self.left)*(x-self.x0)/(self.x1-self.x0),
                self.bottom-(self.bottom-self.top)*(y-self.y0)/(self.y1-self.y0))
    def axes(self,xx,yy,box=True):
        l,t,r,b=self.left,self.top,self.right,self.bottom
        line([(l,t),(l,b),(r,b)],.6)
        if box:line([(l,t),(r,t),(r,b)],.5)
        for q in xx:
            v,label=q if isinstance(q,tuple) else (q,'{:g}'.format(q))
            label=label.replace('-','−')
            px=self(v,0)[0]
            line([(px,b),(px,b+2.7)],.6)
            text(px,b+8,label,9,'en')
        for q in yy:
            v,label=q if isinstance(q,tuple) else (q,'{:g}'.format(q))
            label=label.replace('-','−')
            py=self(0,v)[1]
            line([(l-2.7,py),(l,py)],.6)
            text(l-5,py,label,9,'en','rm')
    def draw(self,pts,w=.8,col=10,dash=None):
        line([self(*p) for p in pts],w,col,dash)


def legend(x,y,txt,op=0):
    w,c,dash=[(1.,8,None),(.9,42,(4,2)),(.8,80,(1.2,1.4))][op]
    line([(x,y),(x+15,y)],w,c,dash)
    text(x+18,y,txt,9,'en','lm')
def subplot(left,right,span,ytitle,xlabel,xticks,yticks,top=25,bottom=136):
    p=Axis((left,top,right,bottom),span)
    text(left-2,top-14,ytitle,9.5,'en','lm')
    text((left+right)/2,bottom+22,xlabel,9)
    p.axes(xticks,yticks)
    if p.y1>0>p.y0:p.draw([(p.x0,0),(p.x1,0)],.5,149)
    return p
def first():
    begin(181)
    d=data('radar_curve')
    a=subplot(31,204,(2,-18,8,12),'(a) First-order one-way coefficient','Retarded emission time  u',[2,3,4,5,6,7,8],[-15,-10,-5,0,5,10])
    b=subplot(251,424,(0,-150,10,5),'(b) One-way and echo coefficients','Retarded emission time  u',[0,2,4,6,8,10],[-150,-100,-50,0])
    for lam,w,c,dash in [(0.,.9,60,(4,2)),(.01629033129708,1.05,8,None)]:
        a.draw([(v['u'],v['outward'])for v in d if v['b']==4 and v['u']>=2 and v['u']<=8 and v['lam']==lam],w,c,dash)
    for key,w,c,dash in [('outward',.95,8,None),('inward',.95,50,(4,2)),('echo',1.05,60,(1,1.4))]:
        b.draw([(v['u'],v[key])for v in d if v['b']==2 and v['u']>=0 and v['lam']==.125],w,c,dash)
    legend(36,173,'Threshold',0)
    legend(124,173,'Quadrupole only',1)
    legend(257,173,'Outbound')
    legend(318,173,'Return',1)
    legend(378,173,'Sum',2)
    end('radar')
def pulses():
    begin(172)
    dd=[v for v in data('long_curve') if v['b']==4]
    a=subplot(33,420,(0,-18,126,1),'One-way coefficient from the surface to radius 4','Retarded emission time  u',[0,20,40,60,80,100,120],[-16,-12,-8,-4,0],top=25,bottom=133)
    a.draw([(v['u'],v['single'])for v in dd],.88,65,(3,2))
    a.draw([(v['u'],v['train_32'])for v in dd],1,6)
    y=a(0,-7.4)[1]
    for v in [25,98]:
        top=a(v,-4.5)
        line([top,(top[0],y+3)],.55,103,(2,1))
    line([a(25,-7.4),a(98,-7.4)],.55,79)
    text(*a(61.5,-8.9),'Plateau width of 73 time units',9)
    text(*a(61.5,-10.9),'Relative deviation below 0.9 ppm',9)
    legend(242,10,'One long pulse',1)
    legend(341,10,'32 pulses')
    text(*a(24.3,-5.6),'25',8.8,'en','rm')
    text(*a(98.7,-5.6),'98',8.8,'en','lm')
    end('train')
def angular():
    begin(183)
    a=subplot(34,204,(0,-.225,180,.01),'(a) Normalised transverse length change','Angle to the symmetry axis (degrees)',[0,45,90,135,180],[0,-.05,-.10,-.15,-.2])
    b=subplot(250,423,(-.69,0,.69,.51),'(b) Quadrupole memory bound','Line-of-sight momentum fraction', [(-2/3,'−2/3'),(-1/3,'−1/3'),0,(1/3,'1/3'),(2/3,'2/3')],[0,.1,.2,.3,.4,.5])
    for f,c,dash in [('A',6,None),('B',55,(4,2))]:
        a.draw([(v['theta_deg'],v['normalized_length'])for v in data('memory_'+f)],1,c,dash)
    a.draw([(90,0),(90,-.184)],.5,136,(2,2))
    pts=[(-2/3,0)]+[(v['eta'],v['memory'])for v in data('spin_boundary')]+[(2/3,0)]
    b.draw(pts,1)
    for x,y in [(0,math.sqrt(3)/4),(.2,math.sqrt(30)/12)]:
        b.draw([(x,0),(x,y)],.55,101,(2,2))
        dot(*b(x,y),1.85)
    text(*b(-.155,.276),'0.4330',9,'en')
    line([b(-.106,.303),b(-.012,.422)],.48,50)
    text(*b(.48,.468),'0.4564',9,'en')
    line([b(.36,.46),b(.227,.458)],.5,50)
    legend(54,173,'Pulse A')
    legend(137,173,'Pulse B',1)
    text(337,173,'Zero axial momentum and the global maximum',8.5)
    end('angular')
def mass():
    begin(181)
    dd=data('bondi_A')
    a=subplot(31,204,(2,-.01,8,1.14),'(a) Power and accumulated clock offset','Retarded time  u',[2,3,4,5,6,7,8],[0,.25,.50,.75,1])
    b=subplot(249,422,(2,-.15,12,7.4),'(b) Offset scaled by the radial factor','Retarded emission time  U',[2,4,6,8,10,12],[0,1,3,5,7])
    power=max(v['power']for v in dd)
    D=dd[-1]['fixed_second']
    a.draw([(v['u'],v['power']/power)for v in dd if 2<=v['u']<=8],.9,65,(3,2))
    a.draw([(v['u'],v['fixed_second']/D)for v in dd if 2<=v['u']<=8],1,6)
    b.draw([(8,0),(8,7.2)],.5,112,(1,2))
    b.draw([(v['u'],v['fixed_second']/D)for v in dd if v['u']>=2],1,6)
    b.draw([(v['u'],v['free_second']/D)for v in dd if v['u']>=2],.95,48,(4,2))
    text(*b(7.7,6.6),'End of pulse',9,'en','rm')
    legend(35,173,'Fixed clocks')
    legend(125,173,'Total power',1)
    legend(256,173,'Fixed radius')
    legend(347,173,'Free fall',1)
    end('mass')


def dual():
    begin(165)
    z=data('dual_curve')
    a=subplot(28,204,(0,-8,135,.3),'(a) One independently driven pulse','Retarded emission time  u',[0,30,60,90,120],[-8,-6,-4,-2,0],bottom=120)
    b=subplot(248,423,(0,-1.3,390,.05),'(b) 32 independently driven pulses','Retarded emission time  u',[0,90,180,270,360],[0,-.3,-.6,-.9,-1.2],bottom=120)
    for v,k,l,t in [(a,'single','echo_single',135),(b,'train','echo_train',390)]:
        v.draw([(r['u'],r[k])for r in z if 0<=r['u']<=t],.95,8)
        v.draw([(r['u'],r[l])for r in z if 0<=r['u']<=t],.95,48,(4,2))
    for t in [124.,252.]:
        b.draw([(t,0),(t,-1.24)],.55,105,(2,2))
    text(*b(188,-.91),'Shared plateau',8.5)
    legend(138,157,'One-way')
    legend(233,157,'Single-clock echo',1)
    end('dual')
def waveforms():
    begin(161)
    z=[r for r in data('bondi_A') if 2<=r['u']<=8]
    p=subplot(28,204,(2,-60,8,85),'(a) Time profiles of the shear','Retarded time  u',[2,3,4,5,6,7,8],[-50,-25,0,25,50,75],bottom=120)
    q=subplot(248,423,(-56,-46,84,46),'(b) Oriented curves for opposite phases','Quadrupole component  F',[-50,-25,0,25,50,75],[-40,-20,0,20,40],bottom=120)
    p.draw([(r['u'],r['F'])for r in z],1,8)
    p.draw([(r['u'],r['G'])for r in z],.9,60,(4,2))
    q.draw([(0,-46),(0,46)],.45,135)
    q.draw([(r['F'],r['G'])for r in z],.9,8)
    def arrow(a,b,col):
        m,n=q(*a);x,y=q(*b)
        l=math.hypot(x-m,y-n)
        dx,dy=(x-m)/l,(y-n)/l
        poly([(x,y),(x-5*dx+2*dy,y-5*dy-2*dx),(x-5*dx-2*dy,y-5*dy+2*dx)],col)
    for i in [137,158,166]:
        arrow((z[i]['F'],z[i]['G']),(z[i+1]['F'],z[i+1]['G']),15)
    legend(31,154,'Quadrupole')
    legend(117,154,'Hexadecapole',1)
    text(335,154,'Arrows indicate the positive phase',8.5)
    end('waves')
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Redraw the six manuscript figures from CSV data using Pillow.')
    parser.add_argument('output',nargs='?',type=Path,default=work,help='Directory for output images')
    parser.add_argument('--data',type=Path,default=input_dir,help='Directory containing the CSV files from run.py')
    parser.add_argument('--preview',action='store_true',help='Also write smaller preview images')
    a=parser.parse_args()
    work=a.output
    input_dir=a.data
    preview=a.preview
    work.mkdir(parents=True,exist_ok=True)
    for draw in (waveforms, first, pulses, dual, angular, mass):
        draw()
    print('Six figures saved in',work.resolve())
