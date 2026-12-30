"""Create four vector figures for the echo-bound note. Standard library only."""
from pathlib import Path
import csv,sys,math,html
HERE=Path(__file__).resolve().parent
INK='#14394b'
TEAL='#007968'
ORANGE='#ab451f'
GREY='#526d7d'
SLATE='#4164a0'
BROWN='#825830'
def begin(height,label):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="{height}" viewBox="0 0 1120 {height}" role="img"><title>{html.escape(label)}</title>',
            f'<rect width="1120" height="{height}" fill="#fff"/>',
            '<style>text{font-family:Arial,"Microsoft YaHei","Noto Sans SC",sans-serif}path,line,polyline{stroke-linejoin:round;stroke-linecap:round}</style>']
def text(x,y,s,size=23,fill=INK,anchor='middle',bold=400):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{fill}" font-weight="{bold}">{html.escape(s)}</text>'
def line(x1,y1,x2,y2,stroke=GREY,w=2,dash=''):
    return f'<path d="M{x1},{y1} L{x2},{y2}" stroke="{stroke}" stroke-width="{w}" stroke-dasharray="{dash or "none"}" fill="none"/>'
def circle(x,y,r,c,edge='none'):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{edge}" stroke-width="2.6"/>'
def dimension(x,y,x2,label):
    return [line(x,y,x2,y,INK,1.8),line(x,y-6,x,y+6,INK,2),line(x2,y-6,x2,y+6,INK,2),
            text((x+x2)/2,y+25,label,23)]
def drawpatch(zh):
    s=begin(214,'局域正能量源' if zh else 'Local positive-energy distribution')
    s.extend(['<path d="M36 23 H510 V146 H36 Z" fill="#edf5f3"/>',
              line(510,24,510,147,TEAL,2.2,'6 5'),
              line(27,96,1090,96,GREY,2.3),circle(355,96,77.5,'#bfe6dd',TEAL),
              circle(355,96,4,TEAL),line(355,105,355,147,TEAL,1.5,'3 4'),
              line(685,96,1055,96,ORANGE,4),circle(685,96,9,ORANGE),
              line(1055,69,1055,123,INK,7),
              text(47,52,'包围球内' if zh else 'Source region',24,TEAL,'start',600),
              text(355,78,'局域区' if zh else 'Patch',22,TEAL,'middle',600),
              text(510,19,'r = 1',20,TEAL),
              text(685,57,'发射钟' if zh else 'Clock',24,ORANGE,'middle',600),
              text(1055,47,'反射端' if zh else 'Mirror',23,INK,'middle',600),
              text(870,82,'真空光臂' if zh else 'Vacuum arm',21,GREY)])
    s.extend(dimension(355,154,510,'2λ'))
    s.extend(dimension(510,154,685,'d'))
    s.extend(dimension(685,154,1055,'L'))
    s.append(text(35,205,'沿光轴的局部放大图，比例仅作示意' if zh else 'Local axial view, schematic scale',19,GREY,'start'))
    return ''.join(s)+'</svg>'
def graph(zh,folder):
    with (folder/'prediction.csv').open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
    s=begin(438,'延迟与最坏情形下界' if zh else 'Lag and worst-case lower bound')
    X=lambda m:95+(m-12)*806/28
    Y=lambda v:48+(38-v)*309/66
    s.append(text(26,26,'log₂ (d Z∗)',23,INK,'start',600))
    for i in (-24,-12,0,12,24,36):
        y=Y(i)
        s.extend([line(95,y,901,y,'#cbd6da' if i else GREY,1.45 if i else 1.9),text(76,y+7,str(i).replace('-','−'),20,GREY,'end')])
    for j in range(12,41,4):
        x=X(j)
        s.extend([line(x,48,x,357,'#e3e9ea',1.4),text(x,385,str(j),21,GREY)])
    s.extend([line(95,48,95,357,GREY),line(95,357,901,357,GREY),
              text(498,426,'−log₂ d     间隙向右缩小' if zh else '−log₂ d     Smaller gaps to the right',22,INK)])
    for p,col,dash,label in [(0,ORANGE,'','τ = 1'),(1,BROWN,'10 6','τ = d¹ᐟ⁴'),(2,TEAL,'','τ = √d'),(3,SLATE,'4 5','τ = d³ᐟ⁴')]:
        pairs=[(int(row['minus_log2_gap']),float(row['gap_unannounced'])) for row in rows
               if int(row['lag_power_quarters'])==p and 12<=int(row['minus_log2_gap'])<=40]
        assert len(pairs)==8
        pts=[(X(m),Y(math.log2(v))) for m,v in pairs]
        assert all(42<y<363 for x,y in pts)
        for (x,y),(x2,y2) in zip(pts[:-1],pts[1:]):s.append(line(x,y,x2,y2,col,3.7,dash))
        for x,y in pts:s.append(circle(x,y,4.5,col))
        if p in (1,3):
            s.append(text(925,y+7,'τ = d',23,col,'start',600))
            s.append(text(980,y-3,'1/4' if p==1 else '3/4',17,col,'start',600))
        else:s.append(text(925,y+7,label,23,col,'start',600))
    return ''.join(s)+'</svg>'
def run(folder):
    for lang in ('zh','en'):
        for stem,content in (('patch',drawpatch(lang=='zh')),('threshold',graph(lang=='zh',folder))):
            (HERE/(stem+'-'+lang+'.svg')).write_text(content,encoding='utf8')
    print('Four SVG figures generated.')
if __name__=='__main__':run(Path(sys.argv[1]) if sys.argv[1:] else HERE.parent/'data')
