"""Build the editable print HTML and the PDF from the two Markdown sources.
Optional typesetting dependencies are listed in typesetting.txt. No network
access is required by the build. Use Chrome or a Playwright Chromium install.
"""
import re,sys,html,os,json,base64
from pathlib import Path
import xml.etree.ElementTree as ET
if os.environ.get('ASTRA_TYPES_LIB'):
    sys.path.insert(0,os.environ['ASTRA_TYPES_LIB'])
from markdown_it import MarkdownIt
from latex2mathml.converter import convert
from playwright.sync_api import sync_playwright
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'output'
MD=MarkdownIt('commonmark',{'html':False}).enable('table')

def norm(tex):
    tex=re.sub(r'\\(t?frac)\s*([0-9a-zA-Z])\s*([0-9a-zA-Z])',r'\\\1{\2}{\3}',tex)
    tex=re.sub(r'\\(t?frac)\s*([0-9a-zA-Z])(?=[{\\])',r'\\\1{\2}',tex)
    tex=re.sub(r'\\sqrt\s*([0-9])(?!\d)',r'\\sqrt{\1}',tex)
    tex=re.sub(r'\\(mathcal|mathbf|mathbb|hat|widehat|widetilde|overline|bar)\s+([a-zA-Z0-9])',r'\\\1{\2}',tex)
    tex=re.sub(r'\\rm\s+([a-zA-Z]+)',r'\\mathrm{\1}',tex)
    tex=tex.replace(r'\tfrac',r'\frac').replace(r'\widetilde\sigma',r'\widetilde{\sigma}')
    tex=tex.replace(r'\hat0',r'\hat{0}').replace(r'\hat y',r'\hat{y}')
    # Addresses the difference between TeX delimiters and fenced MathML.
    tex=tex.replace(r'\|',r'\Vert ')
    tex=tex.replace("'''",r'^{\prime\prime\prime}').replace("''",r'^{\prime\prime}')
    return ' '.join(tex.split())
def format_section(source,n,lang):
    maths=[]
    def formula(m):
        tex=norm(m[1] or m[2])
        tag=re.search(r'\\tag\{([A-Z]?\d+)\}',tex)
        if tag:tex=tex[:tag.start()].strip()
        math=convert(tex,display='block' if m[1] else 'inline')
        elem=ET.fromstring(math)
        shown=''.join(elem.itertext())
        if '\\' in shown or 'frac' in shown or 'mathcal' in shown:
            raise RuntimeError((lang,n,tex,shown))
        math=math.replace('<math ',f'<math aria-label="{html.escape(tex,quote=True)}" ',1)
        if m[1]:
            if not tag:raise ValueError('Equation without number')
            math=f'<span class="equation" id="eq{tag[1]}"><span class="formula">{math}</span><span class="num">({tag[1]})</span></span>'
        maths.append(math)
        return 'ASTRAMATHX'+str(len(maths)-1)+'END'
    s=re.sub(r'\$\$([\s\S]+?)\$\$|\$([^\n$]+)\$',formula,source)
    if '$' in s:raise RuntimeError(s)
    s=MD.render(s)
    s=re.sub(r'ASTRAMATHX(\d+)END',lambda m:maths[int(m[1])],s)
    s=re.sub(r'<p>(<span class="equation"[^\n]+)</p>',r'<div class="formula-wrap">\1</div>',s)
    def svg(m):
        path=m[1]
        if not re.fullmatch('[a-z]+-(zh|en).svg',path):raise ValueError(path)
        enc=base64.b64encode((HERE/path).read_bytes()).decode()
        return f'<figure class="{path.split("-")[0]}"><img src="data:image/svg+xml;base64,{enc}" alt="{m[2]}"><figcaption>{m[2]}</figcaption></figure>'
    s=re.sub('<p><img src="([^"]+)" alt="([^"]*)" */?></p>',svg,s)
    s=re.sub(r'<h2>(\d+|附录 [A-D]|Appendix [ABCD])　',r'<h2><span class="index">\1</span>',s)
    if n==28:
        s=re.sub(r'<p>\[(\d+)\] ',r'<p class="reference" id="ref\1"><b>[\1]</b> ',s)
    else:
        def citation(m):
            return '<span class="citation">['+','.join('<a href="#ref'+i+'">'+i+'</a>' for i in m[1].split(','))+']</span>'
        s=re.sub(r'(?<![\w/])\[([1-9]|1[0-2]|2,3|3,4|2,5|9,10)\](?=[。 ，,.\n<]|$)',citation,s)
    # Keep trailing punctuation on the same line as the inline formula.
    s=re.sub(r'(<math\b[^>]*display="inline"(?:(?!</math>).)*</math>)([。，、：？！,.]+)',r'<span class="bond">\1\2</span>',s)
    return s

CSS="""
:root{--ink:#132f43;--text:#172c38;--accent:#006f62;--muted:#516674;--pale:#edf6f4;--line:#bdced1;
--sans:Arial,"Microsoft YaHei","Noto Sans SC",sans-serif;--roman:Cambria,Georgia,"Times New Roman",serif}
*{box-sizing:border-box}html,body{padding:0;margin:0}body{background:#e6ecee;color:var(--text);font-family:var(--roman)}
html[lang^=zh] body{font-family:Cambria,"Noto Serif SC","Songti SC","SimSun",serif;font-weight:450}
.page{background:white;position:relative;width:210mm;height:297mm;margin:16px auto;break-after:page;
padding:22mm 19mm 19mm;box-shadow:0 2px 18px #0001;--fs:16px;--air:1;--lead:1.5}
.page:last-child{break-after:auto}
.page>header,.page>footer{position:absolute;left:19mm;right:19mm;display:flex;align-items:center;justify-content:space-between;
font-family:var(--sans);color:var(--muted);font-weight:400;letter-spacing:.035em;font-size:11.5px}
.page>header{height:11mm;top:6mm;border-bottom:1px solid var(--line)}
.page>footer{height:10mm;bottom:5.3mm;border-top:1px solid var(--line)}
.page>header strong{font-family:Arial,sans-serif;margin-right:14px;letter-spacing:.17em;color:var(--accent);font-size:13px}
.page>header i{font-style:normal;color:var(--muted)}
.page>footer b{font-variant-numeric:tabular-nums;font-size:12px;font-weight:600;letter-spacing:.08em;color:var(--ink)}
main{display:flow-root;font-size:var(--fs);line-height:var(--lead);text-align:left;word-break:normal;overflow-wrap:normal}
main>*:first-child{margin-top:0}
main>*:last-child{margin-bottom:0}
p,ol,ul,table,figure,blockquote,.formula-wrap{margin:0 0 calc(.8em * var(--air))}
p{orphans:2;widows:2}p,li,figcaption{text-wrap:pretty}.bond{white-space:nowrap}ol,ul{padding-left:1.48em}
li{margin:.42em 0;padding-left:.26em}li::marker{color:var(--accent);font-weight:600}
h1,h2,h3{font-family:var(--sans);text-wrap:pretty;color:var(--ink);font-weight:650}
h1{font-size:2.02em;line-height:1.13;margin:0 0 .35em;letter-spacing:-.025em}
:lang(zh) h1{font-size:2.12em;letter-spacing:.005em}
h1+h3{font-size:1.13em;font-weight:500;color:var(--accent);margin:0 0 calc(1.4em * var(--air));padding-bottom:.85em;
border-bottom:2px solid var(--accent);line-height:1.32}
h2{font-size:1.43em;line-height:1.27;margin:0 0 calc(1em * var(--air));letter-spacing:-.015em}
:lang(zh) h2{letter-spacing:.01em;font-size:1.54em}
.index{color:var(--accent);font-weight:600;margin-right:.75em;display:inline-block}
h3{font-size:1.05em;line-height:1.35;color:var(--accent);margin:calc(1.18em * var(--air)) 0 calc(.53em * var(--air))}
:lang(zh) h3{font-size:1.10em}
strong{font-weight:700;color:var(--ink)}:lang(zh) strong{font-family:var(--sans);font-weight:650}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}.citation{font:500 .83em var(--sans);white-space:nowrap;color:var(--accent)}
blockquote{padding:.7em 1em .79em;border-left:3px solid var(--accent);background:var(--pale);font-size:.94em;color:#16493f}
blockquote>p{margin:0}blockquote strong{color:#16493f}
table{width:100%;border-collapse:collapse;font-family:var(--sans);font-size:.858em;line-height:1.45;vertical-align:top;
font-variant-numeric:tabular-nums;border-top:1.35px solid var(--accent);border-bottom:1.1px solid var(--accent)}
th,td{padding:calc(.48em * var(--air)) .62em;border-bottom:.8px solid #cddadc}th{background:var(--pale);color:#15483f;font-weight:600}
tbody tr:last-child td{border-bottom:0}
td[style*="right"],th[style*="right"]{white-space:nowrap}
.reference{position:relative;padding-left:2.6em;margin:0 0 calc(.82em * var(--air));font-size:.93em;line-height:1.37;font-family:var(--roman)}
.reference b{left:0;top:.12em;position:absolute;font:600 .82em var(--sans);color:var(--muted)}
.refs main>p:last-child{margin-top:1em;padding-top:.8em;border-top:1px solid var(--line);font-size:.88em}
math{font-family:"Cambria Math","STIX Two Math","Latin Modern Math",math;font-size:1.02em;font-weight:400;color:#122d43}
math[display=inline]{white-space:nowrap;margin:0 .02em}
:lang(zh) math[display=inline]{font-size:1.06em}
.formula-wrap{margin:calc(.75em * var(--air)) 0 calc(.87em * var(--air))}
.equation{display:grid;grid-template-columns:minmax(0,1fr) 2.55em;align-items:center;line-height:1.27;color:var(--ink)}
.formula{justify-self:center;width:max-content;padding:.17em 0;font-size:1.08em}
.formula math{font-size:1em}
.num{font:.82em var(--sans);color:var(--muted);text-align:right}
figure{margin-left:0;margin-right:0}img{width:100%;height:auto;display:block}
figcaption{padding:.65em 0 .68em 0;color:#3b5969;font:.805em/1.5 var(--sans);border-bottom:1px solid var(--line)}
@page{size:A4;margin:0}
@media print{html,body{width:210mm;background:white;-webkit-print-color-adjust:exact;print-color-adjust:exact}
.page{margin:0;box-shadow:none}}
@media screen and (max-width:815px){
body{background:white}.page{width:100%;height:auto;padding:28px 5%;margin:0;box-shadow:none;--fs:16.5px!important;--air:1!important}
.page>header,.page>footer{position:static;height:auto;padding-block:9px;font-size:10px;letter-spacing:0}.page>header{margin-bottom:18px}.page>footer{margin-top:22px}
.page>header i{display:none}h1,:lang(zh) h1{font-size:1.6em}h2,:lang(zh) h2{font-size:1.37em}
.equation{display:flex;justify-content:space-between;gap:1em;width:max-content;min-width:100%}
table{display:block;overflow:auto}.formula-wrap{overflow:auto}main{overflow-wrap:anywhere}p math{max-width:100%;overflow-x:auto}
}
"""
def build(lang):
    zh=lang=='zh'
    name='zh-CN' if zh else 'en'
    data=(HERE/(lang+'.md')).read_text(encoding='utf8')
    pages=data.strip().split('<!-- page -->')
    assert len(pages)==28 and data.count('![')==5
    title=html.escape(pages[0].split('\n',1)[0].removeprefix('# '))
    doc=[f'<!DOCTYPE html><html lang="{name}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{CSS}</style></head><body>']
    for n,source in enumerate(pages,1):
        sec=format_section(source.strip(),n,lang)
        key=0 if n==1 else 1 if n<=4 else 2 if n<=6 else 3 if n<=11 else 4 if n<=13 else 5 if n<=18 else 6 if n<=23 else 7 if n<=27 else 8
        tag=(['研究摘要','测量与几何','局域物质源','定间距与优化','数值对照','被动弹性支撑','控制、测量与复核','计算附录','参考文献'] if zh else
             ['Abstract','Protocol and geometry','Local source','Fixed separation and optimization','Numerical comparisons','Passive elastic supports','Control, measurement and checks','Methods','References'])[key]
        category='广义相对论  /  引力计时' if zh else 'General relativity  /  Timing'
        status='一阶微扰研究稿　·　未经同行评议' if zh else 'First-order perturbation study  ·  Not peer reviewed'
        doc.append(f'<article id="p{n}" class="page'+(' refs' if n==28 else '')+'">'+
              f'<header><span><strong>ASTRA</strong><i>{category}</i></span><span>{tag}</span></header>'+
              f'<main>{sec}</main><footer><span>{status}</span><b>{n:02d}　/　28</b></footer></article>')
    doc.append('</body></html>')
    return '\n'.join(doc)
FIT=r"""async ()=>{
 await document.fonts.ready;
 await Promise.all(Array.from(document.images).map(i=>i.decode()));
 const zh=document.documentElement.lang.includes('zh');
 const entries=[],pages=Array.from(document.querySelectorAll('article'));
 for (let i=0;i<pages.length;i++){
  const sheet=pages[i], main=sheet.querySelector('main');
  const room=sheet.querySelector('footer').getBoundingClientRect().top-main.getBoundingClientRect().top-17;
  const formulas=[...main.querySelectorAll('.formula')];
  function set(fs,air) {
    sheet.style.setProperty('--fs',fs.toFixed(2)+'px');
    sheet.style.setProperty('--air',air.toFixed(3));
    sheet.style.setProperty('--lead',((zh?1.50:1.323)+.155*air).toFixed(3));
    formulas.forEach(f=>f.style.removeProperty('font-size'));
    for(const f of formulas) {
      const max=f.parentElement.getBoundingClientRect().width-f.parentElement.querySelector('.num').getBoundingClientRect().width-6;
      const w=f.getBoundingClientRect().width;
      if(w>max)f.style.fontSize=(parseFloat(getComputedStyle(f).fontSize)*max/w-.03).toFixed(2)+'px';
    }
    return main.getBoundingClientRect().height;
  }
  const f0=zh?16.7:18.2;
  let fs=f0,air=1.00;
  if(set(fs,.86)>room*.976){
    for(let j=0;j<40&&set(fs,.85)>room*.976;j++)fs-=.125;
  }else{
    for(let j=0;j<8&&set(fs,1.13)<room*.92;j++)fs+=.125;
  }
  let a=.71,b=1.49;
  for(let n=0;n<10;n++){
   const m=(a+b)/2;
   if(set(fs,m)>room*.974)b=m;else a=m;
  }
  air=a;let height=set(fs,air);
  const w=main.getBoundingClientRect();
  const over=[];
  for(const e of main.querySelectorAll('p,h1,h2,h3,math,table,ol,ul,li,img,figcaption,.formula,.equation,.num,td,th')){
   const r=e.getBoundingClientRect();
   if(r.right>w.right+2 || r.left<w.left-2 || r.bottom>w.bottom+3)over.push([e.tagName,e.textContent.slice(0,28),Math.round(r.right-w.right)]);
  }
  entries.push({n:i+1,fs,air:+air.toFixed(2),fill:+(height/room).toFixed(3),
    small:formulas.length?Math.round(Math.min(...formulas.map(f=>parseFloat(getComputedStyle(f).fontSize)))*10)/10:null,over});
 }
 return entries;
}"""
def print_papers(langs):
    (OUT/'pdf').mkdir(exist_ok=True,parents=True)
    with sync_playwright() as playwright:
        try:browser=playwright.chromium.launch(channel='chrome',headless=True)
        except Exception:browser=playwright.chromium.launch(headless=True)
        for lang in langs:
            doc=build(lang)
            page=browser.new_page(viewport={'width':1120,'height':1600})
            page.emulate_media(media='print')
            page.set_content(doc,wait_until='load')
            measurements=page.evaluate(FIT)
            print(lang,'font sizes',[round(r['fs'],2) for r in measurements])
            print(lang,'fill levels',[r['fill'] for r in measurements])
            for r in measurements:
                if r['over'] or r['fill']>1 or (r['small'] and r['small']<14.3):print('review',lang,r)
            counts=page.evaluate("""()=>['article','.reference','figure','math','.equation','.formula-wrap','a[href^="https"]'].map(k=>document.querySelectorAll(k).length)""")
            print('pages, references, figures, math, equations, wrappers, links',counts)
            assert counts[:3]==[28,12,5] and counts[4:6]==[52,52],counts
            assert not any(r['fill']>1 or r['over'] for r in measurements)
            dest=OUT/f'Astra-fixed-distance-{lang}.html'
            dest.write_bytes(page.content().encode('utf8'))
            # Print the same self-contained HTML that ships with the manuscript.
            page.goto(dest.as_uri(),wait_until='load')
            page.evaluate('async()=>{await document.fonts.ready;await Promise.all([...document.images].map(i=>i.decode()))}')
            page.pdf(path=str(OUT/'pdf'/f'Astra-fixed-distance-{lang}.pdf'),print_background=True,
                     prefer_css_page_size=True,tagged=True,outline=True)
            page.close()
        browser.close()
if __name__=='__main__':print_papers(sys.argv[1:] or ['zh','en'])
