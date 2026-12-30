"""Build the supplemental note. Reuse the main paper's MathML and print styles."""
from pathlib import Path
import sys,html,re
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'output'
sys.path.insert(0,str(HERE.parent.parent/'manuscript'))
import paper as main
main.HERE=HERE
def build(lang):
    zh=lang=='zh'
    src=(HERE/(lang+'.md')).read_text(encoding='utf8')
    pages=src.strip().split('<!-- page -->')
    assert len(pages)==17 and src.count('![')==2
    title=html.escape(pages[0].split('\n',1)[0].removeprefix('# '))
    name='zh-CN' if zh else 'en'
    css=main.CSS+"""
    .refs main>p.reference{font-size:.87em;margin-bottom:calc(.53em * var(--air));line-height:1.26}
    .refs main>h3{margin-top:calc(.72em * var(--air))}
    .refs main>p:last-child{margin-top:calc(.72em * var(--air))}
    .page:first-child h1{font-size:1.97em}
    """
    doc=[f'<!DOCTYPE html><html lang="{name}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{css}</style></head><body>']
    for n,source in enumerate(pages,1):
        sec=main.format_section(source.strip(),28 if n==17 else n,lang)
        if n==17:
            # The reference page also contains a short introduction.
            pos=sec.find('<h3>')
            intro=re.sub(r'\[([1-8])\]',r'<a class="citation" href="#ref\1">[\1]</a>',sec[:pos])
            sec=intro+sec[pos:]
        key=0 if n==1 else 1 if n<=3 else 2 if n<=8 else 3 if n<=11 else 4 if n<=14 else 5 if n==15 else 6
        tag=(['研究摘要','实验与曲率窗口','对任意波形的估计','局域源构造','信息限制与临界指数','量级估计','复核与文献'] if zh else
             ['Abstract','Protocol and curvature','Bounds for general waveforms','Localized matter','Information and sharpness','Physical scales','Validation and references'])[key]
        cat='理论补充稿  /  回波上界' if zh else 'Supplement  /  Echo bounds'
        status='一阶微扰研究稿　·　未经同行评议' if zh else 'First-order perturbation study  ·  Not peer reviewed'
        doc.append(f'<article id="p{n}" class="page'+(' refs' if n==17 else '')+'">'+
              f'<header><span><strong>ASTRA</strong><i>{cat}</i></span><span>{tag}</span></header>'+
              f'<main>{sec}</main><footer><span>{status}</span><b>{n:02d}　/　17</b></footer></article>')
    doc.append('</body></html>')
    return '\n'.join(doc)
def print_notes(langs):
    (OUT/'pdf').mkdir(exist_ok=True,parents=True)
    with main.sync_playwright() as play:
        try:browser=play.chromium.launch(channel='chrome',headless=True)
        except Exception:browser=play.chromium.launch(headless=True)
        for lang in langs:
            content=build(lang)
            tab=browser.new_page(viewport={'width':1120,'height':1600})
            tab.emulate_media(media='print')
            tab.set_content(content,wait_until='load')
            dims=tab.evaluate(main.FIT)
            print(lang,'size',[round(r['fs'],2) for r in dims])
            print(lang,'fill',[r['fill'] for r in dims])
            for r in dims:
                if r['over'] or r['fill']>1 or (r['small'] and r['small']<14.3):print('review',lang,r)
            counts=tab.evaluate("""()=>['article','.reference','figure','math','.equation','.formula-wrap','a[href^="https"]'].map(k=>document.querySelectorAll(k).length)""")
            print('pages, references, figures, math, equations, wrappers, links',counts)
            assert counts[:3]==[17,8,2] and counts[4:6]==[48,48],counts
            assert not any(r['fill']>1 or r['over'] for r in dims)
            dest=OUT/f'Astra-echo-bounds-{lang}.html'
            dest.write_bytes(tab.content().encode('utf8'))
            tab.goto(dest.as_uri(),wait_until='load')
            tab.evaluate('async()=>{await document.fonts.ready;await Promise.all([...document.images].map(i=>i.decode()))}')
            tab.pdf(path=str(OUT/'pdf'/f'Astra-echo-bounds-{lang}.pdf'),print_background=True,prefer_css_page_size=True,tagged=True,outline=True)
            tab.close()
        browser.close()
if __name__=='__main__':print_notes(sys.argv[1:] or ['zh','en'])
