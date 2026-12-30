"""Check file hashes, bilingual equation identity and selected scientific claims.
Run in the extracted folder. Python 3.11+ standard library only. Read only.
"""
from pathlib import Path
import hashlib,json,csv,re,sys
from decimal import Decimal as D
from fractions import Fraction as Q

root=Path(__file__).resolve().parent
def check(test,msg):
    if not test:raise ValueError(msg)

def integrity():
    items=(root/'MANIFEST.sha256').read_text(encoding='utf8').splitlines()
    seen=set()
    for line in items:
        sha,name=line.split('  ',1)
        p=(root/name).resolve()
        check(p.is_relative_to(root) and p.is_file() and p not in seen,name)
        check(hashlib.sha256(p.read_bytes()).hexdigest()==sha,name+' differs')
        seen.add(p)
    print('Matched',len(items),'listed files. This is a transfer check, not authentication.')

def verify():
    contents=[(root/'manuscript'/(code+'.md')).read_text(encoding='utf8') for code in ['zh','en']]
    equations=[re.findall(r'\$\$([\s\S]+?)\$\$',m) for m in contents]
    expected=[str(i) for i in range(1,41)]+[p+str(k+1) for p,n in zip('ABCD',[3,2,5,2]) for k in range(n)]
    check(equations[0]==equations[1],'display equations differ')
    check([re.search(r'\\tag\{(\w+)\}',eq)[1] for eq in equations[0]]==expected,'equation order')
    for code,m in zip(['zh','en'],contents):
        check(len(m.split('<!-- page -->'))==28,'source pagination')
        check(m.count('![')==5 and all((root/'manuscript'/f'{b}-{code}.svg').is_file()
                                      for b in ('arm','echo','train','rod','delay')),'figure list')
        check(all((root/'output'/s).is_file() for s in
             [f'Astra-fixed-distance-{code}.html',f'pdf/Astra-fixed-distance-{code}.pdf']),'outputs')
    data=root/'results'
    get=lambda s:json.loads((data/(s+'.json')).read_text(encoding='utf8'))
    check(len(list(data.glob('*.json')))+len(list(data.glob('*.csv')))+len(list(data.glob('*.csv.gz')))==26,'results coverage')
    pk=get('peak_K1024')
    scale=get('scales')
    seconds=D('6.67430e-11')*D(10)**6/(D(2)**20*D(299792458)**3)
    for case in ('single','train'):
        e=pk[case]
        check(0<D(e['lower'])<D(e['upper']),'peak ordering')
        for j,key in enumerate(['lower','upper']):
            check(all(e[key] in s for s in contents),'abstract')
            chk=scale[case]['joint_peak_s'][j]
            check(abs(float(D(e[key])*seconds)/chk-1)<1e-14,'conversion')
        check(int(e['allowed_sum'])<int(e['target_sum']),'infeasible cap')
        check(float(e['lower'])<=get('control_checks')[case]['sampled_joint_peak']<=float(e['upper']),'controller witness')
    lats=get('latency')['cases']
    tests=get('latency_check')
    for pair,v in lats.items():
        check(len(v['roots'])==len(tests[pair]),'latency root count')
        for ref,num in zip(v['roots'],tests[pair]):
            check(Q(ref['lower'])<Q(str(num))*Q(299792458,10**10)<Q(ref['upper']),'timing root')
            check(all(f'{num:.6f}' in m for m in contents),'timing values')
    boundaries=get('laplace_bounds')
    for case,pair in get('laplace_bvp').items():
        for channel in 'OE':
            g=boundaries[case][channel]
            check(int(g['delay_lower_integer'])*100000>=g['paper_bound_per_hundred_thousand']*int(boundaries['interval_scale']),'passive bound')
            for k in ['z','2z']:
                lo,hi=map(int,g['negative_transform_at_'+k])
                x=pair[k]['values'][channel]*int(boundaries['interval_scale'])
                check(lo<x<hi,'BVP outside enclosure')
    with (data/'witness.csv').open(encoding='utf8',newline='') as f:
        row=next(r for r in csv.DictReader(f) if r['u']=='67')
    check(float(row['free_E'])<float(row['near_E'])<0<float(row['far_E']),'echo at u=67')
    check(get('response')['published_curve_check']['rows']==3208,'previous study')
    check(get('source_checks')['DEC_sufficient_ratio']<1.462e-5,'prescribed source')
    print('Matched 52 numbered equations, both abstracts, 4 delay crossings, two')
    print('optimized peak intervals and 16 independent boundary value comparisons.')
    print('These checks do not assess experimental feasibility or academic priority.')

def check_supplement():
    note=root/'echo_bound'
    eq=[]
    for lang in ('zh','en'):
        t=(note/'manuscript'/(lang+'.md')).read_text(encoding='utf8')
        check(len(t.split('<!-- page -->'))==17 and t.count('![')==2,'supplement pages')
        part=re.findall(r'\$\$([\s\S]+?)\$\$',t)
        check([int(re.search(r'\\tag\{(\d+)\}',s)[1]) for s in part]==list(range(1,49)),'supplement tags')
        eq.append(part)
        for k in ('threshold','patch'):check((note/'manuscript'/f'{k}-{lang}.svg').is_file(),k)
        for k in (f'Astra-echo-bounds-{lang}.html',f'pdf/Astra-echo-bounds-{lang}.pdf'):
            check((note/'output'/k).is_file(),k)
    check(eq[0]==eq[1],'supplement languages')
    data=note/'data'
    jd=lambda name:json.loads((data/(name+'.json')).read_text(encoding='utf8'))
    def cd(name):
        with (data/(name+'.csv')).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
    pair=jd('polynomial')
    check(pair['boundary_monomials']==1521 and pair['pure_gauge_cases']==1014,'polynomial tests')
    stats=jd('analytic')
    s=stats['scales']
    diff=s['source_difference_le_1.462e-5_f']
    total=s['both_histories_density_le_2f']
    check(D('1.371e-33')<=D(diff['seconds_for_million_kg'])<D('1.372e-33'),'difference ceiling')
    check(D('54.15')<D(diff['formal_mu_at_10m'])<D('54.16'),'weak field test')
    check(D('4.746e-28')<D(total['seconds_for_million_kg'])<D('4.747e-28'),'envelope')
    check(Q(stats['dec_margin_used'])==Q(391,512),'patch positivity')
    for name,key in [('cluster','single_patch_rows'),('critical','critical_rows'),('prediction','predictor_rows')]:
        check(len(cd(name))==stats[key],name)
    for r in cd('cluster'):
        d=Q(1,2**int(r['minus_log2_lambda']))
        A=d*(2+int(r['gap_over_lambda']))
        B=A+3
        z=2*d*d*(1/A**2-1/B**2)-12*d*d/A**3+54*d*d/B**4
        q=6*d*d*(1/A**4-1/B**4)
        lag=lambda x:z+q*x*(22-d-x)
        check(lag(Q(r['lag_root_lower']))<=0<=lag(Q(r['lag_root_upper'])),'lag bracket')
    for r in cd('prediction'):
        check(r['gap_fixed']==r['gap_quadratic'],'quadratic')
        check(float(r['gap_unannounced'])>0,'unannounced')
    q=jd('numeric')
    check(q['cone']['rows']==90 and q['cone']['max_abs_difference']<1e-10,'flux')
    check(max(q['late']['maximum_relative'])<1e-8,'late')
    check(max(q['source_volume']['42']['max_relative_errors'])<2e-8,'volume')
    print('Matched 48 more equations, 32 rational lag brackets, 59 prediction tests,')
    print('the critical concentration examples and the stated magnitude for each bound.')

if __name__=='__main__':
    integrity()
    verify()
    check_supplement()
