"""Time-domain study and system-level checks. Output curves are samples, not proofs."""
from __future__ import annotations
import sys,json,csv,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from arm import (np,clock_grid,protocols,pulse_train,invariant,controlled,
                 earlier,LENGTH,SEC,VEL,ACC,EPS,R,LIGHT)
def check(ok,note):
    if not ok:raise ArithmeticError(note)

def statistics(t,protocol):
    step=t[1]-t[0]
    def extrema(a):
        left=int(a.argmin());right=int(a.argmax())
        return dict(minimum=float(a[left]),u_min=float(t[left]),maximum=float(a[right]),
                    u_max=float(t[right]),absolute_maximum=float(abs(a).max()))
    out={name:extrema(z) for name,z in protocol.items()}
    for name in ['E','O']:
        data=protocol[name]
        out[name].update(area=float(math.fsum(data)*step),
                         area_positive=float(math.fsum(data[data>0])*step),
                         area_negative=float(-math.fsum(data[data<0])*step))
    return out

def save_csv(path,t,data,protocols,mask):
    v={'u':t,'free_range':data['B'],'range_rate':data['V'],'range_acceleration':data['A']}
    for key,r in protocols.items():
        for component in ('O','E','D'):
            if component!='D' or key=='causal':v[key+'_'+component]=r[component]
    step=t[1]-t[0]
    v['invariant']=invariant(protocols['free'],step)
    with path.open('w',encoding='utf-8',newline='') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(v)
        for row in zip(*(z[mask] for z in v.values())):
            w.writerow([format(float(x),'.16g') for x in row])

def examine(t,raw,tag,folder):
    step=t[1]-t[0]
    result=protocols(raw,step)
    C=invariant(result['free'],step)
    tests={name:statistics(t,r) for name,r in result.items()}
    # A deliberately unrelated common translation and a separate residual,
    # with both endpoints reset. The identity still has to hold.
    trial=controlled(raw,step,p=.21*raw['V']+np.sin(t)*raw['B']*.70,
                     q=.77*earlier(raw['B'],int(2/step))-.05*raw['A'])
    extra=dict(result)
    extra['arbitrary']=trial
    defect=max(float(np.max(np.abs(invariant(r,step)-C))) for r in extra.values())
    check(defect<2e-12,'controller-independent waveform')
    m=json.loads((folder/'moments.json').read_text(encoding='utf8'))
    factor=1 if tag=='single' else 2
    J=math.fsum(C*(t-67)**2)*step/2
    check(abs(J/(m['J']*factor)-1)<5e-9,'joint moment')
    for name in ('near','far','half','causal'):
        for channel in ('E','O'):
            info=tests[name][channel]
            check(info['minimum']<0<info['maximum'],'opposite signs')
            check(abs(info['area'])<2.e-10,'zero area')
    check(abs(tests['free']['E']['area']-m['free_E_area']*factor)<1e-9,'free area')
    check(max(tests['free']['E']['maximum'],tests['free']['O']['maximum'])<1.e-13,'free signs')
    diagnostic=dict(invariant_max_difference=defect,J_observed=J,
            integrated_positive_lower=float(np.sum(abs(C))*step/6),
            peak_range_m=float(np.max(abs(raw['B']))*LENGTH),
            near_peak_speed_m_s=float(np.max(abs(raw['V']))*VEL),
            near_peak_acceleration_m_s2=float(np.max(abs(raw['A']))*ACC),
            kinetic_per_kg_J=float((np.max(abs(raw['V']))*VEL)**2/2),
            one_kg_equal_countermass_peak_kinetic_J=float((np.max(abs(raw['V']))*VEL)**2))
    if tag=='single':
        with (folder/'witness.csv').open(encoding='utf8',newline='') as f: gold=list(csv.DictReader(f))
        diffs=[]
        for row in gold:
            it=int((float(row['u'])-t[0])/step)
            for k in ('free','near','far'):
                for kind in ('O','E'):
                    diffs.append(abs(float(row[k+'_'+kind])-result[k][kind][it]))
            diffs.extend((abs(float(row['B'])-raw['B'][it]),abs(float(row['shape'])-C[it])))
        diagnostic['witness_difference']=float(max(diffs))
        check(max(diffs)<3.e-12,'exact sample agreement')
    else:
        # Compare over one period strictly inside the common stable window.
        diagnostic['central']={}
        pick=(t>=180)&(t<188)
        for key,r in result.items():
            data=r['E'][pick]
            mean=float(math.fsum(data)/len(data))
            diagnostic['central'][key]=dict(mean=mean,
                    max_abs_from_mean=float(np.max(np.abs(data-mean))))
        expected=m['free_E_mean_train']
        for key,factor in [('free',1.),('near',0.),('far',0.),('half',0.),
                           ('causal',0.),('low',.01),('high',-.01)]:
            check(abs(diagnostic['central'][key]['mean']-expected*factor)<3.e-12,
                    'full-cycle response')
    end=144 if tag=='single' else 392
    mask=(t>=-8)&(t<=end)&((np.arange(len(t))%int(.125/step))==0)
    save_csv(folder/(tag+'.csv'),t,raw,result,mask)
    return dict(sampled=tests,metrics=diagnostic)

def audit(folder,reference=None):
    step=1./64
    t=np.arange(-24.,408.,step)
    g=clock_grid(t,n=48)
    coarse=clock_grid(t[::8],n=32)
    err={k:float(np.max(abs(v-g[k][::8]))) for k,v in coarse.items()}
    check(max(err.values())<4e-12,'spatial resolution')
    train=pulse_train(g,step)
    res=dict(epsilon=EPS,time_unit=R/LIGHT,signal_unit_s=SEC,range_unit_m=LENGTH,
             velocity_unit=VEL,acceleration_unit=ACC,grid_step=step,quadrature_changes=err)
    for k,v in [('single',g),('train',train)]:
        res[k]=examine(t,v,k,folder)
        print(k,'metrics',res[k]['metrics'])
        print(k,'sampled E (min, max, signed area, positive area)')
        for name,report in res[k]['sampled'].items():
            r=report['E']
            print(name,*(f"{r[j]:.10g}" for j in ('minimum','maximum','area','area_positive')))
    if reference:
        with Path(reference).open(encoding='utf-8-sig',newline='') as f:
            rows=list(csv.DictReader(f))
        s={'single':g['out'],'echo_single':g['echo'],'train':train['out'],'echo_train':train['echo']}
        test={key:max(abs(float(row[key])-z[round((float(row['u'])-t[0])/step)])
                for row in rows) for key,z in s.items()}
        check(max(test.values())<2e-12,'published time series')
        print('External reference rows',len(rows),'differences',test)
        res['published_curve_check']={'rows':len(rows),'max_errors':{k:float(x) for k,x in test.items()}}
    (folder/'response.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return res

if __name__=='__main__':
    audit(Path(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else None)
