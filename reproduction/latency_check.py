"""Check near-only delay signs by direct radial integration.
Compute a sampled curve for the timing example, separately from the proof.
"""
from pathlib import Path
from fractions import Fraction as Q
import sys,json,csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
from arm import np,clock_grid,SEC,R,LIGHT
from certify import require
from scipy.optimize import brentq
def check(out):
    tab=json.loads((out/'latency.json').read_text(encoding='utf8'))
    result={}
    rows=[]
    for time in (50,67):
        free=clock_grid(np.array([float(time)]),n=54,dyn=False)
        def evalcase(delay):
            dom=np.asarray(delay,dtype=float).ravel()
            raw=clock_grid(np.concatenate([time-dom,time+6-dom]),n=54,dyn=False)
            p,last=np.split(raw['B'],2)
            return dict(O=free['out'][0]-p,E=free['echo'][0]-p-last,
                        distance_error=free['B'][0]-p)
        grid=np.arange(0.,73.,1/32)
        cur=evalcase(grid)
        for kind in ('O','E'):
            ref=tab['cases'][str(time)+'_'+kind]
            indices=np.flatnonzero(cur[kind][1:]*cur[kind][:-1]<0)
            require(len(indices)==len(ref['roots']),'number of observed crossings')
            found=[]
            for j,r in zip(indices,ref['roots']):
                root=brentq(lambda x:evalcase([x])[kind][0],grid[j],grid[j+1],xtol=3.e-14)
                require(float(Q(r['lower']))<root<float(Q(r['upper'])),'root enclosure')
                ticks=root*R/LIGHT*1.e9
                require(r['ns_lower_millionths']<ticks*1.e6<r['ns_upper_millionths'],'units')
                found.append(ticks)
            require(abs(ref['d0']-cur[kind][0])<2e-12 and abs(ref['d1']-cur[kind][32])<2e-12,'delay samples')
            result[f'{time}_{kind}']=found
        draw=np.concatenate([np.arange(0.,.5,1/256),grid[16:321]])
        cur=evalcase(draw)
        for j,d in enumerate(draw):
            rows.append([time,d,d*R/LIGHT*1.e9,cur['O'][j],cur['E'][j],cur['E'][j]*SEC,
                        cur['distance_error'][j]])
    with (out/'latency_curve.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['u','delay','delay_ns','O','E','echo_s','separation_at_emission'])
        for row in rows:w.writerow([format(x,'.16g') for x in row])
    (out/'latency_check.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    print('Timing roots by quadrature (ns):',result)
    return result
if __name__=='__main__':check(Path(sys.argv[1]))
