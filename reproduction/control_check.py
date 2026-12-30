"""Separate numerical stress tests for the control enclosure and null histories.
The independent linear program checks an entire phase class of the delay samples.
It does not replace the rational lower certificate or the global interpolation proof.
"""
from __future__ import annotations
from pathlib import Path
import sys,csv,json,gzip
sys.path.insert(0,str(Path(__file__).resolve().parent))
from arm import (np,clock_grid,controlled,protocols,pulse_train,earlier,
                 invariant,SEC,ACC,VEL,SQ6,roots_legendre,comb)
from scipy.optimize import linprog
from scipy.interpolate import CubicSpline

def require(test,desc):
    if not test:raise ArithmeticError(desc)

def lp(t,base,case):
    # Unknown endpoint positions directly in the inequalities. No construction
    # of the forward/backward envelopes of peak.py is used.
    n=case['count']
    t0=case['array_start']/case['K']-5
    u=t0+3.*np.arange(-1,n)
    o=base['O'](u)
    e=base['E'](u)
    # positions at indices 1,...,n-1, with p=0 outside
    unit=np.eye(n)
    def vertex(index):
        return unit[index-1] if 1<=index<n else np.zeros(n)
    left=[];rhs=[]
    for i in range(-1,n):
        left.extend([vertex(i+1)-vertex(i)-unit[-1],
                     2*vertex(i+1)-vertex(i)-vertex(i+2)-unit[-1]])
        rhs.extend([-o[i+1],-e[i+1]])
    r=linprog(unit[-1],A_ub=left,b_ub=rhs,bounds=(None,None),method='highs-ds',
              options={'primal_feasibility_tolerance':1.e-10,'dual_feasibility_tolerance':1.e-10})
    require(r.success,'numerical LP')
    lo=float(case['lower'])
    hi=float(case['upper'])
    require(lo-2.e-10<=r.fun<=hi+2.e-10,'LP phase check')
    return dict(lower_phase_LP=float(r.fun),difference_from_lower=float(r.fun-lo),
                n=n,first_u=t0)

def smooth_weight(z):
    # Convolution of a unit triangular cardinal basis function and the
    # normalized compact polynomial mollifier used in the certificate.
    nodes,w=roots_legendre(16)
    C=1/(2*sum(comb(8,j)*(-1)**j/(2*j+1) for j in range(9)))
    s=0.
    cuts=sorted(set([-1.,1.]+[x for x in (z-1,z,z+1) if -1<x<1]))
    for a,b in zip(cuts,cuts[1:]):
        v=(a+b+(b-a)*nodes)*.5
        s+=C*(b-a)/2*(w@((1.-v*v)**8*np.maximum(1.-abs(z-v),0.)))
    return s

def verify_knots(folder,name,case,base):
    K=case['K']
    n=((135 if name=='single' else 383)+5)*K+1
    p=np.zeros(n)
    den=int(case['roundoff_scale'])
    seen=-1
    with gzip.open(folder/(name+'_knots.csv.gz'),'rt',encoding='ascii',newline='') as f:
        inp=csv.reader(f)
        next(inp)
        for j,s in inp:
            j=int(j)
            require(j>seen and j>=7*K+2 and j<n-2,'compact knot support')
            p[j]=int(s)/den/SQ6
            seen=j
    best={k:-np.inf for k in ['O','E']}
    worst={k:np.inf for k in ['O','E']}
    for h in [0.,.125,.5,.875]:
        t=(np.arange(n)+h)/K-5.
        weights=[smooth_weight(h-j) for j in range(-1,3)]
        require(abs(sum(weights)-1)<1.e-12 and min(weights)>=-1.e-14,'mollifier')
        loc=sum(w*earlier(p,-j) for j,w in zip(range(-1,3),weights))
        first=earlier(loc,-3*K)
        second=earlier(loc,-6*K)
        for k,v in [('O',base['O'](t)+first-loc),('E',base['E'](t)+2*first-loc-second)]:
            best[k]=max(best[k],float(v.max()))
            worst[k]=min(worst[k],float(v.min()))
    peak=max(best.values())
    require(float(case['lower'])-1e-9<peak<float(case['upper'])+1e-9,
            'continuous candidate numerical check')
    return dict(sampled_max=best,sampled_min=worst,sampled_joint_peak=peak,
                fractions=[0,.125,.5,.875],
                accel_upper_A_SI=case['smoothed_p_accel_bound']*ACC,
                accel_upper_B_SI=case['smoothed_q_accel_bound']*ACC,
                max_speed_upper_A_SI=case['control_max_slope']*VEL)

def replays(t,raw,h,tag,folder):
    # F and C can be varied separately in the test-particle limit.
    # For playback with the source OFF, optical legs are just in flat space.
    Z={k:np.zeros_like(v) for k,v in raw.items()}
    cases={'00':controlled(Z,h),'10':controlled(raw,h),
           '01':controlled(Z,h,p=raw['B']),'11':controlled(raw,h,p=raw['B'])}
    records=[]
    for point in ([50,67,78] if tag=='single' else [180,184]):
        j=int((point-t[0])/h)
        for k in ['O','E','D']:
            row={'pulse':tag,'u':point,'observable':k}
            for label,value in cases.items():
                row['field_controller_'+label]=float(value[k][j])
            records.append(row)
    diff=max(float(np.max(abs(cases['11'][z]-cases['10'][z]-cases['01'][z]+cases['00'][z])))
             for z in ('O','E','D'))
    require(diff<2e-13,'playback differences')
    return diff,records

def check(folder,K=1024):
    h=1./64
    t=np.arange(-24.,408.,h)
    g=clock_grid(t,n=38,dyn=False)
    peak=json.loads((folder/f'peak_K{K}.json').read_text(encoding='utf8'))
    records=[]
    report={}
    for tag,raw in [('single',g),('train',pulse_train(g,h))]:
        far=controlled(raw,h,q=-raw['B'])
        assert abs(far['D']).max()==0
        base={key:CubicSpline(t,far[key]) for key in ('O','E')}
        rec=lp(t,base,peak[tag])
        rec.update(verify_knots(folder,tag,peak[tag],base))
        v,rows=replays(t,raw,h,tag,folder)
        rec['four_history_residual']=v
        report[tag]=rec
        records+=rows
        print(tag,rec,flush=True)
    with (folder/'replay.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    (folder/'control_checks.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return report
if __name__=='__main__':check(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 1024)
