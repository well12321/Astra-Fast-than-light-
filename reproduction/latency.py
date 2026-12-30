"""Unit-gain causal delay in the near-only protocol, passive far end.
Classify all delays d>=0 at two fixed emission times. Exact signed enclosure
on every unit interval, including the semi-infinite constant terminal part.
"""
from pathlib import Path
import sys,json
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify import vals,enclose,combine,require
from peak import Xi,SQRT_LOW,SQRT_HIGH

D=10**23
PREC=10**9
NANO=Q(10**10,299792458)
@lru_cache(None)
def point(u,kind,delay):
    v=[(1,vals(u)['free_'+kind]),(-1,vals(u-delay)['B'])]
    if kind=='E':v.append((-1,vals(u+6-delay)['B']))
    lo,hi=enclose(combine(*v))
    m=(lo+hi)*D//2
    require((m-1)<=lo*D and hi*D<=(m+1),'delay samples')
    return m

def box16(x,arr,err):
    lo=hi=Q()
    for j,t in enumerate(range(-7,9)):
        a=Q(1)
        for k in range(-7,9):
            if k!=t:a*=Q(x-k,t-k)
        lo+=a*arr[j]-abs(a)
        hi+=a*arr[j]+abs(a)
    return lo/D-err,hi/D+err

def bracket(u,kind,k):
    # x is the fraction of the unit interval [k,k+1].
    raw=[point(u,kind,j+k) for j in range(-7,9)]
    err=(1 if kind=='O' else 2)*Xi(16)*Q(comb(16,8),4**16)
    rising=raw[8]>raw[7]
    def sign(i):
        lo,hi=box16(Q(i,PREC),raw,err)
        if not rising:lo,hi=-hi,-lo
        return 1 if lo>0 else -1 if hi<0 else 0
    l,r=0,PREC
    require(sign(l)<0 and sign(r)>0,'root endpoints')
    while r-l>1:
        mid=(l+r)//2
        side=sign(mid)
        if side==0:
            l,r=mid-1,mid+1
            break
        if side>0:r=mid
        else:l=mid
    require(sign(l)<0 and sign(r)>0,'root not resolved')
    lo=Q(k*PREC+l,PREC)
    hi=Q(k*PREC+r,PREC)
    scale=10**6
    return dict(lower=str(lo),upper=str(hi),increasing=rising,
        ns_lower_millionths=(lo*NANO*scale)//1,
        ns_upper_millionths=-((-hi*NANO*scale)//1))

def examine(u,kind):
    n=1 if kind=='O' else 2
    m=n*Xi(2)
    cutoff=u-2 if n==1 else u+4
    vals0=[point(u,kind,k) for k in range(cutoff+1)]
    require(vals0[-1]==point(u,kind,cutoff+100),'terminal plateau')
    roots=[]
    margin=Q(10**6)
    for j,(a,b) in enumerate(zip(vals0,vals0[1:])):
        require(min(abs(a),abs(b))>1,'unit signs')
        if a*b<0:
            # max |g'(t) - mean(g')| <= max |g''|/2 on a unit interval.
            require(Q(abs(b-a)-2,D)>m/2,'strict monotonicity')
            roots.append(bracket(u,kind,j))
        else:
            gap=Q(min(abs(a),abs(b))-1,D)-m/8
            require(gap>0,'uncertain same-sign interval')
            margin=min(margin,gap)
    return dict(initial_sign=1 if vals0[0]>0 else -1,constant_from=cutoff,
                d0=float(Q(vals0[0],D)/SQRT_HIGH),d1=float(Q(vals0[1],D)/SQRT_HIGH),
                same_sign_margin_at_least=float(margin/SQRT_HIGH),
                roots=roots)

def check(folder):
    cases={f'{u}_{k}':examine(u,k) for u in (50,67) for k in ['O','E']}
    require([len(v['roots']) for v in cases.values()]==[0,1,1,2],'latency root counts')
    d1=Xi(1)/SQRT_LOW
    require(d1<Q(3874,10000),'Lipschitz bound')
    result=dict(cases=cases,B_lipschitz=float(d1),time_unit_ns=float(NANO),
        interpolation_error_scaled_max=float(2*Xi(16)*Q(comb(16,8),4**16)))
    (folder/'latency.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    print('All pure-delay roots at u=50,67:',[v['roots'] for v in cases.values()],flush=True)
    return result
if __name__=='__main__':check(Path(sys.argv[1]))
