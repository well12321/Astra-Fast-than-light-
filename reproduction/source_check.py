"""Exact prescribed-source checks and short counterexamples to over-generalization."""
import sys,json
from fractions import Fraction as Q
from math import perm,comb
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poly_exact import beta_poly,derivative,lin,affine

def bernstein(f,lo,hi):
    g=affine(f,hi-lo,lo)
    n=len(g)-1
    return max(abs(sum(g[k]*Q(comb(j,k),comb(n,k)) for k in range(j+1)))
               for j in range(n+1))
def bound(f,n):
    return max(bernstein(derivative(f,n),j,j+8) for j in range(0,128,8))
def verify(folder):
    # Time variable here is source time less the start instant.
    i=beta_poly(128,39,31,Q(4**32,210))
    v=beta_poly(128,32,32,4**32)
    w=lin((6,derivative(i,2)),(42,derivative(i,1)),(105,i),(-1,v))
    U={k:bound(i,k) for k in range(2,7)}
    W={k:bound(w,k) for k in range(2,5)}
    def b(k,j):
        return perm(20,k)*(W[j+2]+U[j+4])+7*perm(20,k+2)*U[j+2]
    d=(2*b(2,0)+2*b(1,1)+b(0,2))/2**20
    if not 0<d<Q(1462,100000000):raise ArithmeticError('sufficient dominant energy condition')
    # Counterexample to an inference from fixed Fermi distance alone.
    # In the Fermi chart of a uniformly accelerating emitter in flat spacetime
    # an ideal reflector a distance l away has a round-trip time 2 log(1+g*l)/g.
    # The linear coefficient is -l^2. In an inertial chart p=q=g*t^2/2.
    # Compare while all sampled ray times lie inside that acceleration interval.
    for u in range(-5,6):
        for l in (Q(1,10),Q(1),Q(3),Q(9)):
            rate=lambda t:Q(t*t,2)
            if 2*rate(u+l)-rate(u)-rate(u+2*l)!=-l*l:raise ArithmeticError('flat test')
    # Signed, constant curvature on a finite interval (no all-time reset).
    # With ideal fixed length the static Fermi time result is
    # E_gamma=(gamma-1/3) K l^3; repeat it with free X=-K*t^2/2.
    for g in [Q(0),Q(1,3),Q(1,2),Q(1)]:
        for u in [Q(0),Q(3,2)]:
            l=Q(3)
            R=lambda t:-l*t*t/2
            free=-((u+2*l)**3-u**3)/6
            echo=free-2*(1-g)*R(u+l)-g*(R(u)+R(u+2*l))
            if echo!=(g-Q(1,3))*l**3:raise ArithmeticError('curvature test')
    result={'DEC_sufficient_ratio':float(d),'exact':str(d),'max_overlaps':16,
            'bound_W':{k:float(v) for k,v in W.items()},
            'bound_I':{k:float(v) for k,v in U.items()},
            'D_train_single_ratio_limit':1,'flat_acceleration_examples':44,
            'constant_curvature_examples':8}
    (folder/'source_checks.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n',encoding='utf8')
    print('Total prescribed matter: DEC sufficient ratio <=',float(d))
    return result
if __name__=='__main__':verify(Path(sys.argv[1]))
