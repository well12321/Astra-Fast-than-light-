"""Rational certificates for the radial arm; uses only Python 3.11+.
All intermediate optical coefficients include sqrt(6).  A logarithm is enclosed
by a positive rational series and a proven tail, not by a float comparison.
No array generated in the numerical route is read here.
"""
import sys
from pathlib import Path
from math import comb, factorial as fac, sqrt
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
import json, csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poly_exact import (moment, beta_poly, convolve, derivative, lin, affine, value)

A=1
B=4
L=B-A
SQ6=sqrt(6)
def require(test,explanation):
    if not test: raise ArithmeticError(explanation)

def radial_D(fields):
    # D[f(v)/r^p] with v=t-r, at fixed spacetime point.
    out=defaultdict(list)
    for p,f in fields.items():
        out[p+1].append((2*p,derivative(f,1)))
        out[p+2].append((p*(p+1),f))
    return {p:lin(*terms) for p,terms in out.items()}

@lru_cache(None)
def slices():
    V=convolve(128,beta_poly(128,32,32,4**32))
    I=convolve(128,beta_poly(128,39,31,Q(4**32,210)))
    pieces=[]
    for v,i in zip(V,I):
        # Primitive of the metric before applying 3 D^2. This is an
        # alternative to the expanded propagation kernels used in arm.py.
        primitive={1:lin((42,derivative(i,1)),(105,i),(-1,v)),
                   2:lin((-14,derivative(i,1))),3:lin((-14,i))}
        terms=radial_D(radial_D(primitive))
        require(set(terms)==set(range(3,8)),'radial expansion')
        pieces.append({p:lin((3,q)) for p,q in terms.items()})
    return pieces

def piece(v):
    if v<=2 or v>=132:return None
    return 0 if v<4 else 1 if v<130 else 2

def log_terms(x):
    """Prime factorization of a small positive rational integration endpoint."""
    facs=defaultdict(int)
    for n,sgn in ((x.numerator,1),(x.denominator,-1)):
        d=2
        while n>1:
            while n%d==0:
                facs[d]+=sgn
                n//=d
            d+=1
    return facs

def combine(*terms):
    q=Q()
    logs=defaultdict(Q)
    for mul,(num,coeff) in terms:
        q+=num*mul
        for p,value in coeff.items():logs[p]+=mul*value
    return q,{p:c for p,c in logs.items() if c}

@lru_cache(None)
def integrate(m,h):
    # Exact integral of sqrt(6)*X, at retarded argument v=m*r+h, from A to B.
    # For ingoing light m=-2; for a simultaneous slice m=-1; outgoing m=0.
    cuts={Q(A),Q(B)}
    if m:
        for t in (2,4,130,132):
            r=Q(t-h,m)
            if A<r<B: cuts.add(r)
    c=sorted(cuts)
    ans=Q()
    logs=defaultdict(Q)
    for lo,hi in zip(c,c[1:]):
        j=piece(m*(lo+hi)/2+h)
        if j is None:continue
        w=defaultdict(Q)
        for p,f in slices()[j].items():
            poly=affine(f,m,h-3) if m else (value(f,h-3),)
            for k,y in enumerate(poly): w[k-p]+=y
        for k,y in w.items():
            if k==-1:
                for prime,n in log_terms(hi/lo).items():logs[prime]+=n*y
            elif y: ans+=y*(hi**(k+1)-lo**(k+1))/(k+1)
    logs={p:c for p,c in logs.items() if c}
    if m in (0,-2):require(not logs,'free leg admits rational primitive')
    return ans,logs

@lru_cache(None)
def vals(u):
    out=integrate(0,u)
    ret=integrate(-2,u+2*B)
    e=combine((1,out),(1,ret))
    def dist(t):return integrate(-1,t+A)
    b0,b1,b2=dist(u),dist(u+L),dist(u+2*L)
    return {
        'free_O':out,'free_E':e,'B':b0,
        'near_O':combine((1,out),(-1,b0)),
        'near_E':combine((1,e),(-1,b0),(-1,b2)),
        'far_O':combine((1,out),(-1,b1)),
        'far_E':combine((1,e),(-2,b1)),
        'shape':combine((1,ret),(1,integrate(0,u+L)),(-1,b1),(-1,b2))}

@lru_cache(None)
def log_bound(p,n=256):
    t=Q(p-1,p+1)
    low=sum(2*t**(2*k+1)/(2*k+1) for k in range(n))
    return low,low+2*t**(2*n+1)/((2*n+1)*(1-t*t))

def enclose(x):
    lo=hi=x[0]
    for p,c in x[1].items():
        a,b=log_bound(p)
        lo+=c*(a if c>0 else b)
        hi+=c*(b if c>0 else a)
    require(hi>=lo,'log bounds')
    return lo,hi

def as_record(x):
    lo,hi=enclose(x)
    s=1 if lo>0 else -1 if hi<0 else 0
    require(s!=0 or lo==hi==0,'unresolved sign')
    if s:require(hi-lo<abs(lo)/10**36,'increase log precision')
    return dict(sign=s,coefficient=float((lo+hi)/2)/SQ6,
                width_sqrt6=float(hi-lo))

def analytic_moments(a=1,b=4):
    # Scaled by sqrt(6).  M_j contains the jth spatial moment of the time
    # integral, and T_j the same for its first time moment.
    d=b-a
    v=128*4**32*moment(0)*Q(fac(32)**2,fac(65))
    i=128*4**32*moment(0)*Q(fac(39)*fac(31),210*fac(71))
    w=105*i-v
    ti=3+Q(128*40,72)
    tw=(105*i*ti-42*i-67*v)/w
    require(i>0>w and ti>tw,'centroid order')
    def integ(j,p):
        return sum(comb(j,k)*(-a)**(j-k)*(Q(b)**(k-p+1)-Q(a)**(k-p+1))/(k-p+1)
                   for k in range(j+1))
    def weight(j,x,y): return 72*w*integ(j,5)*x-15120*i*integ(j,7)*y
    M=[weight(j,1,1) for j in range(3)]
    T=[weight(j,tw-a,ti-a) for j in range(3)]
    mean=M[0]
    g1=1-M[1]/(d*mean)
    g2=1-2*M[1]/(d*mean)+M[2]/(d*d*mean)
    J=M[2]-d*M[1]
    m3=6*((1-g2)*d*d*T[0]-2*d*T[1]+T[2])
    require(0<g2<g1<1 and J>0 and m3<0,'moment signs')
    for g in (Q(0),Q(1),Q(1,2),g1,g2):
        m1=(1-g)*d*mean-M[1]
        m2=2*((1-g)*d*d*mean-2*d*M[1]+M[2])
        require(m2/2-d*m1==J,'joint identity')
    def phys(x):return float(x)/SQ6
    def peak(duration):
        return J/(Q(duration**3,24)+Q(d*duration**2,2))
    return {'a':a,'b':b,'A_int':phys(mean),'J':phys(J),
            'J_times_sqrt6_exact':str(J),'A_int_times_sqrt6_exact':str(mean),
            'gamma_O':float(g1),'gamma_E':float(g2),
            'E_M3_at_gamma_E':phys(m3),'t_w':float(tw),'t_I':float(ti),
            'free_E_area':phys(2*mean),
            'free_E_mean_train':phys(2*mean/128),
            'peak_bound_single_W':130+3*d,'peak_bound_single':phys(peak(130+3*d)),
            'peak_bound_train_W':378+3*d,'peak_bound_train':phys(2*peak(378+3*d)),
            'integral_bound_single':phys(8*J/(3*(130+2*d)**2)),
            'integral_bound_train':phys(16*J/(3*(378+2*d)**2))}

def calculate(folder):
    moments=analytic_moments(A,B)
    print('Moments:',moments)
    rows=[]
    for u in [40,50,55,61,64,67,70,78,87,92]:
        out={'u':u}
        for name,pair in vals(u).items():
            out[name]=as_record(pair)['coefficient']
        rows.append(out)
    print('Sample u = 67:',rows[5])
    for name in ('near_E','far_E','near_O','far_O'):
        require(min(row[name] for row in rows)<0<max(row[name] for row in rows),'sample sign reversal')
    # Sum over a phase class modulo L.  Distinct integer phase classes add
    # no contributions outside the support. Any compact common displacement
    # cancels by both first and second finite differences.
    sums={}
    for tag in ('O','E'):
        bands=[]
        for phase in range(L):
            times=range(phase-3*L,132+2*L+1,L)
            bands.append(combine(*[(1,vals(t)['far_'+tag]) for t in times]))
            near=combine(*[(1,vals(t)['near_'+tag]) for t in times])
            require(near==bands[-1],'telescoping')
        for series in ('single','train'):
            for phase in range(L):
                ans=bands[phase] if series=='single' else combine(
                    *[(Q(1,16),bands[(phase-8*j)%L]) for j in range(32)])
                r=as_record(ans)
                r['scaled_rational']=str(ans[0])
                r['scaled_log_coefficients']={str(k):str(v) for k,v in ans[1].items()}
                sums[f'{tag}_{series}_{phase}']=r
                print('lattice',tag,series,phase,r['coefficient'],r['sign'])
            signs=[sums[f'{tag}_{series}_{phase}']['sign'] for phase in range(L)]
            require(min(signs)<0<max(signs),'both signs on phase classes')
    with (folder/'witness.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for file,r in [('lattice.json',sums),('moments.json',moments)]:
        (folder/file).write_text(json.dumps(r,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return moments

if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('check_exact')
    root.mkdir(parents=True,exist_ok=True)
    calculate(root)
