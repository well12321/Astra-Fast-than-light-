"""Laplace-domain delay bounds for a passive rod. Standard library only.
All interval endpoints are integers scaled by D. Display floats are not used
in deciding the inequalities. No observation cutoff and no assumed reset.
"""
import sys,json
from pathlib import Path
from fractions import Fraction as Q
from math import factorial as fac,comb,isqrt
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poly_exact import moment
from certify import require
D=10**36
ONE=(D,D)
ZERO=(0,0)
L=3
NU0=Q(5000,299792458)
NUINF=Q(6500,299792458)
TAU=L/NU0
N=1024

def box(q):
    x=q*D
    return (x//1,-((-x)//1))

def root(q):
    a=isqrt((q*D*D)//1)
    return a,a+1

def add(*a):return tuple(sum(v) for v in zip(*a))

def sub(a,b):return (a[0]-b[1],a[1]-b[0])

def times(a,b):
    require(a[0]>=0 and b[0]>=0,'unsigned products')
    return (a[0]*b[0]//D,-((-a[1]*b[1])//D))

def divide(a,b):
    require(a[0]>=0 and b[0]>0,'positive divisor')
    return (a[0]*D//b[1],-((-a[1]*D)//b[0]))

def expminus(x):
    # 1-t <= exp(-t) <= 1/(1+t), t=x/2^42. Square outwards.
    n=42
    lo,hi=x
    require(0<=lo<=hi<(D<<n),'range')
    lo1=D+((-hi)//(1<<n))
    hi1=-((-(D*D<<n))//((D<<n)+lo))
    require(0<=lo1<=hi1<=D,'small exponential')
    b=lo1,hi1
    for i in range(n):b=times(b,b)
    return b

def expplus(x):return divide(ONE,expminus(x))

@lru_cache(None)
def beta_moment(p,q,order):
    # Moment of eta=3+128*t-v where 0<=t<=1, -1<=v<=1.
    beta=lambda i:Q(fac(p+i)*fac(q),fac(p+q+i+1))
    raw=lambda k:sum(comb(k,i)*3**(k-i)*128**i*beta(i) for i in range(k+1))
    return 128*4**32*sum(comb(order,j)*raw(order-j)*(-1)**j*moment(j)
                           for j in range(order+1))/(210 if p==39 else 1)

def transformed(z,p,q):
    # Alternating Taylor bounds valid on positive eta by the signed remainder.
    poly=sum((-z)**k*beta_moment(p,q,k)/fac(k) for k in range(5))
    lower=poly-z**5*beta_moment(p,q,5)/fac(5)
    require(0<lower<=poly,'positive profile transform')
    return box(lower)[0],box(poly)[1]

def negative_coefficients(z):
    V=transformed(z,32,32)
    I=transformed(z,39,31)
    W=sub(V,times(box(6*z*z+42*z+105),I))
    require(W[0]>0,'negative w transform')
    def pair(a,b):return add(times(box(a),W),times(box(b),I))
    return [pair(24*z*z,144*z**4),pair(72*z,1440*z**3),
            pair(72,6480*z*z),pair(0,15120*z),pair(0,15120)]

@lru_cache(None)
def partition(n):
    # Concentrate panels at the inner end. Integrate every r^{-j} exactly.
    y=[Q(L*i*i,n*n) for i in range(n+1)]
    return y,[[box(((1+a)**(1-j)-(1+b)**(1-j))/(j-1))
               for j in range(3,8)] for a,b in zip(y,y[1:])]

def positive(A):return max(0,A[0]),A[1]

def response(z,elastic,n=N,loads=(0,0)):
    # Return intervals for -exp(-4*z)*Laplace[Y](z), Y=O,E.
    # From the retarded source, exp(z*y)*Xhat(z,y) is a radial power sum.
    m=NU0*NU0 if elastic else (NU0**2+NUINF**2*TAU*z)/(1+TAU*z)
    require(0<m<1,'subluminal modulus')
    lam=root(z*z/m)
    den=sub(ONE,expminus(times(lam,box(2*L))))
    M0,M1=loads
    coth=divide(add(ONE,expminus(times(lam,box(2*L)))),den)
    # Robin normalization relative to sinh(lambda*L).
    W=add(ONE,times(times(lam,lam),box(M0*M1)),times(times(box(M0+M1),lam),coth))
    def S(x,mass):
        # (sinh(lambda*x)+mass*lambda*cosh(lambda*x))/(W*sinh(lambda*L)).
        f=expminus(times(lam,box(L-x)))
        r=expminus(times(lam,box(2*x)))
        g=add(sub(ONE,r),times(times(box(mass),lam),add(ONE,r)))
        return divide(times(f,g),times(den,W))
    def endpoints(x):
        return (S(L-x,M1),S(x,M0),expminus(box(z*x)),expplus(box(z*(L-x))),
                expplus(box(z*(2*L-x))),expplus(box(2*z*(L-x))))
    terms=negative_coefficients(z)
    osum=esum=ZERO
    y,rint=partition(n)
    a=endpoints(y[0])
    for right,J in zip(y[1:],rint):
        b=endpoints(right)
        bounds=[(min(u[0],v[0]),max(u[1],v[1])) for u,v in zip(a,b)]
        # Every single factor is monotone on a panel.
        R,Sy,g,h,j,k=bounds
        F=times(Sy,h)
        O=sub(ONE,add(times(R,g),F))
        # With nonzero loading, O need not be nonnegative. Require the
        # raw interval to certify this sign at the selected frequencies.
        if not M0:O=positive(O)
        else:require(O[0]>=0,'loaded one-way kernel is not certified')
        E=positive(sub(add(ONE,k),add(times(R,add(g,j)),F,F)))
        # E is nonnegative for either boundary condition.
        require(O[1]>=O[0] and E[1]>=E[0],'kernel clipping')
        A=add(*(times(v,w) for v,w in zip(J,terms)))
        osum=add(osum,times(A,O))
        esum=add(esum,times(A,E))
        a=b
    factor=divide(expminus(box(4*z)),root(Q(6)))
    return times(osum,factor),times(esum,factor)

def verify(folder,n=N):
    result=dict(c_s0='5000 m/s',c_s_inf_damped='6500 m/s',tau='3/nu_0',
                interval_scale=str(D),panels=n,u_first=-4)
    for elastic,factor,ref,loads in [(True,44,(260,530),(0,0)),(False,52,(320,650),(0,0)),
        (True,2,(32,65),(3,3)),(False,Q(5,2),(38,77),(3,3))]:
        name='elastic' if elastic else 'standard_linear_solid'
        if loads!=(0,0):name+='_loaded'
        z=Q(factor,L)*NU0
        r=response(z,elastic,n,loads)
        t=response(2*z,elastic,n,loads)
        values=dict(z=str(z),z_over_nu0_times_length=float(factor),end_mass_lengths=list(loads))
        for what,a,b,claim in zip(['O','E'],r,t,ref):
            delta=sub(b,a)
            require(delta[0]>0 and a[0]>0,'Laplace signs')
            v=times(box(2*z),delta)
            require(v[0]*100000>D*claim,'passive peak lower bound')
            values[what]=dict(negative_transform_at_z=list(map(str,a)),
                 negative_transform_at_2z=list(map(str,b)),
                 delay_lower_integer=str(v[0]),delay_lower_decimal=v[0]/D,
                 paper_bound_per_hundred_thousand=claim)
        print('Passive lower bounds',name,*[values[what]['delay_lower_decimal'] for what in ('O','E')])
        result[name]=values
    (folder/'laplace_bounds.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return result
if __name__=='__main__':verify(Path(sys.argv[1]))
