"""Exact rational polynomial operations. Coefficients in ascending powers.
Only the Python standard library is needed. A unit of time is R/c.
"""
from fractions import Fraction as Q
from math import comb, factorial as fac, lcm, perm
from functools import lru_cache
from itertools import zip_longest

C0=Q(4096,45045)
K=[(2*j,Q((-1)**j*comb(11,j),11)/C0) for j in range(12)]

@lru_cache(None)
def moment(n):
    if n%2: return Q(0)
    return sum(2*c/(j+n+1) for j,c in K)

def trim(v):
    v=list(v)
    while v and not v[-1]: v.pop()
    return tuple(v)

def lin(*pairs):
    return trim(sum(j*a for j,a in zip((x[0] for x in pairs),row))
                for row in zip_longest(*(x[1] for x in pairs), fillvalue=Q(0)))

def value(p,t):
    f=Q(0)
    for c in reversed(p):
        f=f*t+c
    return f

def derivative(p,k):
    return trim(p[n]*perm(n,k) for n in range(k,len(p)))

def beta_poly(T,j,k,coef):
    # coef*(x/T)^j * (1-x/T)^k, for x in [0,T].
    return tuple([Q(0)]*j+[Q(coef)*comb(k,i)*(-1)**i/T**(j+i) for i in range(k+1)])

def integerize(p):
    den=lcm(*(q.denominator for q in p))
    return [q.numerator*(den//q.denominator) for q in p],den

def affine(p,m,h):
    # p(m*x+h), integer coefficients m,h.
    v,d=integerize(p)
    acc=[]
    for c in v[::-1]:
        acc=[c]+[x*m for x in acc]
        if h:
            for j in range(len(acc)-1): acc[j]+=(acc[j+1]//m)*h
    return trim(Q(c,d) for c in acc)

@lru_cache(None)
def edge_integral(n):
    # int_{-x}^1 K(v) (x+v)^n dv, on -1<=x<=1.
    a=[Q(0)]*(n+24)
    for j,c in K:
        for k in range(n+1):
            a[n-k]+=c*comb(n,k)/(j+k+1)
        a[j+n+1]+=c*Q(fac(j)*fac(n),fac(j+n+1))
    return tuple(a)

def edge(p):
    return lin(*[(q,edge_integral(n)) for n,q in enumerate(p) if q])

def convolve(T,p):
    # x = u - 3. K has support [-1,1]. Source support [0,T].
    # Three intervals [-1,1],[1,T-1],[T-1,T+1].
    a=edge(p)
    b=lin(*[(q,tuple(comb(n,k)*moment(n-k) for k in range(n+1)))
            for n,q in enumerate(p) if q])
    c=affine(edge(affine(p,-1,T)),-1,T)
    for left,right,s in [(a,b,1),(b,c,T-1),(c,(),T+1),((),a,-1)]:
        for j in range(9):
            assert value(derivative(left,j),s)==value(derivative(right,j),s)
    return (a,b,c)

def product_int(p,q,lo,hi):
    if not p or not q or hi<=lo: return Q(0)
    v,d=integerize(p)
    w,e=integerize(q)
    c=[0]*(len(v)+len(w)-1)
    for i,u in enumerate(v):
        if u:
            for j,f in enumerate(w): c[i+j]+=u*f
    return sum(Q(f*(hi**k-lo**k),k) for k,f in enumerate(c,1))/(d*e)

def pieces(T,polys):
    knots=(-1,1,T-1,T+1)
    return [(knots[j],knots[j+1],p) for j,p in enumerate(polys)]

def autocorr(T,f,lag):
    # Time integral of f(x) f(x-lag).
    terms=pieces(T,f)
    delayed=[(a+lag,b+lag,affine(p,1,-lag)) for a,b,p in terms]
    return sum(product_int(p,q,max(a,c),min(b,d))
               for a,b,p in terms for c,d,q in delayed if max(a,c)<min(b,d))

def superposed_square(T,f,N,step):
    """Separately integrate the actual superposition, with unit weights."""
    raw=pieces(T,f)
    terms=[(a+j*step,b+j*step,affine(p,1,-j*step)) for j in range(N) for a,b,p in raw]
    ends=sorted(set(t for a,b,_ in terms for t in (a,b)))
    result=Q(0)
    for lo,hi in zip(ends,ends[1:]):
        q=lin(*[(1,p) for a,b,p in terms if a<=lo and hi<=b])
        result+=product_int(q,q,lo,hi)
    return result
