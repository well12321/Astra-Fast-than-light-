"""Test the curvature window and its boundary identity on a monomial basis."""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
def run():
    counts=[0,0]
    for l in (Q(1,3),Q(3),Q(17,5)):
        @lru_cache(None)
        def ray(m,n):
            # Two legs of h=t^m y^n. Return outgoing plus incoming.
            return l**(m+n+1)/(m+n+1)+sum(
                (-1)**j*comb(m,j)*(2*l)**(m-j)*l**(n+j+1)/(n+j+1) for j in range(m+1))
        def box(m,n):
            if min(m,n)<0:return Q(0)
            return ((2*l)**(m+2)*l**(n+1)/(n+1)-ray(m+2,n))/((m+1)*(m+2))
        @lru_cache(None)
        def boundary(channel,m,n):
            if min(m,n)<0:return Q(0)
            direct=l**(m+n+1)/(m+n+1)
            if channel==0: # h00
                near=(2*l)**(m+1)/(m+1) if not n else 0
                derivative=n*l**(n-1)*ray(m,1)
                return (ray(m,n)-near-derivative)/2
            if channel==1: # h0z
                signed=(2*l**(m+1)-(2*l)**(m+1))/(m+1)
                return 2*direct-ray(m,n)-l**n*signed
            # hzz
            caps=((2*l)**m+int(m==0))*l**(n+1)/(n+1)
            return (ray(m,n)-caps)/2
        for m in range(13):
            for n in range(13):
                rhs=(-Q(n*(n-1),2)*box(m,n-2),m*n*box(m-1,n-1),-Q(m*(m-1),2)*box(m-2,n))
                lhs=tuple(boundary(k,m,n) for k in range(3))
                if lhs!=rhs:raise ArithmeticError(('kernel',l,m,n,lhs,rhs))
                counts[0]+=3
                # h_ab = partial_a v_b + partial_b v_a, one covector component at a time
                g0=2*m*boundary(0,m-1,n)+n*boundary(1,m,n-1)
                gz=m*boundary(1,m-1,n)+2*n*boundary(2,m,n-1)
                if g0 or gz:raise ArithmeticError('pure gauge')
                counts[1]+=2
    return {'boundary_monomials':counts[0],'pure_gauge_cases':counts[1]}
