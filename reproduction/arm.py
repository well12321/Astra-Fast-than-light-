"""Prescribed D source on a single radial arm. Units R and R/c.
Compute the free optical legs and the time-dependent Fermi range at first order.
See the paper for the convention X = -double time integral of the radial curvature.
No reference table is used as input.
"""
from __future__ import annotations
from fractions import Fraction as Q
from functools import lru_cache
from math import sqrt,comb,factorial
from pathlib import Path
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.interpolate import PPoly
from scipy.special import roots_legendre
from poly_exact import beta_poly, convolve, derivative, lin, affine, moment

R=10
M=10**6
LIGHT=299792458
G=6.67430e-11
ALPHA=2.**-20
EPS=ALPHA*G*M/(R*LIGHT**2)
SEC=EPS*R/LIGHT
LENGTH=EPS*R
VEL=EPS*LIGHT
ACC=EPS*LIGHT**2/R
SQ6=sqrt(6)
K0=moment(0)
def beta(p,q):
    return Q(factorial(p-1)*factorial(q-1),factorial(p+q-1))
VI=128*4**32*K0*beta(33,33)
II=128*4**32*K0*beta(40,32)/210
WI=105*II-VI
assert VI>0>WI and II/VI==Q(27417,245080640)

@lru_cache(None)
def zpieces():
    """Coefficients of sqrt(6) X = sum c_p(v)/r^p for p=3,...,7.
    Each polynomial uses x=v-3. Three exact intervals with knots -1,1,127,129.
    """
    V=convolve(128,beta_poly(128,32,32,4**32))
    I=convolve(128,beta_poly(128,39,31,Q(4**32,210)))
    result=[]
    for v,i in zip(V,I):
        w=lin((6,derivative(i,2)),(42,derivative(i,1)),(105,i),(-1,v))
        result.append((
            lin((24,derivative(w,2)),(-144,derivative(i,4))),
            lin((72,derivative(w,1)),(-1440,derivative(i,3))),
            lin((72,w),(-6480,derivative(i,2))),
            lin((-15120,derivative(i,1))),
            lin((-15120,i))))
    return tuple(result)

@lru_cache(None)
def radial_poly():
    # Re-center the power series before converting to doubles. Direct evaluation
    # in powers of v across the full 128-unit source is badly conditioned.
    zz=zpieces()
    edges=np.arange(2,133,2)
    powers=max(len(p) for piece in zz for p in piece)
    c=np.zeros((powers,len(edges)-1,5))
    for j,left in enumerate(edges[:-1]):
        ix=0 if left<4 else (2 if left>=130 else 1)
        for k,p in enumerate(zz[ix]):
            f=affine(p,1,int(left)-3)
            c[-len(f):,j,k]=np.asarray(f[::-1],dtype=float)/SQ6
    return PPoly(c,edges,extrapolate=False)

@lru_cache(None)
def family(order):
    return radial_poly().derivative(order) if order>=0 else radial_poly().antiderivative(-order)

def radial(v,order=0):
    v=np.asarray(v,dtype=float)
    z=family(order)(np.clip(v,2.,132.))
    if order>=0:z[(v<=2.)|(v>=132.)]=0.
    return z

def clock_grid(t,a=1.,L=3.,n=48,dyn=True):
    """In t the constant a has been subtracted. t=u labels emission.
    B(t) is evaluated at the same background time at all points of a slice.
    A scalar t here is a coordinate label in a first-order coefficient.
    """
    if not a>=1 or not L>0: raise ValueError('Exterior, nonzero arm required')
    t=np.asarray(t,dtype=float)
    z,w=roots_legendre(n)
    y=L*(1+z)/2
    weight=w[:,None]*(L/2)/(a+y[:,None])**np.arange(3,8)
    parts=[]
    for start in range(0,len(t),384):
        h=t[start:start+384,None]
        def integrate(v,order=0):
            return np.einsum('ijk,jk->i',radial(v,order),weight)
        # Closed spatial moments for the outward leg, and curvature
        # quadratures for the return leg and the simultaneous range.
        j=np.arange(2,7,dtype=float)
        out=radial(h[:,0])@((a**(-j)-(a+L)**(-j))/j)
        back=integrate(h+2*(L-y))
        b=integrate(h-y)
        row={'out':out,'echo':out+back,'B':b}
        if dyn:
            row['V']=integrate(h-y,1)
            row['A']=integrate(h-y,2)
            # Example of a strictly local causal averaging of the onboard command.
            # In time units R/c the actuator takes the mean of the last 2 units.
            row['smooth']=(integrate(h-y,-1)-integrate(h-y-2,-1))/2
        parts.append(row)
    return {name:np.concatenate([p[name] for p in parts]) for name in parts[0]}

def earlier(f,n):
    # Delay by n samples. The grid has guard regions at both ends.
    v=np.zeros_like(f)
    if n>0:v[n:]=f[:-n]
    elif n<0:v[:n]=f[-n:]
    else:v[:]=f
    return v

def pulse_train(data,step,N=32,spacing=8,weight=1/16):
    delay=int(round(spacing/step))
    assert abs(delay*step-spacing)<1e-12
    return {k:sum(earlier(x,j*delay) for j in range(N))*weight for k,x in data.items()}

def controlled(data,step,L=3.,p=None,q=None):
    """p and q are extra displacements of A and B relative to free fall.
    Both are prescribed as functions of coordinate time minus a.
    """
    if p is None:p=np.zeros_like(data['B'])
    if q is None:q=np.zeros_like(p)
    k=round(L/step)
    if abs(k*step-L)>1e-11:raise ValueError('choose integer L/step')
    ahead=lambda v,j=1:earlier(v,-k*j)
    O=data['out']+ahead(q)-p
    E=data['echo']+2*ahead(q)-p-ahead(p,2)
    return dict(O=O,E=E,D=data['B']+q-p)

def protocols(data,step,L=3.):
    B=data['B']
    r={'free':controlled(data,step,L),
       'near':controlled(data,step,L,B),
       'far':controlled(data,step,L,None,-B),
       'half':controlled(data,step,L,B/2,-B/2)}
    if 'smooth' in data:
        r['causal']=controlled(data,step,L,data['smooth'])
        for name,factor in [('low',.99),('high',1.01)]:
            r[name]=controlled(data,step,L,factor*B)
    return r

def invariant(entry,step,L=3.):
    k=round(L/step)
    ahead=lambda v,j=1:earlier(v,-k*j)
    e,o,d=entry['E'],entry['O'],entry['D']
    return e-o+ahead(o)-ahead(d)-ahead(d,2)
