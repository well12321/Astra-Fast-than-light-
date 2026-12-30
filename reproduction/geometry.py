"""Cross-check the new timing protocols using the metric and the Fermi lapse.
This file deliberately imports no other local module. A direct quadrature
of the two source profiles replaces the rational slice polynomials.
"""
from __future__ import annotations
from pathlib import Path
import csv,math,os,sys,json
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from math import comb,perm,sqrt
@lru_cache(None)
def rule(n):
    return roots_legendre(n)

def grid(n):
    t,w=rule(n)
    return (t+1.)/2,w/2

def profile(t,p,q,dmax):
    # Return derivatives with respect to the retarded argument.
    if np.any((t<4)|(t>130)):raise ValueError('Interior quadrature scope')
    v,w=rule(52)
    x=(t[...,None]+v-3)/128.
    weight=w*(1.-v*v)**11/(11.*4096./45045.)
    result=[]
    # Recurrence from x(1-x) f'=(p-(p+q)x) f, in the interior only.
    f=(4*x*(1-x))**32
    if p==39:f=f*x**7/(210.*(1.-x))
    elif (p,q)!=(32,32):raise ValueError('unexpected profile')
    prev=np.zeros_like(x)
    b=x*(1.-x)
    for d in range(dmax+1):
        result.append(np.sum(weight*f,axis=-1)/128.**d)
        v1=(p-d-(p+q-2*d)*x)*f+d*(d-1-p-q)*prev
        prev,f=f,v1/b
    return result

def metric_primitive(t,r,nmax):
    # t is background time minus a. r=1+y. Profile time is t-y.
    v=t-r+1.
    F=profile(v,32,32,nmax)
    I=profile(v,39,31,nmax+1)
    jets={1:[42*I[j+1]+105*I[j]-F[j] for j in range(nmax+1)],
          2:[-14*I[j+1] for j in range(nmax+1)],
          3:[-14*I[j] for j in range(nmax+1)]}
    def V(i,j):
        return (-1.)**j*sum(comb(j,h)*math.prod(range(p,p+h))*vals[i+j-h]/r**(p+h)
                           for p,vals in jets.items() for h in range(j+1))
    return V

def metric(t,r):
    V=metric_primitive(t,r,4)
    Pzz=V(2,2)
    Ptt=V(4,0)
    return ((6*Pzz-2*Ptt)/sqrt(6), 8*V(3,1)/sqrt(6), (6*Pzz+6*Ptt)/sqrt(6))

def clock(t,r):
    V=metric_primitive(np.asarray(t),np.asarray(r),3)
    # Events on freely falling clocks at fixed proper time.
    return (3*V(1,2)-V(3,0))/sqrt(6), (3*V(0,3)-9*V(2,1))/sqrt(6)

def free_leg(u,left,right,n):
    x,w=grid(n)
    L=abs(right-left)
    sign=1. if right>left else -1.
    h00,h0r,hrr=metric(u+L*x,left+(right-left)*x)
    a,b=clock(u,left)
    d,e=clock(u+L,right)
    return L/2*float(w@(h00+2*sign*h0r+hrr))+sign*(e-b)-(d-a)

def instantaneous_length(t,n):
    z,w=grid(n)
    # In harmonic coordinates the proper segment includes the spatial
    # metric term. The tilt of a simultaneity slice enters only at order two.
    delta=clock(t,4.)[1]-clock(t,1.)[1]
    return delta+1.5*float(w@metric(t,1.+3*z)[2])

def curvature(t,r,primitive=False):
    k=1 if primitive else 2
    V=metric_primitive(t,r,k+4)
    # Differentiate h0r, h00 and hrr directly in the linear Riemann tensor.
    h0r_tr=8*V(k+2,2)
    h00_rr=6*V(k,4)-2*V(k+2,2)
    hrr_tt=6*V(k+2,2)+6*V(k+4,0)
    return (h0r_tr-(h00_rr+hrr_tt)/2)/sqrt(6)

def fermi(u,n):
    # x measures proper length from emitter, y parametrizes the curvature integral.
    # g00=-(1+n)^2.  n_xx=K, n(t,0)=0, n_x(t,0)=proper acceleration at A.
    s,w=grid(n)
    L=3.
    x=L*s[:,None]
    y=x*s[None,:]
    def lapse(t):
        base=x[:,0]**2*((curvature(t,y+1.)*(1.-s[None,:]))@w)
        full=L*(curvature(t,1.+L*s[None,:])@w)
        return np.stack([base-x[:,0]*full,base],axis=0)
    fwd=-L*(lapse(u+x)@w)
    rev=-L*(lapse(u+2*L-x)@w)
    J=curvature(u+L,1.+L*s,primitive=True)
    shift=L*L*np.array([float(w@(-s*J)),float(w@((1.-s)*J))])
    return fwd+shift,fwd+rev

def trial(u,n):
    O=free_leg(u,1.,4.,n)
    E=O+free_leg(u+3.,4.,1.,n)
    B,B1,B2=[instantaneous_length(u+j*3.,n) for j in range(3)]
    raw=dict(free_O=O,free_E=E,B=B,near_O=O-B,near_E=E-B-B2,far_O=O-B1,far_E=E-2*B1)
    a,b=fermi(u,n)
    fixed=dict(near_O=a[0],far_O=a[1],near_E=b[0],far_E=b[1])
    return raw,fixed

def execute(folder):
    times=[40,50,55,61,64,67,70,78,87,92]
    answers={n:[trial(u,n) for u in times] for n in (26,38)}
    with (folder/'witness.csv').open(encoding='utf8',newline='') as f: refs=list(csv.DictReader(f))
    if times!=[int(row['u']) for row in refs]:raise ValueError('timing mismatch')
    summary={}
    for n in answers:
        def difference(mode):
            return float(max(abs(v-float(row[key])) for pair,row in zip(answers[n],refs)
                             for key,v in pair[mode].items()))
        inter=max(abs(a[k]-v) for a,b in answers[n] for k,v in b.items())
        summary[n]={'harmonic_vs_exact':difference(0),'fermi_vs_exact':difference(1),
                    'fermi_vs_harmonic':float(inter)}
        print(n,summary[n])
        if not max(summary[n].values())<2e-11:raise ArithmeticError('geometric cross-check failed')
    (folder/'metric_checks.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return summary

if __name__=='__main__':execute(Path(sys.argv[1]))
