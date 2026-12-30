"""Independent frequency-domain checks of the central cycle and lattice sums.
Uses analytic Fourier transforms and exponential integrals, not time splines.
The displayed tail estimate bounds omitted harmonics, not arithmetic roundoff.
"""
from pathlib import Path
import sys,math,csv,json
from math import comb,factorial as fac
from mpmath import mp
mp.dps=80
I=mp.j
L=3
K0=mp.mpf(3840)/7429

def beta_endpoint(p,q,k):
    left=fac(k)*comb(q,k-p)*(-1)**(k-p) if p<=k<=p+q else 0
    right=fac(k)*comb(p,k-q)*(-1)**q if q<=k<=p+q else 0
    return left,right

def spectrum(p,q,w,absolute=False):
    # Integration by parts terminates for the polynomial window.
    z=128*w
    phase=mp.exp(-I*z)
    pieces=[]
    for k in range(min(p,q),p+q+1):
        a,b=beta_endpoint(p,q,k)
        if absolute:pieces.append((abs(a)+abs(b))/z**(k+1))
        else:pieces.append((a-phase*b)/(I*z)**(k+1))
    base=128*4**32*mp.fsum(pieces)*K0
    if absolute:return base
    return base*mp.exp(-3*I*w)*mp.hyp0f1(mp.mpf(25)/2,-w*w/4)

def radial_coefficients(w,absolute=False):
    V=spectrum(32,32,w,absolute)
    J=spectrum(39,31,w,absolute)/210
    k=w if absolute else I*w
    f=1 if absolute else -1
    # The triangle-inequality version keeps all terms positive.
    W=(6*k*k+42*k+105)*J+f*V
    return [z/mp.sqrt(6) for z in (24*k*k*W+f*144*k**4*J,72*k*W+f*1440*k**3*J,
                    72*W+f*6480*k*k*J,f*15120*k*J,f*15120*J)]

def radial_integrals(w):
    # Integral from 1 to 4 of r^-p exp(-i*w*(r-1)) dr.
    if w==0:return [(1-mp.mpf(4)**(1-p))/(p-1) for p in range(3,8)]
    s=I*w
    J=mp.exp(s)*(mp.e1(s)-mp.e1(4*s))
    a=[]
    for p in range(2,8):
        J=(1-mp.exp(-3*s)*mp.mpf(4)**(1-p)-s*J)/(p-1)
        if p>=3:a.append(J)
    return a

def response(w):
    z=radial_coefficients(w)
    F=lambda v:mp.fsum(a*b for a,b in zip(z,radial_integrals(v)))
    out=F(0)
    echo=out+mp.exp(I*2*w*L)*F(2*w)
    b=F(w)
    e=mp.exp(I*w*L)
    filt=mp.exp(-I*w)*mp.sin(w)/w
    return {'free_O':out,'free_E':echo,
            'near_O':out-b,'near_E':echo-(1+e*e)*b,
            'far_O':out-e*b,'far_E':echo-2*e*b,
            'causal_O':out-filt*b,'causal_E':echo-filt*(1+e*e)*b}

def tail(period,N,divisor):
    # Pointwise bound for the absolute time response of all |k|>N.
    # The slowest term is omega^4 times the order-32 falloff of I.
    w=2*mp.pi*N/period
    C=mp.fsum(a*b for a,b in zip(radial_coefficients(w,True),radial_integrals(0)))
    return 2*4*C*N/(27*divisor)

def check(root,N=24):
    mean=json.loads((root/'moments.json').read_text(encoding='utf8'))['free_E_mean_train']
    z=[response(2*mp.pi*k/8) for k in range(1,N+1)]
    rem=tail(8,N,128)
    records={}
    with (root/'spectrum.csv').open('w',encoding='utf8',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(('kind','harmonic','real','imaginary'))
        for key in z[0]:
            values=[row[key]/128 for row in z]
            for k,v in enumerate(values,1):
                wr.writerow((key,k,mp.nstr(v.real,24),mp.nstr(v.imag,24)))
            a=2*abs(values[0])
            r=2*mp.fsum(abs(v) for v in values[1:])+rem
            records[key]={'mean':mean/(2 if key.endswith('O') else 1) if key.startswith('free') else 0.,
                          'fundamental_amplitude':float(a),'upper_other_modes':float(r),
                          'ripple_at_least':float(a-r),'ripple_at_most':float(a+r)}
            print(key,mp.nstr(a,16),'higher modes <=',mp.nstr(r,5))
            if not a>r:raise ArithmeticError('inconclusive fundamental')
    # Poisson summation reproduces the tiny sign witnesses without addition
    # of nearly equal positive and negative O(1) samples.
    zs=[response(2*mp.pi*k/L) for k in range(1,N+1)]
    ref=json.loads((root/'lattice.json').read_text(encoding='utf8'))
    err=0.
    rem2=2*tail(L,N,L)
    for kind in ('O','E'):
        for series in ('single','train'):
            for phase in range(3):
                harmonics=[]
                for k,d in enumerate(zs,1):
                    w=2*mp.pi*k/L
                    gain=1 if series=='single' else mp.fsum(mp.exp(-I*8*j*w) for j in range(32))/16
                    harmonics.append(mp.re(gain*d['far_'+kind]*mp.exp(I*w*phase)))
                val=2*mp.fsum(harmonics)/L
                target=ref[f'{kind}_{series}_{phase}']['coefficient']
                if val*target<=0 or abs(val)<=rem2:raise ArithmeticError('phase sign mismatch')
                err=max(err,float(abs(val/target-1)))
    print('Central response harmonic tail',mp.nstr(rem,8),
          'lattice tail',mp.nstr(rem2,8),'max relative lattice discrepancy',err)
    if err>1.e-12:raise ArithmeticError('Poisson discrepancy')
    data=dict(terms=N,decimal_precision=mp.dps,central_tail=float(rem),
              lattice_tail=float(rem2),lattice_relative_error=err,
              series=records)
    (root/'spectral_checks.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return data

if __name__=='__main__':
    check(Path(sys.argv[1]))
