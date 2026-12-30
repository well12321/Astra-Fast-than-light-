"""Passive test rod. Exact checks for a continuum of longitudinal speeds.
Uses the same source polynomials, never a table of timed samples.
No damping, end masses, controller, optical medium or gravitational feedback.
"""
import sys, json
from pathlib import Path
from fractions import Fraction as Q
from math import perm, factorial as fac, sqrt
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify import require, vals, enclose, slices
from peak import bbern, SQRT_LOW, SQRT_HIGH
from poly_exact import affine

def c_bounds():
    # L1 bound by integrating the absolute Bernstein coefficients.
    # sqrt(6) is still included. All endpoints are in eta-3 units.
    totals=[Q() for j in range(8)]
    for i,bands in enumerate([[(-1,1)],[(l,l+21) for l in range(1,127,21)],[(127,129)]]):
        for lo,hi in bands:
            for j,g in slices()[i].items():
                a=affine(g,hi-lo,lo)
                z=sum(abs(sum(b*v for b,v in zip(a,row))) for row in bbern(len(a)-1))
                totals[j]+=Q(hi-lo,len(a))*z
    return totals[3:]

def reduced(k):
    # Apply 3*(d_r^2-d_t^2)^2 to the primitive in the paper, then integrate
    # by parts in eta along r=r0+k*(t0-eta). No endpoint terms survive
    # when the full pulse fits on one unreflected characteristic.
    v=defaultdict(Q)
    for name,j,d,a in [('V',1,0,-1),('I',1,1,42),('I',1,0,105),
                       ('I',2,1,-14),('I',3,0,-14)]:
        for order,powr,mul in ((d+2,j+2,4*j*(j+1)),(d+1,j+3,4*j*(j+1)*(j+2)),
                               (d,j+4,j*(j+1)*(j+2)*(j+3))):
            rising=perm(powr+order-1,order)
            v[name,powr+order]+=3*a*mul*(-k)**order*rising
    return dict(v)

def verify(folder):
    # All 4 coefficients on each side are polynomials of degree at most 3.
    for z in [-2,0,1,3]:
        k=Q(z,5)
        f=72*(1-2*k)**2
        require(reduced(k)=={('V',5):-f,('I',5):105*f,('I',6):-210*k*f,
                             ('I',7):-210*(1-2*k)*f},'rod polynomial identity')
    v=Q(fac(32)**2,fac(65))
    i=Q(fac(39)*fac(31),210*fac(71))
    d=i/v
    require(d==Q(27417,245080640),'pulse area ratio')
    nu=Q(1,256)
    kap=nu/(1-nu)
    ratio=1+130*kap
    require(ratio<2 and 1+2*kap<2 and 210*d*2**5<1,'positive envelope condition')
    # Both finite histories admit the afterglow interval  T<=u<2+L/nu-2L.
    require(383<2+3/nu-6,'late interval')
    L1=c_bounds()
    limit=sum(L1)/SQRT_LOW
    require(limit<338,'primitive L1 control')
    def single_upper(tag):
        return enclose(vals(67)['free_'+tag])[1]/SQRT_HIGH
    early_o=single_upper('O')+2*kap*338
    early_e=single_upper('E')+4*kap*338
    require(early_e<0 and early_o<0,'early rod signs by L1 bound')
    # An area bound after summing at most 32 pulses with weights 1/16.
    # Not needed for the late sign proof, which applies to each separately.
    rec=dict(domain='0 < longitudinal sound speed / c <= 1/256',
             integral_abs_c_over_sqrt6_upper=[float(x/SQRT_LOW) for x in L1],
             integral_abs_sum_upper=float(limit),
             early_O_upper_single_u67=float(early_o),early_E_upper_single_u67=float(early_e),
             polynomial_coefficients_checked=4,degree_at_most=3,
             full_pulse_ratio_upper=float(ratio),late_positive_relative_bound=float(210*d*2**5),
             last_slice_single=135,last_slice_train=383,
             min_end_of_late_window=2+3*256-6,
             area_ratio=str(d),L1_sum_scaled_exact=str(sum(L1)))
    (folder/'rod_bounds.json').write_text(json.dumps(rec,sort_keys=True,indent=2)+'\n',encoding='utf8')
    print('Passive rod: early and late signs certified for 0 < c_s/c <= 1/256',
          float(limit),float(early_o),float(early_e),flush=True)
    return rec
if __name__=='__main__':verify(Path(sys.argv[1]))
