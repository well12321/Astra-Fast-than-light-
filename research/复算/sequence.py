"""独立测量定义、时间序列和国际单位算例。无外部文件、无网络。"""
from math import sqrt
import numpy as np
from source_model import (require,quadrature,ALPHA,LAM,Q,wave,C)
def sequence(e,reset):
    rows=[]
    # 单独对每个间隔上的函数进行积分。所有时刻从同一条轴上命令算起。
    u,w=quadrature(56)
    for k,item in enumerate([e,reset]):
        g=wave(u,1+k)/4**k
        h=wave(u,2+k)/4**k
        power=2/15*g**2+8/45*float(LAM)**2*h**2
        diff=16/15*float(LAM)*g*g
        for number in [1,2,4,8,16,32,64]:
            j=np.arange(number)
            end=8*j[-1]+10.
            for constant_energy in [0,1]:
                weights=np.ones(number)/(number if constant_energy else 1.)
                for name,signs in [('same',np.ones(number)),('alternating',(-1.)**j),
                                   ('two_blocks',np.where(2*j<number,1.,-1.))]:
                    t=u[None,:]+8*j[:,None]
                    weighted=weights*signs
                    energy=float(weights.sum()*(power@w))
                    span=float(weighted @ ((end-t)@(diff*w)))
                    diff_sum=float(weighted.sum()*(diff@w))
                    rate=float(weighted.sum())
                    pred=weighted@(end-5-8*j)
                    require(abs(energy/item['energy']-sum(weights))<5.e-11,'sequence energy')
                    require(abs(diff_sum/item['contrast']-rate)<5.e-11,'sequence D')
                    require(abs(span/item['contrast']-pred)<1.e-9,'sequence intercept')
                    if name=='alternating' and number%2==0:
                        require(abs(rate)<1.e-14 and abs(pred-4*sum(weights))<1.e-11,'AB timing')
                    if name=='two_blocks' and number%2==0:
                        require(abs(rate)<1.e-14 and abs(pred-2*number*sum(weights))<1.e-11,'two-block timing')
                    rows.append(dict(case='AB'[k],pulses=number,signs=name,
                        fixed_total=constant_energy,read_at=end,energy_coeff=energy,
                        memory_factor=weights.sum(),first_late_factor=(1-k)*(np.sqrt(weights)@signs),
                        held_and_rate_factor=rate,free_offset_factor=float(pred),
                        held_coeff=diff_sum,free_offset_coeff=span))
    return rows

def signs_balance():
    # 固定各次等能且正负恰好平衡。交换两个错位的符号能增大时间一阶矩。
    from itertools import combinations
    rows=[]
    for n in range(2,17,2):
        t=np.arange(n,dtype=float)*8.+5.
        ages=t[-1]+5-t
        tot=ages.sum()
        scores=[(2*sum(ages[i]for i in group)-tot)/n for group in combinations(range(n),n//2)]
        require(max(scores)==2*n and min(scores)==-2*n,'sign optimizer')
        rows.append(dict(pulses=n,balanced_cases=len(scores),min_score=min(scores),max_score=max(scores),
                 theory=2*n,alternating=4))
    return rows

def si(e,res):
    G,c,M,R=6.67430e-11,299792458.,1.e6,10.
    lightyear=c*365.25*86400
    au=149597870700.
    mu=G*M/(R*c*c)
    eps=float(ALPHA)*mu
    a,b=au/R,4*lightyear/R
    result=dict(G=G,c=c,M_kg=M,R_m=R,unit_seconds=R/c,au_m=au,lightyear_m=lightyear,
        mu=mu,epsilon=eps,r_A=a,r_B=b,upper_all_energy_quadrupole_zero_momentum=sqrt(3)/4*mu/b,
        upper_all_energy_general=2*mu/b,upper_all_energy_zero_axial_momentum=mu/b)
    for k,item in enumerate([e,res]):
        X,Y=float(Q(item['X'])),float(Q(item['Y']))
        energy=item['energy']*eps**2*R*c**4/G
        mem0=eps**2*(-X/10+float(LAM)**2*Y*2/45)/b
        D=eps**2*item['contrast']
        late0=res['late_pair_coefficient']*eps*(1-k)
        result['AB'[k]]=dict(radiated_J=energy,efficiency_over_rest=energy/(M*c**2),
            equator_plus_at_4ly=mem0,equator_fraction_at_4ly=mem0/2,
            pole_plus=0.,held_pair_seconds=D*(1/a-1/b)*R/c,
            receiver_far_end_term_seconds=-D/b*R/c,
            free_pair_rate=D*(1/a**2-1/b**2),
            free_pair_at_10_seconds=5*D*(1/a**2-1/b**2)*R/c,
            center_linear_residual_at_4ly_seconds=-late0/b**6*R/c,
            center_linear_residual_at_40m_seconds=-late0/4**6*R/c,
            external_linear_residual_seconds=late0*(1/a**6-1/b**6)*R/c)
        require(abs(energy/(M*c*c)-eps**2*item['energy']/mu)<1.e-40,'SI energy consistency')
    return result
