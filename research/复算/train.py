"""可回零的长脉冲 C 及其等间距列。精确证明一阶符号和中段波动。
同时计算回波反例和真正辐射能，后者包括交叉项。
"""
from math import comb,perm,sqrt
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
import sympy as s
from source_model import P,ONE,Z,z,Q,LAM,ALPHA,C,require
def coefficients():
    # 取 x=(t-15)/12，先从 h^(k) 中约去 (1-x²)^8。
    t=ONE-Z**2
    b=ONE
    hs=[t**4]
    for k in range(4):
        b=(t*b.diff()-2*(12-k)*Z*b).mul_ground(Q(1,12))
        hs.append(t**(3-k)*b)
    w,f,g,d,e=hs
    co=[P(0),P(0),72*LAM*e-12*d,480*LAM*d-24*g,1620*LAM*g-18*f,
                     3024*LAM*f,2520*LAM*w]
    return [sum(co[t:])for t in range(1,7)]

def bern(p,d,a,h):
    v=p.compose(Q(a)+Z.mul_ground(h))
    require(v.degree()<=d,'degree')
    return [sum(comb(i,k)*v.nth(k)/comb(d,k)for k in range(i+1))for i in range(d+1)]
def positive():
    a=coefficients()
    rows=[]
    for j in range(16):
        co=[bern(v,8,-1+Q(j,8),Q(1,8)) for v in a]
        vals=[sum(comb(k,i)*co[i][t]/comb(5,i)for i in range(k+1))
              for t in range(9)for k in range(6)]
        require(min(vals)>Q(9,10),'positive C')
        rows.append(dict(x_start=float(-1+Q(j,8)),x_end=float(-1+Q(j+1,8)),
                    size=len(vals),min_exact=str(min(vals)),max_exact=str(max(vals)),
                    minimum=float(min(vals)),maximum=float(max(vals))))
    return rows
def periodic():
    t=((ONE-Z**2)**12).integrate()
    m=(t.eval(1)-t.eval(-1))/2
    a=coefficients()
    rows=[]
    for d in [12,8,6,4,3,2]:
        n=24//d
        poly=[sum((v*(ONE-Z**2)**8).compose(Z+Q(k*d,12)-1)
              for k in range(n)).mul_ground(Q(1,n)) for v in a]
        values=[abs(q/(2520*LAM*m)-1)for p in poly for j in range(4)
             for q in bern(p,24,Q(j*d,48),Q(d,48))]
        if d==3:require(max(values)<Q(9,10**7),'overlaid train')
        rows.append(dict(separation=d,overlap=n,bounds=len(values),relative_bound=float(max(values)),
                    exact_bound=str(max(values))))
    return rows

def stress():
    # 同一阶时间导数相对原 B 的衰减为 6^(-j-1)。
    caps=[q/6**(i+1)for i,q in enumerate([Q('1.536'),Q(6),Q('20.21'),Q(99),Q(447),Q(2475)])]
    b=lambda k,j:(perm(20,k)*caps[j+2]+Q(1,4)*(7*perm(20,k+2)*caps[j+1]+perm(20,k)*caps[j+3]))/4
    val=ALPHA*(2*b(2,0)+2*b(1,1)+b(0,2))
    require(val<1,'long pulse stress')
    return val

@lru_cache(None)
def long_W():
    # 对 H(t) 而非 H'(t)/4 做切片卷积，在 (2,4),(4,26),(26,28) 上用 u 作变量。
    h=(ONE-((Z-15)**2).mul_ground(Q(1,144)))**12
    w=(ONE-Z**2)**11
    out=[]
    for lo,hi in [(3-Z,ONE),(-ONE,ONE),(-ONE,27-Z)]:
        val=P(0)
        dh=h
        for j in range(25):
            r=(w*Z**j).integrate()
            val+=dh*(r.compose(hi)-r.compose(lo))
            dh=dh.diff().mul_ground(Q(1,j+1))
        out.append(val.mul_ground(1/(11*C)))
    tmp=[P(0),*out,P(0)]
    for k in range(12):
        for i,t in enumerate([2,4,26,28]):
            require(tmp[i].eval(t)==tmp[i+1].eval(t),'C joins')
        tmp=[v.diff()for v in tmp]
    return out

def correlation(k,gap):
    # F' 和 F'' 分别用 k=6、7；距离为 gap 的两个相同脉冲取内积。
    def seg(x):
        if x<2 or x>28:return P(0)
        return long_W()[0 if x<4 else (1 if x<26 else 2)].diff((z,k))
    cuts=sorted(set(j+h for j in (2,4,26,28) for h in (0,gap)))
    out=Q(0)
    for a,b in zip(cuts,cuts[1:]):
        mid=Q(a+b,2)
        U=seg(mid)
        V=seg(mid-gap).compose(Z-gap)
        f=(U*V).integrate()
        out+=f.eval(b)-f.eval(a)
    return out*Q(6,16)
def energy(n=32,d=3):
    rows=[]
    xi=Q(0)
    yi=Q(0)
    for k in range(min(n,1+25//d)):
        X=correlation(6,k*d)
        Y=correlation(7,k*d)
        E=Q(2,15)*X+Q(8,45)*LAM**2*Y
        w=n if k==0 else 2*(n-k)
        xi+=w*X
        yi+=w*Y
        rows.append(dict(separation=k*d,Xcorr=float(X),Ycorr=float(Y),
                   signed_cross_term=float(E),weight=w,weighted=float(E*w/64)))
    xi/=64
    yi/=64
    require(xi>0 and yi>0,'positive total flux')
    return rows,xi,yi
def exact_counter(b=12):
    # u=2 时去程扰动为零。此时回程的到达延迟时为 2b。
    t=2*b
    require(4<t<26,'middle piece')
    h=long_W()[1]
    w,f,g,d=[h.diff((z,k)).eval(t)for k in range(4)]
    K=24*LAM*d+(204*LAM-4)*g+(672*LAM-6)*f+840*LAM*w
    require(K<0,'positive radar shift')
    return K


@lru_cache(None)
def coeff(k):
    return [np.array([float(v) for v in p.diff((z,k)).compose(Z+m).all_coeffs()])
            for p,m in zip(long_W(),(3,15,27))]
def eval_w(t,k):
    t=np.asarray(t,float)
    out=np.zeros_like(t)
    for j,(a,b)in enumerate([(2,4),(4,26),(26,28)]):
        ok=(t>=a)&(t<b)
        out[ok]=np.polyval(coeff(k)[j],t[ok]-(a+b)/2)
    return out
def light(u,b):
    w,f,g,d,e=[eval_w(u,i) for i in range(5)]
    y=1/b
    v=float(LAM)
    forward=((12*d-72*v*e)*(1-y**2)+(24*g-480*v*d)*(1-y**3)+
            (18*f-1620*v*g)*(1-y**4)-3024*v*f*(1-y**5)-2520*v*w*(1-y**6))
    def inc(t,i):
        q,a,h,k=[eval_w(t,j)for j in range(4)]
        return (-12*h+72*v*k)*i**3+(-18*a+612*v*h)*i**4+2016*v*a*i**5+2520*v*q*i**6
    back=inc(u,y)-inc(u+2*(b-1.),1.)
    return forward/(4*sqrt(6)),back/(4*sqrt(6))

def closed_sum(n=32):
    # 直接计算叠加后的时间函数，再做平方积分，和自相关矩阵无关。
    t,w=roots_legendre(52)
    x=0.
    y=0.
    edges=sorted(set(v+3*j for v in [2.,4.,26.,28.]for j in range(n)))
    for a,b in zip(edges,edges[1:]):
        q=(b-a)/2
        us=a+q*(1+t[:,None])-np.arange(n)*3.
        x+=q*(w@np.sum(eval_w(us,6),axis=1)**2)
        y+=q*(w@np.sum(eval_w(us,7),axis=1)**2)
    return x*6/(16*64),y*6/(16*64)
def run(data,units):
    positive_rows=positive()
    envelope=periodic()
    terms,X,Y=energy()
    e=Q(2,15)*X+Q(8,45)*LAM**2*Y
    x,y=closed_sum()
    err=max(abs(x/float(X)-1),abs(y/float(Y)-1))
    require(err<1.e-9,'direct vs correlation')
    v=stress()
    K=exact_counter()
    radar=-3*float(K)/(4*sqrt(6))
    require(abs(sum(light(np.array([2.]),12.))[0]-radar)<1.e-12,'echo counterexample')
    zero=float(data['late_pair_coefficient'])/32
    n=32
    grid=np.linspace(0,126,3151)
    rows=[]
    for b in [4.,12.]:
        shift=grid[:,None]-3*np.arange(n)
        out,back=light(shift,b)
        v1=np.sum(out,axis=1)/8
        v2=np.sum(back,axis=1)/8
        base=-zero*(1-b**-6)
        err1=max(abs(v1[(grid>=25)&(grid<=98)]/base-1.))
        require(err1<9.e-7 and max(v1)<1.e-11,'time train')
        for j,t in enumerate(grid):
            rows.append(dict(b=b,u=t,single=out[j,0],echo_single=out[j,0]+back[j,0],
                     train_32=v1[j],echo_train_32=v1[j]+v2[j],plateau=base))
    c0=units['c']
    seconds=units['epsilon']*units['unit_seconds']
    summary=dict(emission_range=[2,28],min_normalized_sign=min(r['minimum']for r in positive_rows),
        power_steps=sum(r['size']for r in positive_rows),count=32,separation=3,scale_per_pulse='1/8',
        core=[25,98],full_range=[2,121],plateau_at_infinity=-zero,
        analytic_bound=envelope[4]['relative_bound'],min_hold_s=73*units['unit_seconds'],
        plateau_in_seconds_at_4ly=-zero*(1-units['r_B']**-6)*seconds,
        single_pulse_echo_reversal=radar,echo_reversal_at_u2_b12_s=radar*seconds,
        stress_fraction=str(v),stress_bound=float(v),X_total=float(X),Y_total=float(Y),
        single_C_energy_coefficient=terms[0]['signed_cross_term'],
        interference_included=float(e),total_J=float(e)*units['epsilon']**2*units['R_m']*c0**4/units['G'],
        mixed_D=16/15*float(LAM)*float(X),correlation_check=err)
    return summary,positive_rows,envelope,terms,rows
if __name__=='__main__':
    from source_model import source_integrals
    from finite_link import reset
    from sequence import si
    b=reset()
    print(run(b,si(source_integrals(),b))[0])
