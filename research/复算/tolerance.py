"""全时间符号条件的增益、时差约束；有限稳定段的独立误差界。"""
import sympy as s
from math import comb
from independent import base_pair,dt,Q,Z,T,bern,require
def transform():
    # 对紧支集的延迟时函数以 exp(q*u) 作权，∂u 对应 -q。
    q=s.Symbol('q',positive=True)
    a=12*q**2-24*q+18
    b=72*q**4-480*q**3+1620*q**2-3024*q+2520
    c=-4*q+6
    d=-24*q**3+204*q**2-672*q+840
    det=b*c-a*d
    require(s.expand(det+672*q*((q-2)**3+2))==0,'determinant')
    for p in [a,b,-c,-d,-det]:
        require(min(s.Poly(p.subs(q,q+10),q).all_coeffs())>0,'sign q>=10')
    lo=d/c
    hi=b/a
    require(s.limit(hi/lo,q,s.oo)==1 and s.limit((hi/lo-1)*q,q,s.oo)==Q(7,3),'bandwidth')
    return [
             dict(q=v,lower=float(lo.subs(q,v)),upper=float(hi.subs(q,v)),
                  gain_ratio=float((hi/lo).subs(q,v)),ratio_minus_one=float((hi/lo-1).subs(q,v)))
             for v in [10,100,1000,10000,100000,1000000]]
def components(channel):
    V,I=base_pair()
    w=6*dt(I,2)+42*dt(I)+105*I-V
    if channel=='I':w=0*w
    else:I=0*I
    a=[72*dt(I,4)-12*dt(w,2),480*dt(I,3)-24*dt(w),
                  1620*dt(I,2)-18*w,3024*dt(I),2520*I]
    j=[24*dt(I,3)-4*dt(w),204*dt(I,2)-6*w,672*dt(I),840*I]
    def mean(p):return p.integrate().eval(1)
    def periodic(p):
        return sum(p.compose(Z.mul_ground(Q(1,16))+Q(k,16))for k in range(16)).mul_ground(Q(1,16))
    def bound(p):
        if p.is_zero:return Q(0)
        return max(abs(t)for t in bern(p,p.degree(),Q(0),Q(1)))
    avg=[mean(p)for p in a]
    for i,q in enumerate(j):require(3*mean(q)==avg[i+1],'dc coefficient')
    A=sum((i+2)*bound(periodic(p)-mean(p)) for i,p in enumerate(a))
    J=sum((i+3)*3*bound(periodic(p)-mean(p))for i,p in enumerate(j))
    b=periodic(sum(j))-mean(sum(j))
    Zt=12*max(bound(b),bound(b.diff().mul_ground(Q(1,8))))
    return sum(avg),A,J,Zt
def certify():
    rows=transform()
    W=components('w')
    I=components('I')
    omega=W[0]+I[0]
    # P6/P4<=3/2，故 0<=I 在平台中的相对权重 <0.024。
    k=3*I[0]/(2*W[0]+3*I[0])
    require(k<Q(24,1000),'gain response')
    # 对 g in [0.99,1.01] 和两通道任意错开：误差包络相对于标称均值。
    out,space,time=[(a+Q(101,100)*b)/omega for a,b in zip(W[1:],I[1:])]
    ret=(out+space+time)/2
    cap=max(ret,out)+k/100
    require(cap<Q(24,100000),'stable region tolerance')
    return dict(gain_min=.99,gain_max=1.01,lag_min=-1,lag_max=1,
        core=[125,257],fraction_I_max=float(k),ripple_out=float(out),
        ripple_echo=float(ret),relative_total=float(cap),
        relative_total_exact=str(cap)),rows
if __name__=='__main__':
    print(certify()[0]['relative_total'])
