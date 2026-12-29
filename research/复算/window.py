"""在脉冲中段证明对一整段发射时刻及全部外部接收半径的符号。
只控制扰动的一阶项。每个多项式系数经过有理数运算。
"""
from math import comb,sqrt
import numpy as np
from source_model import z,Z,C,Q,ONE,P,LAM,require,convolution,integrate
from one_way import center,edge
from functools import lru_cache
@lru_cache(None)
def on_source(B):
    # 时间变量 z=u-5。|z|≤1 时，船心和表面积分无需裁切包络。
    h=(ONE-(Z**2).mul_ground(Q(1,4)))**12
    p=h.diff((z,B)).mul_ground(Q(1,4**B))
    g=(ONE-Z**2)**10
    def I(amp,degree,sign):
        # ∫0^1 amp(r) p^(degree)(z+sign*r)dr
        q=p.diff((z,degree))
        total=P(0)
        for j in range(q.degree()+1):
            a=(amp*(Z**j)).integrate()
            total+=q.mul_ground(a.eval(1)-a.eval(0))
            q=q.diff().mul_ground(Q(sign,j+1))
        return total
    ct=4*I(Z*g,3,-1).mul_ground(1/C)
    cq=4*I(Z*g,4,-1).mul_ground(1/C)
    d=p.diff((z,2))
    z2=(cq-4*d.mul_ground(1/C)).mul_ground(Q(1,3))
    z4=(cq-4*(d-60*p).mul_ground(1/C)).mul_ground(Q(1,5))
    common=-2*ct+8*I(g,2,1).mul_ground(1/C)
    odd=z4.mul_ground(Q(28,3))-2*(7*z2-cq)+8*(7*I(g.diff((z,2)),1,1)-I(g,3,1)).mul_ground(1/C)
    return common,odd
@lru_cache(None)
def edge_coeff(B,sg):
    # 系数乘以 sqrt(6)，按 y=1/b 的幂次递增。
    parts=convolution()
    v=parts[1]
    if B:v=v.diff().mul_ground(Q(1,4))
    i=v.integrate()
    i=i-i.eval(0)+(parts[1].eval(0)/4 if B else integrate(parts)/2)
    w,w1,w2,w3=[v.diff((z,k))for k in range(4)]
    if B:require(i==parts[1].mul_ground(Q(1,4)),'B primitive')
    l=sg*LAM
    return [P(0),P(0),-12*(w2+6*l*w3),
        -24*(w1+6*l*w2)-336*l*w2,-18*(w+6*l*w1)-1512*l*w1,-3024*l*w,-2520*l*i]
def coeffs(B,sg,ship):
    path=edge_coeff(B,sg).copy()
    if ship:
        p,t=on_source(B)
        path[0]=p+sg*LAM*t
        return path
    # 自由发射器放在 r=1 的外侧极限。先除掉必有的 (1-y)。
    path[0]=-sum(path)
    divided=[]
    val=P(0)
    for q in path:
        val+=q
        divided.append(val)
    require(divided.pop()==P(0),'surface factor')
    return divided

def enclosure(cf,half,ns=1,cap=Q(1)):
    # 矩形 |z|<=half、0<=1/b<=cap 上的张量积 Bernstein 系数。
    n=max(p.degree()for p in cf)
    m=len(cf)-1
    def transform(j):
        p=cf[j].compose(Z.mul_ground(2*half)-half)
        return [p.nth(i)/comb(n,i) for i in range(n+1)]
    a=[transform(j)for j in range(m+1)]
    lo=10**30
    hi=-lo
    for i in range(n+1):
        v=P([sum(comb(i,k)*a[j][k]for k in range(i+1))for j in reversed(range(m+1))])
        for k in range(ns):
            q=v.compose(Z.mul_ground(cap/ns)+k*cap/ns)
            bars=[q.nth(j)/comb(m,j)for j in range(m+1)]
            for j in range(m+1):
                t=sum(comb(j,l)*bars[l] for l in range(j+1))
                lo=min(lo,t)
                hi=max(hi,t)
    return lo,hi

def test():
    rows=[]
    summary={}
    t=np.array([4.85,4.96,5.,5.08,5.18])
    half=Q(1,10)
    for B in [0,1]:
        for ship in [True,False]:
            for sg in [1,-1]:
                key='AB'[B]+('_center_'if ship else '_surface_')+('plus'if sg==1 else 'minus')
                cf=coeffs(B,sg,ship)
                lo,hi=enclosure(cf,half,ns=4)
                V=[q.eval(0)for q in cf]
                at0=V[0]
                at4=sum(v*Q(1,4**i)for i,v in enumerate(V))*(1 if ship else Q(3,4))
                summary[key]=dict(min_over_sqrt6=str(lo),max_over_sqrt6=str(hi),
                    lower=float(lo)/sqrt(6),upper=float(hi)/sqrt(6),
                    infinite_at_5=float(at0)/sqrt(6),at_4_at_5=float(at4)/sqrt(6),
                    coeff_times_sqrt6=[str(v)for v in V])
                err=0.
                for r in [1.125,1.25,1.5,2.,4.,10.,32.,10000.]:
                    val=edge(t,r,sg,B)+(center(t,sg,B)if ship else -edge(t,1.,sg,B))
                    pred=[]
                    for u in t:
                        v=Q(str(u))-5
                        pred.append(float(sum(q.eval(v)/Q(str(r))**i for i,q in enumerate(cf)))/sqrt(6))
                    pred=np.array(pred)*(1 if ship else 1-1/r)
                    err=max(err,max(abs(pred-val)))
                    for i,u in enumerate(t):
                        rows.append(dict(shape='AB'[B],ship_center=int(ship),sign=sg,r_B=r,u=u,
                               direct=val[i],from_polynomial=pred[i],abs_error=abs(pred[i]-val[i])))
                require(err<3.e-10,'rational window check')
                summary[key]['absolute_error']=err
    return summary,rows
if __name__=='__main__':
    for k,v in test()[0].items():
        print(k,[v[key]for key in ['lower','upper','infinite_at_5','at_4_at_5','absolute_error']])
