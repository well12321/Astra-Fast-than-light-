"""一阶、有限距离的轴向光时。含发射钟、接收钟和光路三项。
省略公共系数 epsilon。δ 指每个历史相对未驱动的同一初态。
提供符号恒等式、两种外区推导及两种源内计算的逐点核对。
"""
from math import sqrt
from functools import lru_cache
import numpy as np
import sympy as s
from scipy.special import roots_legendre
from source_model import (LAM,C,ONE,Z,z,Q,W_eval,convolution,EDGES,
                          P,integrate,require)
lam=float(LAM)
c0=float(C)
def verify():
    # a, b 是 ∂t, ∂z；q = sqrt(6)。以下将各分量统一乘 q。
    a,b,d=s.symbols('a b d')
    h00=2*(3*b*b-d)
    h0z=8*a*b
    hzz=8*a*a+h00
    D=b*b-a*a
    rays=(h00+2*h0z+hzz)/2
    check=s.simplify(rays-2*(a+b)*(3*b+a)-2*(a*a-d))
    require(check==0,'interior ray')
    R=s.simplify((h0z*a*b-(h00*b*b+hzz*a*a)/2).subs(d,a*a))
    require(s.simplify(R+3*D**2)==0,'longitudinal curvature')
    dt=h00/(2*a)
    dz=-h0z/a+dt*b/a
    edge=2*(3*b+a)+(dz-dt).subs(d,a*a)
    require(s.simplify(edge-3*(b-a)*D/a**2)==0,'free clock endpoints')
    # 用 1/r 的多项式直接生成径向算符。
    v=s.symbols('v')
    dz0=lambda p:-a*p-v**2*p.diff(v)
    op=lambda p:s.expand(dz0(dz0(p))-a*a*p)
    two=op(op(v))
    three=op(two)/a
    require(two==8*a**2*v**3+24*a*v**4+24*v**5,'D2')
    require(s.expand(three-48*a**2*v**4-288*a*v**5-720*v**6-720*v**7/a)==0,'D3 integral')
    return dict(ray_identity='0',R_0z0z=str(s.factor(R))+' times P/sqrt(6)',
                freely_falling_edge=str(s.factor(edge))+' times P/sqrt(6)',
                D2=str(two),D3_inverse_t=str(s.expand(three)))

@lru_cache(None)
def primitive():
    prev=Q(0)
    polys=[]
    for p,a,b in zip(convolution(),EDGES,EDGES[1:]):
        h=p.integrate()
        k=h+prev-h.eval(a)
        polys.append(np.array([float(q)for q in k.compose(Z+(a+b)//2).all_coeffs()]))
        prev=k.eval(b)
    return polys,float(prev)
def Wj(u,k,B):
    u=np.asarray(u,float)
    n=k+B
    if n>=0:return W_eval(u,n)/(4**B)
    require(n==-1,'primitive order')
    v=u-5.
    ps,I=primitive()
    z0=np.zeros_like(u)
    for i,co in enumerate(ps):
        mask=(v>=EDGES[i])&(v<EDGES[i+1])
        z0[mask]=np.polyval(co,v[mask]-(2*i-2))
    z0[v>=3]=I
    return z0

def radial(u,a,b,sigma,B=0):
    # 曲率公式。对 r 解析积分。u=t-r 在光线上不变。
    w,h,k,l,j=[Wj(u,i,B) for i in [-1,0,1,2,3]]
    I=lambda n:(a**(1-n)-b**(1-n))/(n-1)
    A=8*l*I(3)+24*k*I(4)+24*h*I(5)
    Z1=8*j*I(3)+24*l*I(4)+24*k*I(5)
    Z2=48*l*I(4)+288*k*I(5)+720*h*I(6)+720*w*I(7)
    return (A+sigma*lam*(6*Z1+7*Z2))*3/sqrt(6)

def edge(u,r,sigma,B=0):
    # 独立计算路径原函数和钟的运动。P=phi_tt+σλ(7∂zz-∂tt)phi_t。
    v=np.asarray(u,float)
    @lru_cache(None)
    def R(i,k,p):
        if i==0:return Wj(v,k,B)/r**p
        return -R(i-1,k+1,p)-p*R(i-1,k,p+1)
    def p(i,k):
        return R(i,k+2,1)+sigma*lam*(7*R(i+2,k+1,1)-R(i,k+3,1))
    path=2*(3*p(1,0)+p(0,1))
    time=3*p(2,-1)-p(0,1)
    drift=-8*p(1,0)+(3*p(3,-2)-p(1,0))
    return (path+drift-time)/sqrt(6)

@lru_cache(None)
def tcoeff(j):
    t=ONE
    for k in range(j):
        t=(ONE-Z**2)*t.diff()-2*(12-k)*Z*t
    return np.array([float(v)for v in t.all_coeffs()])
def envelope(u,j,B):
    q=(u-5)/2
    k=j+B
    return np.polyval(tcoeff(k),q)*np.maximum(1-q*q,0.)**(12-k)/(2**k*4**B)

def center(u,sigma,B=0,n=32,alt=False):
    # 船心处 δt 与 P_t；再加物质区的光路项。切开所有支集边缘。
    v=np.asarray(u,float)
    v0,w=roots_legendre(n)
    def nodes(s):
        a=np.clip(s*((3 if s>0 else 7)-v),0.,1.)
        b=np.clip(s*((7 if s>0 else 3)-v),0.,1.)
        t=(b-a)/2
        r=a[:,None]+t[:,None]*(v0+1)
        return r,w*t[:,None]
    r,wt=nodes(-1)
    g=(1-r*r)**10
    h=lambda k:envelope(v[:,None]-r,k,B)
    integ=lambda y:4/c0*np.sum(wt*r*y,axis=1)
    c3=integ(g*h(3))
    c4=integ(g*h(4))
    t2=envelope(v,2,B)
    t0=envelope(v,0,B)
    if alt:
        # 将空间导数移到源分布；∇²、∇⁴ 在中心的球面平均。
        D=lambda k:(-1)**k*float(s.functions.combinatorial.factorials.FallingFactorial(10,k))*(1-r*r)**(10-k)
        dg=6*D(1)+4*r*r*D(2)
        ddg=60*D(2)+80*r*r*D(3)+16*r**4*D(4)
        z2t2=integ(dg*h(2))/3
        z4=integ(ddg*h(0))/5
    else:
        z2t2=(c4-4*t2/c0)/3
        z4=(c4-4*(t2-60*t0)/c0)/5
    lapse=(28/3)*sigma*lam*z4
    endpoint=-2*(c3+sigma*lam*(7*z2t2-c4))
    x,vw=nodes(1)
    y=v[:,None]+x
    ge=(1-x*x)**10
    gz=-20*(1-x*x)**9+360*x*x*(1-x*x)**8
    def I(k,g0=ge):return np.sum(vw*g0*envelope(y,k,B),axis=1)
    k0=I(2)
    k1=7*(t2+I(3))-I(3) if alt else 7*I(1,gz)-I(3)
    internal=(8/c0)*(k0+sigma*lam*k1)
    return (lapse+endpoint+internal)/sqrt(6)

def test(data):
    proofs=verify()
    t=np.linspace(1.,9.,1601)
    post=t>=8
    a,b=2.,4.
    rows=[]
    for k in [0,1]:
        part={}
        err=[]
        for sg in [1,-1]:
            z=edge(t,b,sg,k)
            pred=radial(t,a,b,sg,k)
            exact=z-edge(t,a,sg,k)
            q=center(t,sg,k)
            other=center(t,sg,k,40,True)
            err.extend([np.max(abs(pred-exact)),np.max(abs(q-other))])
            part[sg]=[z+q,exact]
        mid=part[1][0]-part[-1][0]
        both=part[1][1]-part[-1][1]
        c=float(data['late_pair_coefficient'])*(1-k)
        require(max(err)<1.e-9,'independent arrival times')
        require(np.max(abs(mid[post]+c*b**-6))<1.e-12,'center late shift')
        require(np.max(abs(both[post]-c*(a**-6-b**-6)))<1.e-12,'link late shift')
        require(max(np.max(abs(v[t<=2]))for v in [mid,both])<1e-11,'initial detector')
        proofs['AB'[k]]=dict(max_abs_error=float(max(err)),center_min_grid=min(mid),
             center_max_grid=max(mid),center_late=mid[-1],external_late=both[-1],
             ext_min_grid=min(both),ext_max_grid=max(both))
        for i,u in enumerate(t):
            rows.append(dict(reset=k,u=u,r_A=a,r_B=b,center_pair=mid[i],external_pair=both[i],
               center_plus=part[1][0][i],center_minus=part[-1][0][i],
               external_plus=part[1][1][i],external_minus=part[-1][1][i]))
    return proofs,rows

if __name__=='__main__':
    from finite_link import reset
    print(test(reset())[0])
