"""有限守恒源、时间多项式与能量条件。所有长度以 R、时间以 R/c 计。
所有严格等式及能量条件的不等式都先用 SymPy 有理数检验。
返回波形时剔除公共振幅 eps=alpha GM/(Rc²)。
"""
from __future__ import annotations
from math import comb, perm, sqrt
from functools import lru_cache
import numpy as np
import sympy as sp
from scipy.special import roots_legendre
Q=sp.Rational
z=sp.Symbol('z')
P=lambda p:sp.Poly(p,z,domain='QQ')
Z=P(z)
ONE=P(1)
C=Q(4096,45045)
ALPHA=Q(1,2**20)
LAM=Q(1,8)
EDGES=(-3,-1,1,3)
def require(t,why):
    if not t:raise ArithmeticError(why)
def bernstein(p,breaks=32):
    d=p.degree()
    v=Q(0)
    for j in range(breaks):
        q=p.compose(Q(-1)+Q(2*j,breaks)+Z.mul_ground(Q(2,breaks)))
        b=[q.nth(i)/comb(d,i) for i in range(d+1)]
        v=max(v,*(abs(sum(comb(k,i)*b[i] for i in range(k+1)))for k in range(d+1)))
    return v

def stress():
    h=(ONE-Z**2)**12
    caps=[Q(1),Q('1.536'),Q(6),Q('20.21'),Q(99),Q(447)]
    exact=[bernstein(h.diff((z,j)).mul_ground(Q(1,2**j))) for j in range(6)]
    require(all(a<=b for a,b in zip(exact,caps)),'time derivative bounds')
    b=lambda k,j:perm(20,k)*caps[j+2]+Q(1,4)*(7*perm(20,k+2)*caps[j+1]+perm(20,k)*caps[j+3])
    bound=ALPHA*(2*b(2,0)+2*b(1,1)+b(0,2))
    require(bound<Q('0.757'),'dominant energy bound')
    # 通过无迹张量及任意标量势检验扰动的四维守恒。
    coords=sp.symbols('t x y z',real=True)
    E=sp.diag(-1,-1,2)/sp.sqrt(6)
    U=sp.Function('U')(*coords)
    d=lambda i,j:sp.diff(U,coords[i],coords[j])
    T=sp.zeros(4)
    for i in range(3):
        for j in range(3):
            T[0,0]+=E[i,j]*d(i+1,j+1)
            T[0,i+1]-=E[i,j]*d(0,j+1)
            T[i+1,j+1]+=E[i,j]*d(0,0)
        T[i+1,0]=T[0,i+1]
    div=[sp.simplify(sum(T[j,k].diff(coords[j]) for j in range(4)))for k in range(4)]
    require(div==[0]*4 and T==T.T,'stress divergence')
    return dict(h_derivatives=[str(v)for v in exact],rounded_caps=[str(v)for v in caps],
                spatial_caps=[perm(20,k)for k in range(5)],upper=str(bound),
                upper_decimal=float(bound),amplitude=str(ALPHA),max_lambda='1/4',four_divergence=[0]*4)

@lru_cache(None)
def convolution():
    # 用有理多项式展开 h(t+y)，对每一项直接求 y 的原函数。
    # 变量 t=u-5。源的时间支集是 [3,7]，推迟波形的支集是 [2,8]。
    h=(ONE-(Z**2).mul_ground(Q(1,4)))**12
    w=(ONE-Z**2)**11
    mass=4*sum(Q((-1)**j*comb(6,j),2*j+3)for j in range(7))
    require(mass==C,'background mass integral')
    out=[]
    for lo,hi in [(-2-Z,ONE),(-ONE,ONE),(-ONE,2-Z)]:
        val=P(0)
        dh=h
        for j in range(25):
            R=(w*Z**j).integrate()
            val+=dh*(R.compose(hi)-R.compose(lo))
            dh=dh.diff().mul_ground(Q(1,j+1))
        out.append(val.mul_ground(1/(11*C)))
    tmp=[P(0),*out,P(0)]
    for j in range(12):
        for k,(p,q) in enumerate(zip(tmp,tmp[1:])):
            require(p.eval(EDGES[k])==q.eval(EDGES[k]),'joins through order 11')
        tmp=[p.diff() for p in tmp]
    require(out[0]==out[2].compose(-Z) and out[1]==out[1].compose(-Z),'reflection')
    return tuple(out)

def integrate(pieces):
    val=Q(0)
    for lo,hi,p in zip(EDGES,EDGES[1:],pieces):
        r=p.integrate()
        val+=r.eval(hi)-r.eval(lo)
    return val

def source_integrals(lam=LAM):
    # 下面的 F 先略去 sqrt(6)，内积统一补回 6。
    W=convolution()
    F=[p.diff((z,4)) for p in W]
    dF=[p.diff() for p in F]
    ddF=[p.diff() for p in dF]
    for j in range(4):
        require(integrate([p*Z**j for p in F])==0,'moment F')
    for j in range(5):
        require(integrate([p*Z**j for p in dF])==0,'moment G')
    inner=lambda a,b:6*integrate([p*q for p,q in zip(a,b)])
    X,Y=inner(dF,dF),inner(ddF,ddF)
    area=lam*inner(F,ddF)
    require(area==-lam*X and inner(dF,ddF)==0,'area')
    energy=Q(2,15)*X+Q(8,45)*lam**2*Y
    contrast=Q(16,15)*lam*X
    optimum=sp.sqrt(3*X/(4*Y))
    return dict(background=str(C),lambda_value=str(lam),degrees_W=[p.degree()for p in W],
                X=str(X),Y=str(Y),X_decimal=float(X),Y_decimal=float(Y),
                area=str(area),area_decimal=float(area),per_pulse_energy=str(energy),energy=float(energy),
                axial_contrast=str(contrast),contrast=float(contrast),contrast_per_energy=float(contrast/energy),
                optimal_lambda=float(optimum),best_ratio_in_family=float(4*optimum))

@lru_cache(None)
def centered(j):
    # 转为各分段的局部变量，避免在波形边缘消去大数。
    return [np.array([float(c) for c in p.diff((z,j)).compose(Z+m).all_coeffs()])for p,m in zip(convolution(),[-2,0,2])]

def W_eval(u,j):
    y=np.asarray(u,dtype=float)-5.
    out=np.zeros_like(y)
    for k,c in enumerate(centered(j)):
        mask=(y>=EDGES[k])&(y<EDGES[k+1])
        out[mask]=np.polyval(c,y[mask]-(2*k-2))
    return out

@lru_cache(None)
def quadrature(n=64):
    x,w=roots_legendre(n)
    return np.hstack([u+x for u in (3.,5.,7.)]),np.tile(w,3)

def wave(u,j=0):
    return sqrt(6)*W_eval(u,j+4)

def direct_wave(u,j,n=32):
    # 再用 Gauss–Legendre 直接对有限球的切片求和。
    y=np.array(u,dtype=float)-5
    left,right=np.maximum(-1,-2-y),np.minimum(1,2-y)
    half=np.maximum(0.,(right-left)/2)
    x,w=roots_legendre(n)
    r=(right+left)[...,None]/2+half[...,None]*x
    # 对时域 h 的解析导数用因式分解形式求值。
    e=(y[...,None]+r)/2
    b=P(1)
    for k in range(j):
        b=(ONE-Z**2)*b.diff()-2*(12-k)*Z*b
    d=np.polyval([float(t)for t in b.all_coeffs()],e)*(1-e*e)**(12-j)/2**j
    return half*((1-r*r)**11*d@w)/(11*float(C))

if __name__=='__main__':
    print(stress())
    print(source_integrals())
    for j in range(4,7):
        u,w=quadrature()
        print(j,abs(W_eval(u,j)-direct_wave(u,j)).max())
