"""轴对称剪切的二阶平衡、配对脉冲、直接辐射积分和接收时序。
x=cos(theta)。N=C_u 是一项偏振的标量 news。
计算的是 1/r 展开系数与小量 eps 的系数，未求出整个时空。
"""
import numpy as np
import sympy as sp
from scipy.special import roots_legendre
from source_model import Q,require,wave,quadrature,source_integrals,LAM,direct_wave,W_eval
x=sp.symbols('x')
S=1-x**2
T=S*(7*x**2-1)
W=Q(7,6)*(S**3-Q(16,35))
avg=lambda q:sp.integrate(sp.expand(q),(x,0,1))
L=lambda q:sp.diff(S*q,x,2).expand()
def inv(q):
    val=sp.integrate(sp.integrate(sp.expand(q-avg(q)),x),x)
    return sp.factor((val-val.subs(x,1))/S)
A,B,D,W0=[inv(p)for p in (S*S,S*T,T*T,W)]
def prove():
    require([avg(p)for p in (S*S,S*T,T*T,W)]==[Q(8,15),0,Q(32,45),0],'angular orthogonality')
    for a,b in [(S*S,A),(S*T,B),(T*T,D),(W,W0)]:
        require(sp.expand(L(b)-a+avg(a))==0,'inverse')
        require(b.subs(x,1)==b.subs(x,-1)==0,'polar regularity')
    J=sp.expand(S*T.diff(x)-T*S.diff(x))
    require(sp.expand(J-14*x*S*S)==sp.expand(W.diff(x)+J/2)==0,'area weight')
    require(sp.expand(L(S)-4*(3*x*x-1))==sp.expand(L(T)-6*(35*x**4-30*x**2+3))==0,'linear mass')
    f,g,fp,gp,lam,sig,eta=sp.symbols('f g fp gp lambda sigma rho')
    qdot=-2*lam*g*gp
    # f=F, g=F', gp=F'', lam 为有符号值。eta 为时序闭合系数。
    n1=g*S+lam*gp*T
    n2=g*g*A+2*lam*g*gp*B+lam**2*gp**2*D+4*eta*qdot*W0
    Mdot=-(Q(2,15)*g**2+Q(8,45)*lam**2*gp**2)+eta*qdot*W
    require(sp.expand(4*Mdot-L(n2)+n1**2)==0,'mass law to order two')
    # 代入角动量的方程，不先使用投影后的面积公式。
    c1=f*S+lam*g*T
    flux=sp.diff(c1*n1,x)/4+c1*sp.diff(S*n1,x)/(2*S)
    flux=sp.cancel(flux).expand()
    integ=flux.coeff(f,1).coeff(gp,1)*(-1)+flux.coeff(g,2)
    require(sp.simplify(integ+lam*J/2)==0,'integrated flux per X')
    return dict(L_S=str(L(S)),L_T=str(L(T)),mean_S2='8/15',mean_T2='32/45',
                wronskian=str(sp.factor(J)),weight=str(sp.expand(W)),W_pole=str(W.subs(x,1)),
                H22=str(A),H24=str(B),H44=str(D),HW=str(W0),
                mass_law_residual=0,angular_law_integral_residual=0)

def angular_projection(t,sigma,lam):
    # 在球面上直接积分第一次波的通量，独立于对角矩。
    Xg,wt=roots_legendre(24)
    y=1-Xg*Xg
    f,g=wave(t,1),wave(t,2)
    n1=y[None,:]*(f[:,None]+sigma*lam*g[:,None]*(7*Xg**2-1))
    power=n1*n1@wt/8
    axial=n1*n1@(wt*Xg)/8
    return power,axial

def direct_tt(X,Y,lam,cosine,order):
    # 绕视线作球面积分。选 e_theta 朝向轴的投影，phi 取等距点。
    # TT 核以 (1+s)cos(2phi) 表示，北极处没有 0/0。
    sg,w=roots_legendre(order)
    ph=2*np.pi*np.arange(2*order)/(2*order)
    v=cosine*sg[:,None]+np.sqrt((1-sg[:,None]**2)*(1-cosine**2))*np.cos(ph)
    I=(1-v*v)**2*(X+lam**2*Y*(7*v*v-1)**2)
    plus=(w*(1+sg))@np.mean(I*np.cos(2*ph),axis=1)/4
    cross=(w*(1+sg))@np.mean(I*np.sin(2*ph),axis=1)/4
    return plus,cross

def memory_curve(e,lam):
    X,Y=e['X_decimal'],e['Y_decimal']
    hfun=sp.lambdify(x,A+sp.Rational(e['Y'])/sp.Rational(e['X'])*LAM**2*D,'numpy')
    rows=[]
    for ang in range(0,181,2):
        ca=np.cos(np.deg2rad(ang))
        hp=X*hfun(ca)
        v,w=direct_tt(X,Y,lam,ca,40)
        rows.append(dict(theta_deg=ang,cosine=ca,plus_coeff=hp,plus_direct=v,cross_direct=w,
                    normalized_length=hp/(2*e['energy']),absolute_error_scaled=max(abs(hp-v),abs(w))/e['energy']))
    require(max(c['absolute_error_scaled'] for c in rows)<5.e-13,'memory integral')
    return rows

def numerical_check(e,n=40):
    lam=float(LAM)
    # 完全独立的源面积分与时间积分。
    u,w=quadrature(n)
    dvals=[np.sqrt(6)*direct_wave(u,j,n=32)for j in [4,5,6]]
    f,g,gp=dvals
    require(max(np.max(abs(wave(u,i)-v)) for i,v in enumerate(dvals))<2.e-9,'direct waveform')
    X,Y,area=w@(g*g),w@(gp*gp),lam*(w@(f*gp))
    require(max(abs(a/b-1)for a,b in [(X,e['X_decimal']),(Y,e['Y_decimal']),(area,e['area_decimal'])])<3.e-12,'time quadrature')
    xg,ww=roots_legendre(24)
    axes=(1+xg)/2
    S0=1-axes*axes
    T0=S0*(7*axes*axes-1)
    dS=-2*axes
    dT=dS*(7*axes*axes-1)+14*axes*S0
    flux=[]
    profiles=[]
    ang_errors=[]
    rows=[]
    for sign in [1,-1]:
        c=f[:,None]*S0+sign*lam*g[:,None]*T0
        nt=g[:,None]*S0+sign*lam*gp[:,None]*T0
        cx=f[:,None]*dS+sign*lam*g[:,None]*dT
        nx=g[:,None]*dS+sign*lam*gp[:,None]*dT
        Fx=(cx*nt+c*nx)/4+c*(nx+dS*nt/S0)/2
        after=w@Fx
        Ipole=-(ww*axes)@after/2
        flux.append(Ipole)
        profiles.append(w@(nt*nt))
        for rho in [0.,.5,1.]:
            W_x=-7*axes*S0**2
            jump=after+rho*sign*area*W_x
            goal=sign*(1-rho)*area*7*axes*S0**2
            err=max(abs(jump-goal))/max(abs(area),1e-100)
            ang_errors.append(err)
            rows.append(dict(sign=sign,closure=rho,angular_I_pole=rho*Ipole,
                      J_moment=(ww*axes)@jump/2,flux_moment=(ww*axes)@after/2,
                      angular_error_scaled=err))
    require(max(ang_errors)<4.e-12,'angular flux')
    require(abs((flux[0]-flux[1])/e['contrast']-1)<4e-12,'paired contrast')
    diff=max(abs(profiles[0]-profiles[1]))/e['energy']
    require(diff<3e-12,'direction-resolved fluence')
    pa,za=angular_projection(u,1,lam)
    pb,zb=angular_projection(u,-1,lam)
    p_err=max(abs(pa-pb))/max(pa)
    z_err=max(max(abs(za)),max(abs(zb)))/max(pa)
    require(max(p_err,z_err)<5e-13,'identical power and zero axial momentum')
    return dict(time_nodes_per_piece=n,raw_X=float(X),raw_Y=float(Y),
           area=float(area),power_error_scaled=float(p_err),momentum_error_scaled=float(z_err),
           fluence_error_scaled=float(diff),J_error_scaled=float(max(ang_errors)),
           integrated_mass_contrast=float(flux[0]-flux[1])),rows

# 轴上 m 的同阶差。返回逐阶系数，不把不同幂次的量作为同一读数相加。
# sigma=+1 历史减去 sigma=-1 历史。rho=1 指两历史末态 J 一致。
def axial_cumulative(time,rho=1.,n=48):
    t=np.atleast_1d(time).astype(float)
    out=np.zeros((len(t),4))
    xs,ws=roots_legendre(n)
    for lo in [2.,4.,6.]:
        half=(np.clip(t-lo,0,2.))/2
        y=lo+half[:,None]*(1+xs)
        g=wave(y,1)
        df=24*float(LAM)*g
        dq=16/15*float(LAM)*rho*g*g
        for i,val in enumerate([df,dq]):
            out[:,i]+=half*(val@ws)
            out[:,2+i]+=half*((t[:,None]-y)*val@ws)
    return out

def clock_curve(e):
    t=np.linspace(0.,12.,601)
    z=axial_cumulative(t)
    post=t>=8.
    require(np.max(np.abs(z[post,:2]-np.array([0,e['contrast']])))/e['energy']<1e-12,'supported clocks')
    require(np.max(np.abs(z[post,2:]-np.column_stack([0*t[post],(t[post]-5)*e['contrast']])))/e['energy']<1e-11,'free clocks')
    f=wave(t)
    g=wave(t,1)
    gp=wave(t,2)
    power=2/15*g*g+8/45*float(LAM)**2*gp*gp
    return [dict(u=t[i],F=f[i],G=float(LAM)*g[i],power=power[i],
           fixed_first=z[i,0],fixed_second=z[i,1],free_first=z[i,2],free_second=z[i,3])for i in range(len(t))]

if __name__=='__main__':
    print(prove())
    e=source_integrals()
    print(numerical_check(e,48)[0])
    print(memory_curve(e,float(LAM))[45],clock_curve(e)[-1])
