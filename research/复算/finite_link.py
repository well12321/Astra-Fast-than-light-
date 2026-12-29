"""独立核对有限距离的一阶位移和二阶渐近系数。
前者含来自实体源的延迟势，后者只保留轴上已知的 F=1-2m/r 项，
不能把后者用作有限半径的完整二阶解。
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from math import perm, sqrt
from source_model import (P,Q,ONE,Z,z,bernstein,C,ALPHA,LAM,convolution,
                          integrate,quadrature,wave,require,source_integrals,centered,direct_wave)
def reset():
    # 将原始包络换成 h'/4。其时间积分为零。
    h=(ONE-Z**2)**12
    caps=[Q('1.536'),Q(6),Q('20.21'),Q(99),Q(447),Q(2475)]
    upper=bernstein(h.diff((z,6)).mul_ground(Q(1,64)))
    require(upper<=caps[-1],'sixth derivative')
    b=lambda k,j:(perm(20,k)*caps[j+2]+Q(1,4)*(7*perm(20,k+2)*caps[j+1]+perm(20,k)*caps[j+3]))/4
    bound=ALPHA*(2*b(2,0)+2*b(1,1)+b(0,2))
    require(bound<1,'reset stress')
    W=convolution()
    f=[p.diff((z,5)).mul_ground(Q(1,4)) for p in W]
    for k in range(5):
        require(integrate([p*Z**k for p in f])==0,'moments of reset')
    X=6*integrate([p.diff()**2 for p in f])
    Y=6*integrate([p.diff().diff()**2 for p in f])
    energy=Q(2,15)*X+Q(8,45)*LAM**2*Y
    contrast=Q(16,15)*LAM*X
    u,w=quadrature(56)
    g=sqrt(6)*direct_wave(u,6)/4
    gp=sqrt(6)*direct_wave(u,7)/4
    require(abs(w@(g*g)/float(X)-1)<3e-12 and abs(w@(gp*gp)/float(Y)-1)<3e-12,'reset moments from volume')
    B0=integrate(W)
    I=sp.integrate((1-(z/2)**2)**12,(z,-2,2))
    V=4*sp.integrate(z*z*(1-z*z)**10,(z,0,1))/C
    require(B0==I*V,'potential time integral')
    return dict(X=str(X),Y=str(Y),energy=float(energy),contrast=float(contrast),
                optimal_lambda=float(sp.sqrt(3*X/(4*Y))),contrast_per_energy=float(contrast/energy),
                stress_upper=str(bound),stress_upper_decimal=float(bound),d6=str(upper),
                baseline_B0=str(B0),late_pair_coefficient=float(840*sp.sqrt(6)*LAM*B0),
                h_time_integral=float(I))

def direct_displacement(r,n,H):
    # 对 T00 的时间一阶矩在球内直接积分，不用外部多极势。
    # phi 已利用轴对称性积分，gk 对 y² 求 k 阶导数。
    t,w=roots_legendre(n)
    v=(1+t[:,None])/2
    z2=(v*t)**2
    g=lambda k:(-1)**k*perm(10,k)*(1-v*v)**(10-k)
    q=(16*g(2)+(88*z2-8*v*v)*g(3)+(48*z2*z2-16*v*v*z2)*g(4))/sqrt(6)
    f=-(r-v*t)/(r*r-2*r*v*t+v*v)**1.5
    return float(7*H*float(LAM)/float(C)*(w@(v*v*q*f)@w))

def finite_checks(res):
    rows=[]
    for r in [1.25,1.5,2.,3.,5.,8.]:
        predicted=-.5*res['late_pair_coefficient']/r**6
        for n in [20,40,80]:
            val=direct_displacement(r,n,res['h_time_integral'])
            rows.append(dict(radius=r,order=n,one_history=predicted,volume=val,
                             scaled_abs_err=abs(val-predicted)*r**6,relative_error=abs(val/predicted-1)))
    require(max(r['relative_error'] for r in rows if r['order']==80)<2.e-7,'finite radial displacement')
    return rows

def integrate_clocks(radii,step,reset=False,closure=1.,end=10.,mu=1/16):
    # 每个未知量以 (常数、线性、二次) 三个系数保存。每一列为一个符号和半径。
    # 两种历史均按同一发射钟固有时比较。M0 仅作远区渐近收敛测试。
    radii=np.array(radii,dtype=float)
    n=len(radii)
    a=np.tile(np.r_[radii,2*radii],2)
    sg=np.repeat([1.,-1.],2*n)
    L=4*n
    rr=np.zeros((3,L));rr[0]=a
    hh=np.zeros_like(rr);hh[0]=np.sqrt(1-2*mu/a)
    zeros=np.zeros_like(rr)
    initial=np.r_[0.,np.stack([rr,hh,zeros,zeros]).ravel()]
    def prod(v,w):
        return np.vstack([v[0]*w[0],v[0]*w[1]+v[1]*w[0],v[2]*w[0]+v[1]*w[1]+v[0]*w[2]])
    def inv(v):
        t=1/v[0]
        return np.vstack([t,-v[1]*t**2,v[1]**2*t**3-v[2]*t**2])
    # 局部多项式预先构造，用霍纳法进行时间积分内的求值。
    fun=[]
    for i in range(3):
        fun.append([centered(4+i+int(reset))[j] for j in range(3)])
    def fvalue(u,j):
        if u<=2 or u>=8:return 0.
        k=min(int((u-2)//2),2)
        y=u-(3+2*k)
        v=0.
        for coeff in fun[j][k]:v=v*y+coeff
        return v*sqrt(6)/(4 if reset else 1)
    ll=float(LAM)
    eval_count=0
    def ode(u,y):
        nonlocal eval_count
        eval_count+=1
        if eval_count>55000:raise ArithmeticError('step budget')
        r,h,tf,ts=y[1:].reshape(4,3,L)
        F,g,gp=[fvalue(u,k) for k in range(3)]
        power=2/15*g*g+8/45*ll**2*gp*gp
        m0=0*sg+mu
        m1=2*F+sg*12*ll*g
        m2=-y[0]+sg*closure*(8/15*ll*g*g)
        m=np.array([m0,m1,m2])
        invr=inv(r)
        ff=-2*prod(m,invr)
        ff[0]+=1.
        dr=(prod(h,h)-ff)/2
        dh=-prod(prod(h,m),prod(invr,invr))
        hs0=hh[0]
        hs1=-m1/(hs0*a)
        hs2=-m2/(a*hs0)-m1*m1/(2*a*a*hs0**3)
        return np.r_[power,np.stack([dr,dh,h,np.array([hs0,hs1,hs2])]).ravel()]
    y=initial
    # 对每一项按主导量级选绝对容差。避免接近波前的高次零点令步长塌缩。
    arr=np.ones((4,3,L))
    arr[0,1:]=1/a
    arr[1,1:]=1/a**2
    arr[2,1:]=1/a**2
    arr[3,1:]=1/a
    atol=np.r_[1.e-10,(arr*3.e-10).ravel()]
    tc=[0.,2.,4.,6.,8.,end]
    for l,r0 in zip(tc,tc[1:]):
        sol=solve_ivp(ode,(l,r0),y,method='DOP853',rtol=8.e-12,atol=atol,max_step=step)
        require(sol.success,'clock integration')
        y=sol.y[:,-1]
    r,h,tf,ts=y[1:].reshape(4,3,L)
    d=ode(end,y)[1:].reshape(4,3,L)
    def receive(t,h,d0):
        t=t.reshape(3,2,2,n)
        h=h.reshape(3,2,2,n)
        d0=d0.reshape(2,2,n)
        u1=-t[1,:,0]/h[0,:,0]
        u2=-(t[2,:,0]+u1*h[1,:,0]+.5*d0[:,0]*u1**2)/h[0,:,0]
        b=t[2,:,1]+u1*h[1,:,1]+.5*d0[:,1]*u1**2+h[0,:,1]*u2
        return b[0]-b[1]
    vfree=receive(tf,h,d[1,0])
    vfix=receive(ts,d[3],0*sg)
    return vfix,vfree,y[0]

def convergence(e,reset_case):
    rows=[]
    radii=np.array([32,64,128,256,512,1024,2048,4096,8192,16384],float)
    for reset0,item in [(False,e),(True,reset_case)]:
        for rho in (1.,0.):
            x,y,eng=integrate_clocks(radii,1/8,reset0,rho)
            x2,y2,eng2=integrate_clocks(radii,1/16,reset0,rho)
            require(abs(eng/item['energy']-1)<1e-10 and abs(eng2/item['energy']-1)<1e-10,'clock energy')
            v=item['contrast']/(2*radii)
            u=5*item['contrast']*.75/(radii**2)
            for i,rad in enumerate(radii):
                rows.append(dict(reset=int(reset0),closure=rho,r_a=rad,r_b=2*rad,
                      fixed_ratio=x2[i]/v[i],free_ratio=y2[i]/u[i],fixed_residual=abs(x2[i]/v[i]-rho),
                      free_residual=abs(y2[i]/u[i]-rho),step_difference=max(abs(x2[i]-x[i])/v[i],abs(y2[i]-y[i])/u[i])))
            require(abs(x2[-1]/v[-1]-rho)<1.e-4 and abs(y2[-1]/u[-1]-rho)<1e-3,'large r slope')
    return rows

if __name__=='__main__':
    r0=reset()
    print(r0,flush=True)
    print(finite_checks(r0)[-1],flush=True)
    r=convergence(source_integrals(),r0)
    for i in [0,5,9,19,29,39]:print(r[i])
    print(max(v['step_difference'] for v in r))
