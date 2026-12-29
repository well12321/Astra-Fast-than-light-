"""角向记忆界及时间矩约束。数值检验不把有限阶搜索当作无限维证明。"""
import math
from fractions import Fraction as Fr
import numpy as np
import sympy as s
from scipy.special import roots_legendre, eval_legendre, spherical_jn, roots_jacobi,eval_jacobi
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from source_model import require
def spin_matrix():
    # s=-2, l=2。方位数从 -2 到 2。以 t=(1+cos(theta))/2 积分。
    X=s.diag(*[s.Rational(m,3)for m in range(-2,3)])
    K=s.zeros(5)
    for m in (-2,-1,0):
        h=5*s.sqrt(s.binomial(4,m+2)*s.binomial(4,m+4))
        val=h*s.factorial(m+4)*s.factorial(1-m)/s.factorial(6)
        K[m+2,m+4]=K[m+4,m+2]=val
    la=s.sqrt(3)/8
    L=s.sqrt(3)/4
    V=s.Matrix([s.Rational(1,2),0,1/s.sqrt(2),0,s.Rational(1,2)])
    W=s.Matrix([1/s.sqrt(10),0,1/s.sqrt(2),0,2/s.sqrt(10)])
    require((K*W-s.sqrt(s.Rational(5,24))*W).applyfunc(s.simplify)==s.zeros(5,1),'maximum')
    require((K*V-la*X*V-L*V).applyfunc(s.simplify)==s.zeros(5,1),'zero momentum')
    ev=list((K-la*X).eigenvals())
    require(max(ev,key=float)==L and max(K.eigenvals(),key=float)==s.sqrt(s.Rational(5,24)),'spin bound')
    require((V.T*X*V)[0]==0 and (W.T*X*W)[0]==s.Rational(1,5),'axis fraction')
    # 直接用三维 TT 投影，构造 Q=(Q_0 ± Q_2)/sqrt(2) 的零动量极值。
    v,w=roots_legendre(56)
    ph=np.arange(64)*2*np.pi/64
    z=v[:,None]+0*ph
    y=np.sqrt(1-z*z)
    n=np.stack([y*np.cos(ph),y*np.sin(ph),z],axis=-1)
    ta=np.diag([-1.,-1.,2.])/np.sqrt(6)
    tb=np.diag([1.,-1.,0.])/np.sqrt(2)
    def test(Q):
        pr=np.eye(3)-n[...,None]*n[...,None,:]
        A=pr@Q@pr
        tt=A-.5*pr*np.trace(A,axis1=-1,axis2=-2)[...,None,None]
        en=np.sum(tt**2,axis=(-1,-2))
        norm=w@en.mean(axis=1)
        k=w@((1+z)*np.cos(2*ph)*en).mean(axis=1)/norm
        eta=np.einsum('i,ij,ijk->k',w,en,n)/(len(ph)*norm)
        require(abs(norm-.8)<1.e-12 and max(abs(eta))<1.e-12,'direct TT energy')
        return float(k)
    tests=[test((ta+b*tb)/np.sqrt(2)) for b in [-1,1]]
    require(max(abs(abs(v)-float(L)) for v in tests)<1e-12,'TT optimum')
    return dict(off_diagonals=[str(K[j,j+2])for j in range(3)],
        maximum=str(s.sqrt(s.Rational(5,24))),zero_momentum_max=str(L),phase_checked=tests,
        tilted_spectrum=sorted([str(z)for z in ev]),tilted_parameter=str(la))

def spin_curve():
    # 全部权衡边界仅作示意，论文中两个特征值另有精确证明。
    a,b=np.sqrt(6)/12,np.sqrt(6)/6
    K=np.diag([a,1/3,b],2)+np.diag([a,1/3,b],-2)
    X=np.diag(np.arange(-2,3)/3.)
    result=[]
    for alpha in sorted(set(np.tan(np.linspace(-1.565,1.565,201)).tolist()+[0.,np.sqrt(3)/8])):
        ev,V=np.linalg.eigh(K-alpha*X)
        z=V[:,-1]
        eta=z@X@z
        m=z@K@z
        require(abs(m-alpha*eta-ev[-1])<1.e-12 and m>0,'support')
        result.append(dict(multiplier=alpha,eta=eta,memory=m))
    return sorted(result,key=lambda x:x['eta'])

def ell_factor(n):
    return (n-1)*n*(n+1)*(n+2)

def angular_W(maxell=32):
    # Wronskian 型积分直接求值，核对角向矩阵。
    x,w=roots_legendre(maxell+4)
    s2=1-x*x
    rows=[]
    ys=[]
    err=0.
    for l in range(2,maxell+1,2):
        d=ell_factor(l)
        norm=np.sqrt(d/(2*l+1))
        h=(l+1)*(l+2)/4
        q=eval_jacobi(l-2,2,2,x)
        dq=(l+3)*eval_jacobi(l-3,3,3,x)/2 if l>2 else 0*x
        B=h*s2*q/norm
        Bx=h*(s2*dq-2*x*q)/norm
        ys.append([B,Bx,d,norm])
        require(abs(np.dot(w,B*B)/2-1)<1e-11,'normalized modes')
        if l==2:continue
        L=len(ys)
        raw=np.zeros((L,L))
        for i in range(L):
            for j in range(i+1,L):
                pi,di,d,hi=ys[i]
                pj,dj,_,hj=ys[j]
                val=d/(hi*hj)
                num=w@(x*(pi*dj-pj*di))/2
                raw[i,j]=val
                raw[j,i]=-val
                err=max(err,abs(num/val-1))
        normK=np.linalg.svd(raw,compute_uv=False)[0]
        rows.append(dict(max_ell=l,modes=L,norm=normK,relative_error=err))
    require(err<5.e-11,'angular couplings')
    return rows

def trial_norm(v,d,n=72,outer=False):
    # 测试 vI-J，其中 J 为正副对角、对角元为零的 Jacobi 矩阵。
    # 外侧尾块支承在 n+1,...，谱范数不超过 2/(2n+3)。
    if outer:
        tail=Fr(2,2*n+3)
        require(tail<v,'tail cap')
        inv=1/(v-tail)
    else:inv=Fr(0)
    for j in range(n,d,-1):
        val=v-Fr(1,(2*j+1)*(2*j+3))*inv
        if val<=0:return False
        inv=1/val
    return True

def legendre_norm(d,nn):
    j=np.arange(d+1,nn,dtype=float)
    edge=1/np.sqrt((2*j+1)*(2*j+3))
    return eigh_tridiagonal(np.zeros(len(j)+1),edge,select='i',
                      select_range=(len(j),len(j)),eigvals_only=True)[0]

def bessel_norms():
    rows=[]
    for d in range(9):
        # 先给出数值猜测，再用有理数检验严格区间。
        fn=lambda v:spherical_jn(d,v)
        t=d+.1
        while fn(t)>0:t+=.2
        z=brentq(fn,t-.2,t,xtol=5.e-15)
        test=legendre_norm(d,52)
        require(abs(test*z-1)<3e-14,'Bessel zero')
        t0=math.floor(test*1.e13)
        lo=Fr(t0-1,10**13)
        hi=Fr(t0+2,10**13)
        require(not trial_norm(lo,d) and trial_norm(hi,d,outer=True),'norm bracket')
        rows.append(dict(d=d,first_positive_zero=z,lower_exact=str(lo),upper_exact=str(hi),
             projected_norm=test,low=float(lo),high=float(hi),two_mode_factor=np.sqrt(3)*test,
             matrix_error=abs(test-1/z)))
    return rows

def saturate(d=4):
    # 由压缩积分算符的复特征函数得到实数两通道，验证波形类的上确界。
    j=bessel_norms()[d]['first_positive_zero']
    x,w=roots_legendre(110)
    y=np.exp(1j*j*x)
    f0=(y-np.exp(-1j*j))/(1j*j)
    for l in range(d):
        a=(2*l+1)*1j**l*spherical_jn(l,j)
        y-=a*eval_legendre(l,x)
        f0-=a*((eval_legendre(l+1,x)-eval_legendre(l-1,x))/(2*l+1) if l else x+1)
    gram=np.array([w@(eval_legendre(l,x)*y) for l in range(d+1)])
    energy=w@abs(y)**2/4
    area=w@(f0.real*y.imag)
    factor=np.sqrt(3)*abs(area)/(2*energy)
    require(np.max(abs(gram))<1.e-12 and abs(factor-np.sqrt(3)/j)<2.e-12,'sharpness test')
    return dict(d=d,rate=factor,moment_error=max(abs(gram)),root=j)
if __name__=='__main__':
    print(spin_matrix())
    print(angular_W()[-1])
    print(bessel_norms()[4])
    print(saturate(4))
