"""从轴对称 Bondi 度规展开直接提取 Ricci 张量。
用 r 的 Laurent 多项式表示每一分量，保留需要的幂次。
计算不调用现成场方程，在输出时才与所用的两个平衡方程比较。
"""
from functools import lru_cache
import sympy as s
u,x=s.symbols('u x',real=True)
c,m,J,d,e,R=[s.Function(q)(u,x)for q in ('C','m','J','D','E','R')]
s2=1-x*x
indices=range(4)
def sum_series(*args):
    ans={}
    for a in args:
        for k,v in a.items():
            ans[k]=ans.get(k,0)+v
    return {k:v for k,v in ans.items()if v!=0}

def mul(a,b,cut=-4):
    out={}
    for i,y in a.items():
        for j,z in b.items():
            k=i+j
            if k>=cut: out[k]=out.get(k,0)+y*z
    return out

def times(a,q):
    return {k:v*q for k,v in a.items()}

def derivative(a,k):
    if k==3:return {}
    if k==1:return {power-1:power*y for power,y in a.items() if power}
    t=u if k==0 else x
    return {power:s.diff(y,t)for power,y in a.items()}

def extract(verbose=False):
    # (u,r,x=cos theta,phi)。d,e,R 为未指定的高阶系数。
    metric={}
    inv={}
    def put(target,i,j,f):
        target[i,j]=target[j,i]=f
    put(metric,0,0,{0:-1,-1:2*m,-2:d})
    put(metric,0,1,{0:-1,-2:c*c/8,-3:R})
    U0=s.diff(s2*c,x)/(2*s2)
    U1=2*J/3-c*c.diff(x)/4
    put(metric,0,2,{0:U0,-1:U1,-2:e})
    put(metric,2,2,{2:1/s2,1:c/s2,0:c**2/(2*s2)})
    put(metric,3,3,{2:s2,1:-s2*c,0:s2*c**2/2})
    put(inv,0,1,{0:-1,-2:-c*c/8,-3:-R})
    put(inv,1,1,{0:1,-1:-2*m,-2:c*c/4-d+s2*U0**2})
    put(inv,1,2,{-2:s2*U0,-3:s2*(U1-c*U0),-4:s2*(e-c*U1+s.Rational(5,8)*c**2*U0)})
    put(inv,2,2,{-2:s2,-3:-s2*c,-4:s2*c*c/2})
    put(inv,3,3,{-2:1/s2,-3:c/s2,-4:c*c/(2*s2)})
    @lru_cache(None)
    def dg(i,j,k):
        return derivative(metric.get((i,j),{}),k)
    @lru_cache(None)
    def gamma(k,i,j):
        if i>j:return gamma(k,j,i)
        bare=[sum_series(dg(a,j,i),dg(a,i,j),times(dg(i,j,a),-1))for a in indices]
        full=sum_series(*(mul(inv.get((k,a),{}),bare[a],-3)for a in indices))
        return {power:s.factor(val/2)for power,val in full.items()if power>=-3}
    def ric(i,j):
        vals=[]
        for k in indices:
            vals.extend([derivative(gamma(k,i,j),k),times(derivative(gamma(k,i,k),j),-1)])
            for a in indices:
                vals.extend([mul(gamma(k,k,a),gamma(a,i,j),-2),times(mul(gamma(k,j,a),gamma(a,i,k),-2),-1)])
        raw=sum_series(*vals)
        return {k:s.factor(v)for k,v in raw.items()if k>=-2}
    n=c.diff(u)
    M=m.diff(u)-s.diff(s2*n,x,2)/4+n**2/4
    H=J.diff(u)-m.diff(x)-(c*n).diff(x)/4-c*(s2*n).diff(x)/(2*s2)
    result={}
    for key,ij,expected in [('Ruu',(0,0),-2*M),('Rux',(0,2),-H)]:
        z=ric(*ij)
        if verbose:print(key,z)
        if any(s.simplify(v)!=0 for power,v in z.items()if power>-2):
            raise ArithmeticError('lower powers '+key)
        diff=s.factor(z[-2]-expected)
        if diff!=0:
            print('difference:',diff)
            raise ArithmeticError('coefficient '+key)
        result[key]=dict(leading_power=-2,residual='0',independent_of_next_terms=not z[-2].has(d,e,R))
    return result
if __name__=='__main__':print(extract(True))
