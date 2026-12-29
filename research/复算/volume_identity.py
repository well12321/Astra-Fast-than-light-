"""直接从三维物质源推导外部自由钟的曲率响应核。
不预设 Φ=W/r，不调用 one_way、train、independent 或波形值。
任意两个足够光滑的输入函数在时间上均可代入。
"""
import sympy as sp
from math import comb
from source_model import require
def verify():
    # s2=|y|²，z0=y_z。源对空间坐标求偏导时 t 保持不变。
    s2,z0,u=sp.symbols('s z v')
    dz=lambda f:2*z0*sp.diff(f,s2)+sp.diff(f,z0)
    dz2=lambda f:sp.expand(dz(dz(f)))
    lap=lambda f:sp.expand(4*s2*sp.diff(f,s2,2)+6*sp.diff(f,s2)+4*z0*sp.diff(f,s2,z0)+sp.diff(f,z0,2))
    g=(1-s2)**10
    # 对于给定的 s2 和 v=r-|x-y|，有 z0=v+(s2-v²)/(2r)。
    # 角积分的雅可比恰好消去 1/|x-y|，余下 ds2 dv / (C0 r)。
    def project(f):
        res=[sp.S(0) for i in range(8)]
        for (a,b),c in sp.Poly(f,s2,z0).terms():
            for k in range(b+1):
                # ∫_{v²}^1 s2^a (s2-v²)^k ds2
                h=sum(comb(k,i)*(-u*u)**(k-i)*(1-u**(2*(a+i+1)))/(a+i+1) for i in range(k+1))
                res[1+k]+=c*comb(b,k)*u**(b-k)*h/2**k
        return [sp.Poly(f,u,domain='QQ')for f in res]
    cache={}
    def block(f):
        if f not in cache:
            d=dz2(f)
            cache[f]=[project(3*dz2(d)-lap(d)),project(-5*d-lap(f)),project(4*f)]
        return cache[f]
    # 在三维源端先形成 -∂t^{-2}R_{0z0z}，整体乘 sqrt(6)。
    # 对基底通道(w,I)，两次时间积分后的标量源为 g*w 或 g*I''-7*g_zz I。
    rows=[]
    integ=0
    for channel,pairs in [('w',[(g,0)]),('I',[(g,2),(-7*dz2(g),0)])]:
        kernel=[sp.Poly(0,u,domain='QQ')for _ in range(8)]
        for f,shift in pairs:
            for i,terms in enumerate(block(f)):
                for k,p in enumerate(terms):
                    if p.is_zero:continue
                    q=p
                    for _ in range(shift+2*i):
                        require(q.eval(-1)==0 and q.eval(1)==0,'retarded surface terms')
                        q=-q.diff()
                        integ+=2
                    kernel[k]+=q
        answer={'w':{3:(8,2),4:(24,1),5:(24,0)},
                'I':{3:(-48,4),4:(-480,3),5:(-2160,2),6:(-5040,1),7:(-5040,0)}}[channel]
        baseline=sp.Poly((1-u*u)**11/11,u,domain='QQ')
        for k in range(1,8):
            c,d=answer.get(k,(0,0))
            expected=baseline.diff((u,d)).mul_ground(c*3*(-1)**d)
            require(kernel[k]==expected,'direct volume kernel '+str((channel,k)))
            rows.append(dict(channel=channel,inverse_radius_power=k,
                time_derivative=d,coefficient_over_3=c,polynomial_degree=int(kernel[k].degree())if c else -1,
                exact_residual='0',weight_kernel=str(sp.factor(kernel[k].as_expr()))))
    return dict(compared_kernels=len(rows),surface_terms=integ,exact_nonzero_residuals=0),rows
if __name__=='__main__':print(verify()[0])
