"""两个时间函数独立的短程控制。全部符号判定在有理数域进行。
V=[4x(1-x)]^32，I=V x^7/[210(1-x)]，w=6I''+42I'+105I-V。
物质势为 g w'' - 7g_zz I'' + g I''''。x=(t-3)/128。
"""
from math import comb,perm,sqrt
from functools import lru_cache
import sympy as sp
import numpy as np
from scipy.special import roots_legendre
from source_model import ONE,Z,z,P,Q,ALPHA,C,require,bernstein
from train import bern
N=32
T=128
Y=ONE-Z
@lru_cache(None)
def base_pair():
    unit=4**N
    V=(Z*Y)**N*unit
    I=(Z**(N+7)*Y**(N-1)).mul_ground(Q(unit,210))
    return V,I
def dt(p,k=1):return p.diff((z,k)).mul_ground(Q(1,T**k))
def raw(p,k,common):return dt(p,k).exquo(common)
@lru_cache(None)
def data():
    V,I=base_pair()
    common=4**N*Z**30*Y**28
    p,f,g=[raw(V,j,common)for j in range(3)]
    w,w1,w2,w3=[raw(I,j,common)for j in range(4)]
    # A_i 是 -sqrt(6) L_to 中 (1-b^{-i}) 项的系数。
    A=[P(0),P(0),12*g-1260*w2-504*w3,24*f-1008*w2-2520*w1+336*w3,
               18*p+1512*w2-756*w1-1890*w,3024*w1,2520*w]
    J=[P(0),P(0),P(0),4*f-168*w2-420*w1,6*p+168*w2-252*w1-630*w,672*w1,840*w]
    j1=sum(J)
    q=1+6*Z+5*Z**2+4*Z**3+3*Z**4+2*Z**5+Z**6
    require(j1==Z*Y**5*q,'incoming primitive')
    require(sum(A[i]*i for i in range(2,7)).eval(1)==0,'corner cancellation')
    return A,J,j1

def polynomials():
    A,J,j1=data()
    # 将 b^6 *[-sqrt(6) L_echo] 展开在 zeta=33(b-1)/(128(1-x))。
    beta=Y.mul_ground(Q(128,33))
    powb=lambda n,k:comb(n,k)*beta**k if n>=k else P(0)
    R=[]
    for k in range(7):
        val=sum(A[i]*(powb(6,k)-powb(6-i,k))-3*J[i]*powb(6-i,k)for i in range(2,7))
        R.append(val)
    require(R[0]==-3*j1,'zero arm')
    # 把 J1(t+2(b-1)) 下界改为 J1(t) max(1-zeta,0)^2。
    near=[]
    for k in range(9):
        extra=3*j1*sum([powb(6,k-j)*m for j,m in enumerate([1,-2,1]) if j<=k])
        near.append((R[k] if k<7 else P(0))+extra)
    require(near[0]==P(0),'remove zero of b-1')
    return {'out':[sum(A[i+1:])for i in range(6)],
            'near':[v.exquo(Y**2)for v in near[1:]],
            'far':[v.exquo(Y**2)for v in reversed(R)]}
def matrix(pol):
    # 幂基转为单位方形上的 Bernstein 基。行对应 x，列对应 y。
    d=max(p.degree()for p in pol)
    n=len(pol)-1
    A=[bern(q,d,Q(0),Q(1))for q in pol]
    return [[sum(comb(j,k)*A[k][i]/comb(n,k)for k in range(j+1))for j in range(n+1)]for i in range(d+1)]
def bisect(v):
    P0=list(v)
    a=[P0[0]];b=[P0[-1]]
    while len(P0)>1:
        P0=[(x+y)/2 for x,y in zip(P0,P0[1:])]
        a.append(P0[0]);b.append(P0[-1])
    return a,b[::-1]
def split(m,dim):
    if dim==0:
        left,right=zip(*(bisect(col) for col in zip(*m)))
        return list(zip(*left)),list(zip(*right))
    return list(zip(*(bisect(row)for row in m)))
def prove_m(m,label,maxdepth=22):
    queue=[(m,0,0,0,0)]
    records=[]
    while queue:
        u,ix,dx,iy,dy=queue.pop()
        low=min(min(r)for r in u)
        high=max(max(r)for r in u)
        # 对 0<x<1，若每列有严格正数，即保证整个闭 y 区间的严格正性。
        valid=low>=0 and all(max(col)>0 for col in zip(*u))
        if valid:
            # 内部分割线另外检验，不能只要求开区间正。
            valid=((ix==0 or min(u[0])>0) and (ix+1==2**dx or min(u[-1])>0))
        if valid:
            records.append(dict(poly=label,x0=ix/2**dx,x1=(ix+1)/2**dx,
                y0=iy/2**dy,y1=(iy+1)/2**dy,d_x=len(u)-1,d_y=len(u[0])-1,
                size=len(u)*len(u[0]),zeros=sum(1 for r in u for v in r if v==0),
                lower=str(low),upper=str(high)))
        elif dx+dy>=maxdepth or high<=0:
            raise ArithmeticError((label,'failure',ix/2**dx,iy/2**dy,dx,dy,float(low),float(high)))
        else:
            dim=0 if dx<dy+4 else 1
            for k,sub in enumerate(split(u,dim)):
                queue.append((sub,2*ix+k,dx+1,iy,dy)if not dim else(sub,ix,dx,2*iy+k,dy+1))
    require(sum((v['x1']-v['x0'])*(v['y1']-v['y0'])for v in records)==1,'coverage')
    return records
def verify():
    rows=[]
    for key,val in polynomials().items():
        m=matrix(val)
        part=prove_m(m,key)
        rows+=part
    return rows
if __name__=='__main__':
    for k,v in polynomials().items():
        t=matrix(v)
        cert=prove_m(t,k)
        print(k,len(t)-1,len(t[0])-1,len(cert),sum(c['size']for c in cert))

def base_bound():
    V,I=base_pair()
    w=6*dt(I,2)+42*dt(I)+105*I-V
    def limit(p):
        # 先转到 Bernstein 基，再以 de Casteljau 精确二分。
        r=[bern(p,p.degree(),Q(0),Q(1))]
        for j in range(4):r=[v for group in r for v in bisect(group)]
        return max(max(map(abs,g))for g in r)
    B={k:limit(dt(I,k))for k in range(2,7)}
    A={k:limit(dt(w,k))for k in range(2,5)}
    def bound(k,j):
        return perm(20,k)*(A[j+2]+B[j+4])+7*perm(20,k+2)*B[j+2]
    total=ALPHA*(2*bound(2,0)+2*bound(1,1)+bound(0,2))
    require(total<1,'independent source DEC')
    return dict(upper_exact=str(total),upper=float(total),max_w=[float(v)for v in A.values()],
                max_I=[float(v) for v in B.values()])

@lru_cache(None)
def evalcoeff(branch,k):
    # 紧支集内用因子分解形式进行浮点求值。
    V,I=base_pair()
    p=V if branch==0 else I
    left=32 if branch==0 else 39
    right=32 if branch==0 else 31
    r=dt(p,k).exquo(Z**(left-k)*Y**(right-k)).mul_ground(Q(1,4**32))
    return np.array(list(map(float,r.all_coeffs()))),left-k,right-k
def bare(x,branch,k):
    a,i,j=evalcoeff(branch,k)
    return 4.**32*x**i*(1-x)**j*np.polyval(a,x)
@lru_cache(None)
def nodes(n):return roots_legendre(n)
def conv(u,pairs,n=52):
    x,w=nodes(n)
    t=np.asarray(u,float)[...,None]
    a,b=np.clip(3.-t,-1.,1.),np.clip(131.-t,-1.,1.)
    h=(b-a)/2
    v=a+h*(1+x)
    f=np.clip((t+v-3.)/128.,0.,1.)
    q=w*h*(1-v*v)**11/(11*float(C))
    return [np.sum(q*bare(f,i,j),axis=-1) for i,j in pairs]
def controls(u):
    # 移动到角向函数 w,I 上，不使用符号证明中的简化多项式。
    v=conv(u,[(0,i)for i in range(3)]+[(1,i) for i in range(5)])
    return [6*v[k+5]+42*v[k+4]+105*v[k+3]-v[k]for k in range(3)]+v[3:]
def endpoint(u,b):
    q,f,g,w,a,c,d,e=controls(u)
    y=1./b
    out=((12*g-72*e)*(1-y**2)+(24*f-480*d)*(1-y**3)+
            (18*q-1620*c)*(1-y**4)-3024*a*(1-y**5)-2520*w*(1-y**6))/sqrt(6)
    def J(v,r):
        q,f,g,w,a,c,d,e=v
        return (24*d-4*f)/r**3+(204*c-6*q)/r**4+672*a/r**5+840*w/r**6
    back=(J([q,f,g,w,a,c,d,e],b)-J(controls(u+2*(b-1.)),1.))*3/sqrt(6)
    return out,back
def integral(u,b,n=42):
    # 沿两段光路用曲率积分。换元 y=1/r 防远距离抽样不足。
    x,w=nodes(n)
    ans=[]
    for outgoing in [True,False]:
        splits=[1/b,1.]
        if not outgoing:
            for cut in [2.,4.,130.,132.]:
                r=b-(cut-u)/2
                if 1<r<b:splits.append(1/r)
            splits+= [1/v for v in [2.,4.,8.,16.,32.,64.] if v<b]
        total=0.
        splits=sorted(set(splits))
        for left,right in zip(splits,splits[1:]):
            dr=(right-left)/2
            y=left+dr*(1+x)
            r=1/y
            t=u+0*r if outgoing else u+2*(b-r)
            g,g1,g2,m,m1,m2,m3,m4=controls(t)
            val=(8*g2-48*m4)*y+(24*g1-480*m3)*y**2+(24*g-2160*m2)*y**3-5040*m1*y**4-5040*m*y**5
            total+=dr*(w@val)*3/sqrt(6)
        ans.append(float(total))
    return ans
def check_links():
    rows=[]
    times=np.array([-10.,0.,2.,20.,40.,50.,62.,67.,78.,84.,106.,124.,132.,145.])
    for b in [1.01,1.2,1.5,2.,4.,8.,12.,32.,68.,100.]:
        out,back=endpoint(times,b)
        require(max(out)<=2.e-13 and max(out+back)<=2.e-13,'independent sign samples')
        for u,f,g in zip(times,out,back):
            a,c=integral(u,b)
            rows.append(dict(b=b,u=u,arrival=u+2*(b-1),outward=f,inward=g,echo=f+g,
                      path_out=a,path_back=c,abs_error=max(abs(f-a),abs(g-c))))
    require(max(r['abs_error']for r in rows)<2.e-9,'independent curvature integral')
    return rows
def radiation(n=104):
    a,w=nodes(n)
    t=np.concatenate([x+(y-x)/2*(a+1) for x,y in [(2,4),(4,130),(130,132)]])
    weights=np.concatenate([w,63*w,w])
    # 剪切 C1=F S+G T，其中 F=sqrt(6) w^(4), G=-sqrt(6) I^(6)。
    v4,v5,i4,i5,i6,i7=conv(t,[(0,4),(0,5),(1,4),(1,5),(1,6),(1,7)],n=64)
    f=sqrt(6)*(6*i6+42*i5+105*i4-v4)
    g=-sqrt(6)*i6
    fp=sqrt(6)*(6*i7+42*i6+105*i5-v5)
    gp=-sqrt(6)*i7
    X=weights@fp**2
    Y=weights@gp**2
    H=weights@(fp*gp)
    area=weights@(f*gp)
    require(abs(area+weights@(g*fp))<1.e-14,'independent area')
    energy=2/15*X+8/45*Y
    require(energy>0,'genuine radiating solution')
    return dict(X=X,Y=Y,cross=H,area=area,energy_coefficient=energy)



def periodic_bound(d=8):
    # 实际时间间隔 d；一个周期的无量纲变量 zeta in [0,1]。
    base=4**N*Z**30*Y**28
    a,j,j1=data()
    def mean(p):return (p*base).integrate().eval(1)
    omega=mean(sum(a))
    require(T%d==0,'integer spacing')
    count=T//d
    def spread(p):
        u=p*base
        return sum(u.compose(Z.mul_ground(Q(1,count))+Q(k,count))
                   for k in range(count)).mul_ground(Q(1,count))-mean(p)
    def sup(p):
        if p.is_zero:return Q(0)
        return max(abs(r)for r in bern(p,p.degree(),Q(0),Q(1)))
    def err(p):return sup(spread(p))
    require(all(mean(t)>=0 for t in a) and omega>0,'normalization')
    require(all(mean(t)==3*mean(q)for t,q in zip(a,j)),'equal mean')
    ae=sum(i*err(a[i])for i in range(2,7))/omega
    je=3*sum(i*err(j[i])for i in range(3,7))/omega
    q=spread(j1)
    E=sup(q)
    Ed=sup(q.diff().mul_ground(Q(1,d)))
    ep=12*max(E,Ed)/omega
    bound=(ae+je+ep)/2
    if d==8:require(max(ae,bound)<Q(24,10**10),'relative train bound')
    g=(ONE-Z**2)**11
    cut=g.integrate()
    norm=(cut.eval(1)-cut.eval(-1))/(11*C)
    meaninfty=-float(omega*norm)/sqrt(6)
    mean4=-float(sum(mean(a[i])*(1-Q(1,4**i))for i in range(2,7))*norm)/sqrt(6)
    return dict(spacing=d,overlap=count,single_weight='1/'+str(count),omega=float(omega),
              slice_scale=float(norm),mean_light_infty=meaninfty,mean_light_at_4=mean4,
              A4=float(mean(a[4])),A6=float(mean(a[6])),
              rel_out=float(ae),j_spatial=float(je),j_temporal=float(ep),
              rel_echo=float(bound),upper_out=str(ae),upper_echo=str(bound))

def plot_data():
    # b=4。将单个脉冲平移后直接相加以保留瞬时干涉。
    u=np.arange(-10.,391.,.125)
    a,b=endpoint(u,4.)
    n=len(u)
    j=np.arange(n)[:,None]-np.arange(32)*64
    p=(a[j.clip(0,n-1)]*(j>=0)).sum(axis=1)/16
    q=(b[j.clip(0,n-1)]*(j>=0)).sum(axis=1)/16
    return [dict(u=t,single=out,echo_single=out+back,train=up,echo_train=up+down)
              for t,out,back,up,down in zip(u,a,b,p,q)]
def run(units):
    rows=verify()
    dec=base_bound()
    checks=check_links()
    light=plot_data()
    period=periodic_bound()
    rad=radiation()
    alternate=radiation(120)
    require(max(abs(float(rad[k]/alternate[k])-1)for k in rad)<1.e-9,'radiation convergence')
    j=period['mean_light_at_4']
    p=max(abs(v['train']/j-1)for v in light if 124<=v['u']<=258)
    q=max(abs(v['echo_train']/(2*j)-1)for v in light if 124<=v['u']<=252)
    require(p<period['rel_out'] and q<period['rel_echo'],'flat section')
    eps=units['epsilon']
    r=units['R_m']
    cs=units['c']
    V,I=base_pair()
    report=dict(segment=segment_example(),source=dec,radiation=rad,period=period,
       max_abs_difference=max(v['abs_error']for v in checks),
       polynomial_checks={k:dict(rectangles=sum(1 for t in rows if t['poly']==k),
          coefficients=sum(t['size']for t in rows if t['poly']==k),
          zeros=sum(t['zeros']for t in rows if t['poly']==k))for k in ('out','near','far')},
       at_4ly_seconds=period['mean_light_infty']*eps*r/cs,
       single_energy_J=rad['energy_coefficient']*eps**2*r*cs**4/units['G'],
       at_4_echo_seconds=period['mean_light_at_4']*2*eps*r/cs,
       stable_out_duration_s=134*r/cs,stable_4_echo_duration_s=128*r/cs,
       observed_out_error=p,observed_echo_error=q)
    return report,rows,checks,light


def segment_example():
    # u=75，所有切片均位于多项式内部，逐项精确积分。
    V,I=base_pair()
    w=6*dt(I,2)+42*dt(I)+105*I-V
    def val(poly,k):
        p=dt(poly,k).compose((Z+72).mul_ground(Q(1,128)))
        h=(p*(ONE-Z**2)**11).integrate()
        return (h.eval(1)-h.eval(-1))/(11*C)
    q,f,g=[val(w,k)for k in range(3)]
    h,i,j,k,l=[val(I,a)for a in range(5)]
    def end(r):
        return ((72*l-12*g)/r**2+(480*k-24*f)/r**3+(1620*j-18*q)/r**4+
                3024*i/r**5+2520*h/r**6)
    s=end(16)-end(8)
    require(s>0,'positive subsegment delay')
    v=float(s)/sqrt(6)
    link=float((endpoint(np.array([75.]),16.)[0]-endpoint(np.array([75.]),8.)[0])[0])
    require(abs(v-link)<1.e-12,'subsegment')
    return dict(u=75,emitter=8,receiver=16,L_times_sqrt6_exact=str(s),
                segment=v,surface_to_8=float(end(8)-end(1))/sqrt(6),
                surface_to_16=float(end(16)-end(1))/sqrt(6))
