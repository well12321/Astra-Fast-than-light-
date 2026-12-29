"""从表面发射并由同一只钟记录回波。外部目标为共动自由反射器。
两条光线都在源外。负号表示相对于不开机时的同一发射钟读数更早。
"""
import numpy as np
from scipy.special import roots_legendre
from math import sqrt
from source_model import Q,require,convolution,EDGES,integrate,P,LAM
from sign_full import univariate
from one_way import Wj,radial
def prove():
    rows=[]
    for j,w in enumerate(convolution()):
        h=w.integrate()
        h=h-h.eval(EDGES[j])+integrate([t if k<j else P(0) for k,t in enumerate(convolution())])
        for l in [Q(2,125),Q(1,4)]:
            k=204*l*w.diff()+(672*l-6)*w+840*l*h
            b=24*l*w.diff((w.gens[0],2))-4*w.diff()+k
            d=b.diff()+b.mul_ground(Q(2,3))
            # 利用多项式系数关于 lambda 仿射，只须检验端点。
            for name,poly in [('K',k),('B1',b),('growth',d)]:
                co=univariate(poly,j)
                require(min(co)>=0 and co[-1]>0 and (not j or co[0]>0),'radar sign')
                rows.append(dict(u_start=EDGES[j]+5,lam=str(l),quantity=name,
                       coefficients=len(co),zeros=sum(1 for x in co if x==0),minimum=str(min(co)),
                       left=str(co[0]),right=str(co[-1]),maximum=str(max(co))))
    # e<11/4；e^4<64，故 4<3 ln 4。
    require(Q(1)+1+Q(1,2)+Q(1,6)+Q(1,24)*Q(5,4)<Q(11,4)
             and Q(11,4)**4<64,'log inequality')
    return rows

def inbound_primitive(u,r,l):
    I,w,g,h=[Wj(u,k,0) for k in range(-1,3)]
    return 3/sqrt(6)*((-4*g+24*l*h)/r**3+(-6*w+204*l*g)/r**4+672*l*w/r**5+840*l*I/r**6)

def inbound(u,b,l=float(LAM)):
    # u 在反射位置等于去程发射的延迟时；返程末端的延迟时多出 2(b-1)。
    return inbound_primitive(u,b,l)-inbound_primitive(u+2*(b-1.),1.,l)

def kernel(t,r,l):
    i,p,f,g,h=[Wj(t,k,0)for k in range(-1,4)]
    return 3/sqrt(6)*((8*g-48*l*h)/r**3+(24*f-480*l*g)/r**4+
            (24*p-2160*l*f)/r**5-5040*l*p/r**6-5040*l*i/r**7)

def direct(u,b,l,order,forward=False):
    # r 换元为 1/r。将所有分段连接点纳入积分区间。
    x,w=roots_legendre(order)
    lower=1/b
    if forward:
        edges=[lower,1.]
    else:
        edges=sorted(set([lower,1.]+[1/r for s in [2.,4.,6.,8.] if 1.<(r:=b-(s-u)/2)<b]))
    ans=0.
    for a,c in zip(edges,edges[1:]):
        r=2/((c-a)*x+c+a)
        t=u+0*r if forward else u+2*(b-r)
        ans+=(c-a)/2*(w@(kernel(t,r,l)*r*r))
    return float(ans)

def test():
    cert=prove()
    rows=[]
    times=np.array([-1.,.75,1.875,2.5,3.125,4.,4.222,4.75,5.,5.3,6.25,7.5,8.,10.])
    for l in [.01629033129708,.125,.25]:
        for b in [1.125,1.5,2.,3.,4.,8.,32.]:
            f=radial(times,1.,b,-l/float(LAM))
            g=inbound(times,b,l)
            require(max(f)<1.e-11 and max(g)<1.e-11,'two directions sign')
            for i,u in enumerate(times):
                fd=direct(u,b,l,32,True)
                gd=direct(u,b,l,40,False)
                rows.append(dict(lam=l,b=b,u=u,arrival_u=u+2*(b-1),
                    outward=f[i],inward=g[i],echo=f[i]+g[i],out_integrated=fd,
                    in_integrated=gd,max_abs_difference=max(abs(f[i]-fd),abs(g[i]-gd))))
    require(max(t['max_abs_difference']for t in rows)<1.e-9,'independent radar integration')
    curves=[]
    t=np.linspace(-1.,10.,1101)
    for b in [1.5,2.,4.,16.]:
        for l in [0.,.01629033129708,.125]:
            f=radial(t,1.,b,-l/float(LAM))
            g=inbound(t,b,l)
            for u,a,c in zip(t,f,g):
                curves.append(dict(lam=l,b=b,u=u,outward=a,inward=c,echo=a+c))
    return cert,rows,curves
if __name__=='__main__':
    c,z,r=test()
    print(len(c),len(z),len(r),max(t['max_abs_difference']for t in z))
    print([t for t in z if t['lam']==.125 and t['b']==4. and t['u']==5.])
