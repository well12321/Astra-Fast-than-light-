"""Evaluation of the retarded volume integral of T, including its stresses.
No contracted exterior kernels or convolved temporal polynomials are used in
the calculation. The endpoint CSVs are opened for comparison only.
"""
from pathlib import Path
import sys,os,csv,json
from functools import lru_cache
from math import comb,perm,sqrt
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.special import roots_legendre
C0=4096/45045

@lru_cache(None)
def gauss(n):return roots_legendre(n)

def time_power(z,p,q,scale,order):
    """Differentiate using the product rule, before any spatial integral."""
    return 4.**32/scale/128.**order*sum(
        comb(order,h)*perm(p,h)*perm(q,order-h)*(-1.)**(order-h)*
        z**(p-h)*(1-z)**(q-order+h) for h in range(order+1))

def matter_integral(eta,r,order=52,order_xi=12,kind='X'):
    # r is the observer radius. eta=t-r. The angular variable is changed
    # to w = r - |x-x'|. xi=|x'|^2, z is the source axial coordinate.
    # d^3x'/|x-x'|=pi/r dxi dw,  w^2<xi<1.
    # Derivatives of h at fixed t act on r^-1, z and eta. No boundary
    # terms appear when the pulse is clipped, due to its endpoint zeros.
    eta,r=np.broadcast_arrays(np.asarray(eta,dtype=float),np.asarray(r,dtype=float))
    shape=eta.shape
    l=np.maximum(-1.,3.-eta.ravel()[:,None])
    h=np.minimum(1.,131.-eta.ravel()[:,None])
    dx=np.maximum(0.,h-l)
    r=r.reshape(-1,1)
    if np.any(r<1.):raise ValueError('observations must be outside the matter')
    x,wx=gauss(order)
    v,wv=gauss(order_xi)
    w=l+(x+1.)*dx/2.
    w=np.where(dx>0,w,0.)
    time=np.clip((eta.reshape(-1,1)+w-3.)/128.,0.,1.)
    xi=w[...,None]**2+((1-w**2)/2)[...,None]*(1+v)
    Z=w[...,None]+(xi-w[...,None]**2)/(2*r[...,None])
    zp=-(Z-w[...,None])/r[...,None]
    zpp=-2*zp/r[...,None]
    H=3*Z**2-xi
    # g_j = d_xi^j g. The trace-free Hessian is L=-d11-d22+2d33.
    g=[(-1)**j*perm(10,j)*(1-xi)**(10-j) for j in range(5)]
    # Entries are f, f_z, f_zz for differentiation at fixed xi.
    Lg=(4*H*g[2],24*Z*g[2],24*g[2])
    Lgzz=(16*g[2]+(88*Z**2-8*xi)*g[3]+16*H*Z**2*g[4],
           176*Z*g[3]+16*(12*Z**3-2*xi*Z)*g[4],
           176*g[3]+16*(36*Z**2-2*xi)*g[4])
    gz=(2*Z*g[1],2*g[1])
    gzzz=(12*Z*g[2]+8*Z**3*g[3],12*g[2]+24*Z**2*g[3])
    gzz=2*g[1]+4*Z**2*g[2]
    shift={'X':0,'K':2,'metric':0}[kind]
    I=[time_power(time,39,31,210,i) for i in range(7+shift)]
    # psi=(g U'' - 7 g_zz I'') and U=w+I''. The motion is compact.
    U=[7*I[i+2]+42*I[i+1]+105*I[i]-time_power(time,32,32,1,i) for i in range(5+shift)]
    def avg(f):return f@wv
    def field(f,jets,d0,k):
        # r * (d/dr)^k [ f(xi,z) F(eta+w)/r ] at fixed coordinate time.
        F=jets[d0]
        if k==0:return avg(f[0])*F
        if k==1:return avg(f[1]*zp)*F-avg(f[0])*(F/r+jets[d0+1])
        Ft=jets[d0+1]
        return (avg(f[2]*zp*zp+f[1]*(zpp-2*zp/r[...,None]))*F-
                2*avg(f[1]*zp)*Ft+avg(f[0])*(jets[d0+2]+2*Ft/r+2*F/(r*r)))
    def metric00(k):
        j=shift+2-k
        return .5*(field(Lg,U,j,k)-7*field(Lgzz,I,j,k))
    def metric03(k):
        j=shift+3-k
        return 2*(field(gz,U,j,k)-7*field(gzzz,I,j,k))
    H33=metric00(0)+2*(avg(g[0])*U[4+shift]-7*avg(gzz)*I[4+shift])
    def total(f):
        return ((f*(1-w*w))@wx*dx[:,0]/(r[:,0]*C0*sqrt(6))).reshape(shape)
    if kind=='metric':return tuple(map(total,(metric00(0),metric03(0),H33)))
    ans=total(.5*metric00(2)-metric03(1)+.5*H33)
    return ans if kind=='X' else -ans

def reading(t,n):
    # The two optical integrals and three spacelike segments are computed
    # from the 3D tensor. Do not substitute the primitives of the paper.
    v,q=gauss(40)
    y=(1.+v)*1.5
    def seg(u,slope):
        return float(1.5*(matter_integral(u+slope*y,1+y,order=n)@q))
    O=seg(t,0)
    E=O+seg(t+6,-2)
    B,B1,B2=[seg(t+j,-1) for j in (0,3,6)]
    return dict(free_O=O,free_E=E,B=B,near_O=O-B,near_E=E-B-B2,
                far_O=O-B1,far_E=E-2*B1)
def check(out):
    times=[40,50,55,61,64,67,70,78,87,92]
    tests={n:[reading(u,n) for u in times] for n in (52,64)}
    # Include full and truncated time slices near both support edges, as
    # well as the exterior limit r=1. Diagnostics use mixed absolute scales.
    eta,r=np.meshgrid([1.,2.,2.5,3.5,4.,40.,55.,67.,77.,95.,130.,130.5,131.5,132.,133.],
                      [1.,1.2,1.75,3.,4.,20.])
    raw=tuple(matter_integral(eta,r,kind=kind) for kind in ('X','K'))
    H=matter_integral(eta[:,4:11],r[:,4:11],kind='metric')
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from arm import radial
    from geometry import metric
    diff=[]
    for j,arr in enumerate(raw):
        val=(-1)**j*np.sum(radial(eta,2*j)/r[...,None]**np.arange(3,8),axis=-1)
        diff.append(float(abs(arr-val).max()))
    m=metric(eta[:,4:11]+r[:,4:11]-1,r[:,4:11])
    diffh=float(max(np.max(abs(a-b)) for a,b in zip(H,m)))
    with (out/'witness.csv').open(encoding='utf8',newline='') as f: rows=list(csv.DictReader(f))
    if times!=[int(r['u']) for r in rows]:raise ValueError('witness order')
    ret=dict(time_samples=times,number_of_field_points=eta.size,
             h_interior_points=H[0].size,X_max_error=diff[0],K_max_error=diff[1],
             metric_max_error=diffh,max_clock_and_range_error={str(n):max(
                 abs(y-float(r[k])) for v,r in zip(values,rows) for k,y in v.items())
                 for n,values in tests.items()})
    print('Direct 3D source integration:',ret,flush=True)
    if not max(*diff,diffh,*ret['max_clock_and_range_error'].values())<1e-10:
        raise ArithmeticError('source integral disagrees with exterior calculation')
    (out/'volume_checks.json').write_text(json.dumps(ret,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return ret
if __name__=='__main__':check(Path(sys.argv[1]))
