"""Independent numerical checks of the analytic supplement.
The patch integrals start with the three-dimensional matter tensor. The
D-pulse check reuses only main-paper metric functions and a comparison CSV.
"""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import csv,json,sys,math
import numpy as np
from scipy.special import roots_legendre,betainc
HERE=Path(__file__).resolve().parent
MAIN=HERE.parent.parent
sys.path.insert(0,str(MAIN/'reproduction'))
import geometry as geom
@lru_cache(None)
def unit(n):
    z,w=roots_legendre(n)
    return (z+1)/2,w/2
def tidal(u,n):
    # Inner integral in v is split at v=y and v=2L-y.
    q,w=unit(n)
    l=3.
    y=(l*q)[:,None]
    result=np.zeros_like(q)
    for a,b in ((0*y,y),(y,2*l-y),(2*l-y,2*l+0*y)):
        v=a+(b-a)*q
        weight=np.minimum(np.minimum(v,2*l-v),y)
        result+=((b-a)*weight*geom.curvature(u+v,y+1))@w
    return l*(w@result)
def boundary(u,n):
    q,w=unit(n)
    l=3.
    y=l*q
    first=geom.metric(np.asarray(u),1+y)[2]+geom.metric(np.asarray(u+2*l),1+y)[2]
    r=-l*(w@first)/2
    for sign in (1,-1):
        t=u+(y if sign==1 else 2*l-y)
        h,j,p=geom.metric(t,1+y)
        near=geom.metric(t,np.asarray(1.))[0]
        far=geom.metric(t,np.asarray(4.))[1]
        V=geom.metric_primitive(t,np.asarray(4.),5)
        grad=(6*V(2,3)-2*V(4,1))/math.sqrt(6)
        r+=l*(w@(h+2*sign*j+p-near-2*sign*far-y*grad))/2
    return float(r)
def pulses():
    with (MAIN/'results'/'witness.csv').open(encoding='utf8',newline='') as f:
        data=list(csv.DictReader(f))
    ans={}
    for n in (22,36):
        rows=[]
        for item in data:
            u=float(item['u'])
            ref=float(item['near_E'])
            r=float(tidal(u,n))
            b=boundary(u,n)
            rows.append([u,ref,r,b])
        times,r0,r1,r2=np.array(rows).T
        err=np.max(np.abs([r1-r0,r2-r0,r2-r1]),axis=1)
        if len(rows)!=10 or not max(err)<2e-10:raise ArithmeticError(('D',n,err))
        ans[n]={'u_ref_tidal_boundary':rows,'max_abs_errors':list(map(float,err))}
    return ans
class Patch:
    """Cylindrical volume integration, reported per beta eta.
    Azimuth drops out by symmetry. z and q are the axial coordinate and the
    squared transverse radius in units of the patch radius.
    """
    def __init__(self,h,gap,n):
        self.h=h
        self.A=gap+2*h
        self.B=self.A+3
        t,w=unit(n)
        z=2*t[:,None]-1
        q=(1-z*z)*t[None,:]
        base=1-z*z-q
        # d3x = pi dz d(r_perp^2); divide by N6=pi*4096/45045.
        W=2*w[:,None]*w[None,:]*(1-z*z)*(45045/4096)
        self.z,self.q=z,q
        self.f=W*base**8
        self.fz=-16*z*W*base**7
        self.fzz=W*(224*z*z*base**6-16*base**7)
        self.area=float(np.sum(self.f))
        if not abs(self.area-224/323)<1e-13:raise ArithmeticError('patch normalization')
        self.ramp=t
        self.mass=w*2772*t**5*(1-t)**5
    def obs(self,r):
        z=r/self.h-self.z
        d=np.sqrt(z*z+self.q)
        return self.h*d,z/d
    def F(self,r):
        d,nu=self.obs(r)
        return 2*np.sum(self.fzz/d),-2*np.sum(nu*self.fzz/d**2)
    def xi(self,t,r):
        d,nu=self.obs(r)
        e=self.h/d
        s=(t-d-2)/self.h
        if s.min()<1 or t>24:raise ValueError('plateau')
        # Integrate the ramp derivative first. The first and second time
        # primitives G_1,G_2 follow without using the known moments.
        b=s[...,None]-self.ramp
        G1=b@self.mass
        G2=(b*b)@self.mass/2
        mixed=-4*e*self.fz
        grad=-nu*(e**2*(self.fzz*G2+self.f)+e*self.fzz*G1)
        return float(np.sum(mixed+grad))
    def optics(self):
        A,B=self.A,self.B
        x,w=unit(20)
        lo=A
        J=0.
        while lo<B:
            hi=min(2*lo,B)
            J+=(hi-lo)*(w@np.array([self.F(v)[0] for v in lo+(hi-lo)*x]))
            lo=hi
        F0=self.F(A)[0]
        free=2*J-3*F0+2*self.xi(13,B)-self.xi(10,A)-self.xi(16,A)
        def sep(s):return J/2+self.xi(s,B)-self.xi(s,A)
        fixed=free-sep(10)-sep(16)
        lag=free-sep(9)-sep(15)
        bound=J-3*F0-4.5*self.F(B)[1]
        return np.array([fixed,free,lag,bound])/self.area
    def late_volume(self,lag,order):
        # The switch begins 'lag' before reception. Integrate each volume
        # element along the returning ray. Split the ray at retarded times
        # W=0 and W=1, so there is no endpoint extrapolation of the ramp.
        h,A=self.h,self.A
        da,nu=self.obs(A)
        if np.min(lag-da)<h or lag>1:raise ArithmeticError('switch window')
        def limit(d):
            return (d*d-da*da)/(2*(d+A-h*self.z))
        cut=limit(lag-h)
        end=limit(lag)
        ray=0.
        for x,w in zip(*unit(order)):
            v=x*cut
            r=np.sqrt((v+A-h*self.z)**2+h*h*self.q)
            ray+=w*np.sum(cut*2*self.fzz/r)
            v=cut+x*(end-cut)
            r=np.sqrt((v+A-h*self.z)**2+h*h*self.q)
            u=np.clip((lag-v-r)/h,0.,1.)
            g=betainc(6,6,u)
            g1=2772*u**5*(1-u)**5
            g2=13860*u**4*(1-u)**4*(1-2*u)
            ray+=w*np.sum((end-cut)*2*(self.fzz*g-2*self.fz*g1+self.f*g2)/r)
        clock=-np.sum((h/da)*self.fzz*((lag-da)/h-0.5))
        shift=self.xi(2+lag,A)
        return np.array([ray,clock,-shift,ray+clock-shift])/self.area
def checks_late(order):
    from scaling import late
    rows=[]
    for power in (3,4,5,6):
        h=Q(1,2**power)
        for g in (0,1):
            A=(2+g)*h
            p=Patch(float(h),float(h*g),42)
            for lag in (6*h,Q(1)):
                x=p.late_volume(float(lag),order)
                w=lag-A-h/2
                ref=np.array(list(map(float,(2*h*h/A**2,-2*h*h*(1/A**2+w/A**3),late(h,g*h,lag)))))
                rel=np.abs(x[[0,1,3]]/ref-1)
                if not max(rel)<1e-8:raise ArithmeticError(('blind',power,g,lag,rel))
                rows.append([g,power,float(lag),*map(float,x),*map(float,rel)])
    return {'gap_factor_power_lag_ray_clock_shift_total_three_errors':rows,
            'maximum_relative':list(map(float,np.max(np.array(rows)[:,-3:],axis=0)))}
def cone_checks():
    # Compute both fluxes independently on a non-static patch. The Jacobian
    # of the (distance,z) variables is 2 pi D, i.e. the azimuth is integrated.
    x,w=unit(24)
    xc=x[:,None]
    eta=1/512
    readings=[]
    for R in (2.,3.,5.):
        for shift in (-0.125,0.375,0.875):
            t=R+shift
            for sign in (-1,1):
                for cut in (-.75,-.25,.125,.5,1.):
                    q=R+cut
                    edges=sorted(set([R-1,q]+[v for v in (t,t-1) if R-1<v<q]))
                    out=np.zeros(3)
                    for left,right in zip(edges[:-1],edges[1:]):
                        d=left+xc*(right-left)
                        lo=R-d
                        width=(1-lo**2)/(2*R)
                        z=lo+width*x
                        base=(1-lo**2)*(1-x)  # 1 + R^2 - 2Rz - d^2 = 1 - |source|^2
                        W=2*d*(right-left)*width*w[:,None]*w[None,:]*(45045/4096)
                        def current(s):
                            u=np.clip(s,0.,1.)
                            g=betainc(6,6,u)
                            g1=2772*u**5*(1-u)**5
                            g2=13860*u**4*(1-u)**4*(1-2*u)
                            rho=base**6+eta*(224*z*z*base**6-16*base**7)*g
                            j=eta*16*z*base**7*g1
                            p=eta*base**8*g2
                            return rho-sign*j, j-sign*p,rho
                        jt,jz,rho=current(t-d)
                        j0,_,r0=current(t-q)
                        flux=jt-(R-z)/d*jz
                        if (flux < -1e-12).any():raise ArithmeticError('causal flux')
                        out+=np.array([np.sum(W*flux),np.sum(W*j0),np.sum(W*r0)])
                    if cut==1 and abs(out[1]-1)>1e-10:raise ArithmeticError('total current')
                    if not 0<=out[0]<=2*out[2]+1e-12:raise ArithmeticError('partial cone bound')
                    readings.append([R,shift,sign,cut,*map(float,out)])
    err=max(abs(r[4]-r[5]) for r in readings)
    if not err<1e-10:raise ArithmeticError(('flux',err))
    return {'rows':len(readings),'max_abs_difference':err,
            'distance_timeoffset_sign_cutoff_cone_slice_mass':readings}

def patches():
    from scaling import cluster
    ans={}
    for n in (24,42):
        rows=[]
        for g in (0,1):
            for power in (3,4,6,8):
                h=Q(1,2**power)
                patch=Patch(float(h),float(g*h),n)
                trial=patch.optics()
                ref=np.array(list(map(float,cluster(h,g*h))))
                ref=np.r_[ref,ref[0]]
                rel=np.abs(trial/ref-1)
                rows.append({'gap_over_lambda':g,'power':power,'relative_errors':list(map(float,rel))})
        err=np.max([s['relative_errors'] for s in rows],axis=0)
        if not max(err)<2e-8:raise ArithmeticError(('patches',n,err))
        ans[n]={'tests':rows,'max_relative_errors':list(map(float,err))}
    return ans
def run(folder):
    a=pulses()
    print('D check, absolute errors',a[36]['max_abs_errors'])
    b=patches()
    print('Matter volumes, relative errors',b[42]['max_relative_errors'])
    c=checks_late(52)
    c["order28_relative"]=checks_late(28)["maximum_relative"]
    d=cone_checks()
    print('Late-switch volume relative errors',c['maximum_relative'])
    print('Flux on',d['rows'],'cones, max absolute error',d['max_abs_difference'])
    data={'D_pulse':a,'source_volume':b,'late':c,'cone':d}
    (folder/'numeric.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n',encoding='utf8')
    return data
