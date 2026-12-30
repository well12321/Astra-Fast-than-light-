"""Check the radial Laplace integrals by solving the transformed mechanical
boundary value problem. Inputs are numerical time-domain fields, never the
closed-form Laplace kernels or beta-transform expressions.
"""
from pathlib import Path
from fractions import Fraction
import sys,json,math
sys.path.insert(0,str(Path(__file__).resolve().parent))
from arm import np,radial,roots_legendre,LIGHT
from scipy.integrate import solve_bvp
from certify import require
L=3.
def time(z):
    t,w=roots_legendre(74)
    r=t*65.+67.
    return ((w*65.*np.exp(-z*r))@radial(r))

def field(z,damp,precision,loads):
    # Normalized unknowns = lam*d/338 and e/338. Equilibrium gives
    # d_y=e-Xhat and e_y= z^2*d/m(z).
    nu0=5000./LIGHT
    tau=L/nu0
    dif=((6500./LIGHT)**2-nu0**2) if damp else 0.
    m=nu0**2+dif*tau*z/(1.+tau*z)
    lap=time(z)
    def X(x):
        return np.exp(-z*x)*((1.+x[:,None])**(-np.arange(3,8))@lap)
    lam=z/math.sqrt(m)
    def eq(x,Y):return lam*np.array([Y[1]-X(x)/338., Y[0]])
    def bc(left,right):return np.array([left[1]-loads[0]*lam*left[0],right[1]+loads[1]*lam*right[0]])
    mesh=np.linspace(0,L,81)
    sol=solve_bvp(eq,bc,mesh,np.zeros((2,mesh.size)),tol=precision,max_nodes=30000)
    require(sol.success,'transformed boundary-value solver')
    p,q=sol.y[0,[0,-1]]*(338./lam)
    t,w=roots_legendre(64)
    y=L/2*(1+t)
    a=L/2*float(w@(np.exp(z*y)*X(y)))
    b=L/2*float(w@(np.exp(z*(2*L-y))*X(y)))
    c=math.exp(z*L)
    O=a+c*q-p
    E=a+b+2*c*q-(1+c*c)*p
    return {k:float(-math.exp(-4*z)*v) for k,v in zip(('O','E'),(O,E))}

def verify(out):
    intervals=json.loads((out/'laplace_bounds.json').read_text(encoding='utf8'))
    den=int(intervals['interval_scale'])
    result={}
    for name in ('elastic','standard_linear_solid','elastic_loaded','standard_linear_solid_loaded'):
        damp=name.startswith('standard')
        examples=intervals[name]
        z=float(Fraction(examples['z']))
        loads=examples['end_mass_lengths']
        pos={}
        for x,key in ((z,'z'),(2*z,'2z')):
            fine=field(x,damp,2.e-10,loads)
            coarse=field(x,damp,1.e-8,loads)
            err=max(abs(fine[k]-coarse[k]) for k in fine)
            require(err<1e-6,'elastic BVP convergence')
            for k,v in fine.items():
                lo,hi=(int(t)/den for t in examples[k]['negative_transform_at_'+key])
                require(lo<v<hi,'BVP not inside exact Laplace interval')
            pos[key]=dict(values=fine,tolerance_difference=err)
        result[name]=pos
    print('Independent BVP route inside all sixteen transform intervals.',result,flush=True)
    (out/'laplace_bvp.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return result
if __name__=='__main__':verify(Path(sys.argv[1]))
