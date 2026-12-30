"""Check the low-frequency end inertia formulas with rational arithmetic.
Expand the two hyperbolic ratios first, independently of the Robin solution
for the leading polynomial in Appendix C. Avoid the small-z cancellations
that occur in direct numerical transforms.
"""
import sys,json
from fractions import Fraction as Q
from pathlib import Path
from math import comb,sqrt
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify import require
from passive import beta_moment,NU0

def coefficients(L,a,b,y,v):
    L,a,b,y,v=map(Q,(L,a,b,y,v))
    W=L+a+b
    w2=L**3/6+(a+b)*L**2/2+a*b*L
    def ratio(x,r):
        base=(x+r)/W
        quadratic=(x**3/6+r*x*x/2-base*w2)/W
        return base,quadratic
    p,p2=ratio(L-y,b)
    q,q2=ratio(y,a)
    require(p+q==1,'unity at zero frequency')
    o=y-L*q
    e=(y*y+(2*L-y)**2)/2-2*L*L*p-L*L*q-2*(p2+q2)/(v*v)
    c=1/(v*v)-1
    g=c*y*(L-y)+L*((2+c)*a*(L-y+b)+c*b*(y+a))/W
    f=((a+b)*y-a*L)/W
    require(o==f and e==g,('Taylor coefficients across mechanical loads',L,a,b,y,v,o-f,e-g))
    if v<1 and 0<y<L:require(g>0,'positive interior curvature weight')
    return f,g

def moments():
    # Integrals of y^j sqrt(6) A(y) on the example arm, j=0,1,2.
    V=beta_moment(32,32,0)
    I=beta_moment(39,31,0)
    def integral(j,p):
        return sum((-1)**(j-k)*comb(j,k)*(Q(4)**(k-p+1)-1)/(k-p+1)
                   for k in range(j+1))
    return [72*(105*I-V)*integral(j,5)-15120*I*integral(j,7) for j in range(3)]

def check(out):
    count=0
    for L in map(Q,(1,3,9)):
        for a in (0,L/3,L,11*L):
            for b in (0,L/3,L,13*L):
                for x in (0,L/4,L/2,L):
                    for v in (NU0,Q(1,256),Q(4,5),Q(1)):
                        coefficients(L,a,b,x,v)
                        count+=1
    m0,m1,m2=moments()
    J=m2-3*m1
    c=1/NU0**2-1
    def examples(a,b):
        M=a+3+b
        f=((a+b)*m1-3*a*m0)/M
        g=-c*J+3*((2+c)*a*((3+b)*m0-m1)+c*b*(m1+a*m0))/M
        require(g<0,'loaded transform sign')
        return {'O_over_z':float(f)/sqrt(6),'E_over_z2':float(g)/sqrt(6),
                'scaled_O_exact':str(f),'scaled_E_exact':str(g)}
    cases={str(a)+'_'+str(b):examples(a,b) for a in (0,3) for b in (0,3)}
    require(cases['0_0']['O_over_z']==0 and cases['3_3']['O_over_z']>0
            and cases['0_3']['O_over_z']<0,'one-way leading orders')
    data=dict(rational_checks=count,example_mass_lengths=cases)
    print('Low-frequency loaded-end comparisons:',count,flush=True)
    (out/'endpoint_limits.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n',encoding='utf8')
    return data
if __name__=='__main__':check(Path(sys.argv[1]))
