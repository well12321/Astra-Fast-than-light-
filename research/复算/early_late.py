"""短时间窗、无净一阶残留的双脉冲、光线与趋光试粒子的比较。"""
import numpy as np
from math import sqrt
import window as win
from source_model import Q,require,LAM
from one_way import center,edge,radial
def measure():
    values,rows=win.test()
    def bound(v,n):
        if v>=0 and n<=0:return False
        if v<=0 and n>0:return True
        return v**2<6*n*n if v>=0 else v**2>6*n*n
    # 有理数上、下界作纯整数不等式比较。中心和外表面的归一化不同。
    selected=[(0,1,-1,10,-160,-38),(0,1,1,10,3,148),
             (0,0,-1,10,-408,-56),(0,0,1,10,39,406),
             (1,1,-1,10,-85,-65),(1,1,1,10,97,129),
             (1,0,1,20,-67,-1)]
    cert=[]
    for i,ship,sg,d,m,n in selected:
        cf=win.coeffs(i,sg,ship)
        l,h=win.enclosure(cf,Q(1,d),ns=4)
        require(bound(h,n) and bound(-l,-m),'exact sign bound')
        cert.append(dict(shape='AB'[i],emitter='center'if ship else 'surface',sign=sg,
            delta_u=1/d,lower=m,upper=n,bernstein_min_times_sqrt6=str(l),bernstein_max_times_sqrt6=str(h)))
    return values,rows,cert

def hold(data):
    # 第二个脉冲把整个势取反，σ 不变。两次能量相等，读数平台等于端点位移。
    centered=data['late_pair_coefficient']/2.
    u=np.linspace(0.,26.,1301)
    delay=14.
    rows=[]
    for b in [2.,4.,16.]:
        def front(t):
            zz=edge(t,b,1,0)
            return np.stack([zz+center(t,1),radial(t,1.,b,-1,0)],axis=1)
        lhs=front(u)
        rhs=front(u-delay)
        residual=lhs-rhs
        mask=(u>8)&(u<2+delay)
        pred=-centered*np.array([b**-6,1-b**-6])
        require(np.max(abs(residual[mask]-pred))<1.e-11,'plateau')
        require(np.max(abs(residual[u>delay+8]))<1.e-11,'recovery')
        # 模拟等时叠加的一串 B 脉冲。用多项式的高斯积分核对伸缩恒等式。
        from scipy.special import roots_legendre
        v,w=roots_legendre(40)
        vals=np.array([2.5,4.95,6.1,9.,12.,15.,18.,21.5,23.])
        full=np.zeros_like(vals)
        for lo in [2.,4.,6.]:
            a=np.clip(vals-delay,lo,lo+2)
            h=(np.clip(vals,lo,lo+2)-a)/2
            t=a[:,None]+h[:,None]*(v+1)
            full+=h*(radial(t,1.,b,-1,1)@w)
        require(max(abs(full*4-front(vals)[:,1]+front(vals-delay)[:,1]))<2.e-9,'B train identity')
        for j,t in enumerate(u):
            rows.append(dict(u=t,delay=delay,r_B=b,center_plus_first=lhs[j,0],
                     center_plus_pair=residual[j,0],surface_minus_first=lhs[j,1],
                     surface_minus_pair=residual[j,1]))
    return rows

def flight(data,units):
    # 固定 b，再作 epsilon→0 的展开。只给临界量级，不是实际载荷仿真。
    eps=units['epsilon']
    seconds=units['unit_seconds']
    rows=[]
    for label in ['A_center_minus','A_surface_minus','B_center_minus','B_surface_plus']:
        k=int(label[0]=='B')
        ship='center' in label
        a=0. if ship else 1.
        sign=-1 if 'minus' in label else 1
        v=data[label]
        for b in [4.,16.,units['r_A'],units['r_B']]:
            l=sum(float(Q(x))/b**i for i,x in enumerate(v['coeff_times_sqrt6']))/sqrt(6)
            if not ship:l*=1-1/b
            require(l<0,'early vs delayed photon')
            root=sqrt((b-a)/(-2*eps*l))
            residual=eps*l*seconds
            bound=-l/(b-a)
            # 用有理化公式计算无驱动高能自由飞行时间差，核对近光展开。
            z=1/(sqrt(2)*root)**2
            beta=sqrt(1-z)
            gap=(b-a)*z/(beta*(1+beta))
            require(abs(gap/(-eps*l)-.5)<1.e-13,'near-null expansion')
            rows.append(dict(profile=label,emitter=a,receiver=b,u=5.,one_way_coefficient=l,
                received_seconds=residual,phase_width_seconds=(.1 if label=='B_surface_plus' else .2)*seconds,
                wait_from_center_seconds=5*seconds,gamma_scale=root,velocity_bound_kappa=bound,
                half_margin_gamma=sqrt(2)*root,
                equivalent_length_m=residual*units['c'],one_kg_energy_J=root*units['c']**2))
    return rows
