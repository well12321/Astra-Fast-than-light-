"""把独立驱动 D 写成具有四个空间分布的线性主动弹性体。
只验证理想本征应变的方程与幅度，未闭合驱动器的动力学或供能。
"""
import numpy as np
import sympy as sp
from math import pi,sqrt,perm
from source_model import Q,ALPHA,C,require
from independent import base_bound,base_pair,dt
def equation_check():
    # ρ 无量纲，u 的空间坐标以 R 为单位。g, f 为任意给定空间分布。
    t,x,y,z=sp.symbols('t x y z')
    c=[x,y,z]
    mu,la=sp.symbols('mu la',positive=True)
    rho,g,f=[sp.Function(q)(*c)for q in ('rho','g','f')]
    a,b=[sp.Function(h)(t)for h in ('a','b')]
    H=sp.diag(-1,-1,2)/sp.sqrt(6)
    grad=lambda h:sp.Matrix([h.diff(i)for i in c])
    sym=lambda j:(j+j.T)/2
    psi=g*a+f*b
    U=-H*grad(psi)/rho
    E=sym(U.jacobian(c))
    mode=lambda q:sym((H*grad(q)/rho).jacobian(c))
    # 时函数为 a,b,a'',b''，每个乘固定的空间应变分布。
    control=-mode(g)*a-mode(f)*b+H*g*a.diff(t,2)/(2*mu)+H*f*b.diff(t,2)/(2*mu)
    elastic=(E-control).applyfunc(sp.expand)
    tensile=(2*mu*elastic+la*sp.trace(elastic)*sp.eye(3)).applyfunc(sp.expand)
    require(all(sp.expand(q)==0 for q in tensile+H*psi.diff(t,2)),'elastic tensor')
    force=sp.Matrix([sum(tensile[i,j].diff(c[j])for j in range(3)) for i in range(3)])
    res=(rho*U.diff(t,2)-force).applyfunc(sp.expand)
    require(res==sp.zeros(3,1),'elastic motion')
    density=(rho*U).jacobian(c).trace()+sum(H[i,j]*psi.diff(c[i],c[j])for i in range(3) for j in range(3))
    require(sp.expand(density)==0,'elastic continuity')
    return dict(stress_residual=0,continuity_residual=0,motion_residual=0,spatial_components=4)
def limits(dual,units):
    v=base_bound()
    # 以下有理数均为向上舍入的保守导数界，已由 Bernstein 系数复核。
    wa=[Q('0.015604'),Q('0.002714'),Q('0.000713')]
    ia=[Q('0.000002042'),Q('0.000000383'),Q('0.000000104'),Q('0.000000028'),Q('0.000000009')]
    require(all(float(k)>r for k,r in zip(wa,v['max_w'])) and all(float(k)>r for k,r in zip(ia,v['max_I'])),'outward rounding')
    def cap(k,j):
        return perm(20,k)*(wa[j]+ia[j+2])+7*perm(20,k+2)*ia[j]
    stress=ALPHA*cap(0,2)
    velocity=ALPHA*cap(1,1)
    grad=3*ALPHA*(cap(2,0)+12*cap(1,0))
    ct=Q(1,10**5)
    coeff=Q(1,2**23)
    drive=grad+stress/(2*ct**2)
    require(coeff*drive<Q(1,10**6),'example drive bound')
    G=units['G']
    c=units['c']
    R=units['R_m']
    rho=units['M_kg']/(pi*float(C)*R**3)
    hbar=6.62607015e-34/(2*pi)
    J=dual['single_energy_J']*float(coeff)**2
    res=equation_check()
    res.update(speed_T=float(ct)*c,speed_L=float(ct)*2*c,scale=str(coeff),alpha_active=str(ALPHA*coeff),
            active_stress_cap_Pa=float(stress*coeff)*rho*c*c,
            active_velocity_cap_m_s=float(velocity*coeff)*c,active_strain_cap=float(coeff*drive),
            full_stress_ratio_bound=float(stress),full_strain_bound=float(drive),
            active_gradient_cap=float(coeff*grad),trigger_delay_s=R/c/float(ct),
            active_single_J=J,initial_density=rho,
            active_single_mean_upper_estimate=J*R/(hbar*c)*130/pi,
            active_train_mean_upper_estimate=4*J*R/(hbar*c)*378/pi,
            active_train_shift_s=dual['at_4ly_seconds']*float(coeff),
            kinetic_strain_energy_cap_J=units['M_kg']*c*c*float((velocity**2/2+stress**2/(4*ct**2))*coeff**2))
    return res
