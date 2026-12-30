"""Fixed-distance bounds and positive-energy concentration tests.
All calculations except evaluation of logs and dimensional examples are rational.
Only Python's standard library is used.  Inputs are defined below.
"""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D,localcontext
from math import factorial,comb
import csv,json
L=Q(3)
T=Q(10)
I=Q(224,323)
ETA=Q(1,512)
VAR=Q(1,52)+Q(1,21)
def check(ok,why):
    if not ok:raise ArithmeticError(why)
def radial_integral(k):
    # 4 pi int_0^1 r^2(1-r^2)^k dr divided by pi
    return sum(Q(4*(-1)**j*comb(k,j),3+2*j) for j in range(k+1))
def beta_moment(j):
    return Q(2772*factorial(j+5)*factorial(5),factorial(11+j))
def mass_tests():
    check(radial_integral(6)==Q(4096,45045),'normalization')
    check(radial_integral(8)/radial_integral(6)==I,'profile ratio')
    check(beta_moment(0)==1 and beta_moment(1)==Q(1,2),'ramp')
    check(beta_moment(2)-Q(1,4)==Q(1,52),'ramp variance')
    check((radial_integral(8)-radial_integral(9))/(3*radial_integral(8))==Q(1,21),'z variance')
    check(Q(2772,4**5)<3 and Q(5*2772,4**4)<55,'ramp derivative bounds')
    check(ETA*(16+224+2*16*3+55)==Q(391,512)<1,'DEC')
    for k,p in [(1,Q(3,2)),(2,Q(3))]:
        check(k*p-3*(p-1)==0 and (3-k)*p==3,'Lp exponent')
    return {'m8_over_m6':str(I),'variance':str(VAR),'dec_margin_used':'391/512',
            'critical_p_fixed':'3/2','critical_p_free_and_fixed_positive_lag':'3'}
def motion(t,A,h):
    # extra displacement at local radius A, normalized by mu beta eta I
    w=t-A-2-h/2
    check(t-A-2>=2*h and t-A<=24-h,'plateau for primitive')
    return -h*h*(6*w/A**3+3*(w*w+h*h*VAR)/A**4)
def cluster(h,gap,lag=Q(1)):
    """Return time coefficients divided by beta eta I.  h is lambda."""
    check(0<h<=Q(1,8) and 0<=gap<=Q(1,2) and 0<=lag<=3,'test family')
    A=gap+2*h
    B=A+L
    def F(r):return 4*h*h/r**3
    def dF(r):return -12*h*h/r**4
    J=2*h*h*(1/A**2-1/B**2)
    emit,recv=T,T+2*L
    def sep(s):return motion(s,B,h)-motion(s,A,h)+J/2
    free=2*J-L*F(A)+2*motion(T+L,B,h)-motion(emit,A,h)-motion(recv,A,h)
    ideal=J-L*F(A)-L*L*dF(B)/2
    check(free-sep(emit)-sep(recv)==ideal,'two optical representations')
    # Integrate K=-24 h^2/r^5 against y(2L-y), r=A+y.
    def antiderivative(r):
        return 1/(2*r*r)-2*(A+L)/(3*r**3)+(A*A+2*L*A)/(4*r**4)
    check(-24*h*h*(antiderivative(B)-antiderivative(A))==ideal<0,'tidal integral')
    delayed=free-sep(emit-lag)-sep(recv-lag)
    # All patches are static throughout the ray window; only the matter history
    # up to emission changes xi and B.  The lag response is an exact quadratic.
    e=6*h*h*(1/A**4-1/B**4)
    check(delayed==ideal+e*lag*(T*2+2*L-4-h-lag),'delay polynomial')
    return ideal,free,delayed
def late(h,gap,lag):
    """Free echo per beta eta I when onset is return time minus lag."""
    A=gap+2*h
    check(A+2*h<=lag<=1,'late switch window')
    w=lag-A-h/2
    xi=-h*h*(6*w/A**3+3*(w*w+VAR*h*h)/A**4)
    ray=2*h*h/A**2
    clock=-2*h*h*(1/A**2+w/A**3)
    compact=h*h*(4*w/A**3+3*(w*w+VAR*h*h)/A**4)
    check(compact==ray+clock-xi>0,'late identity')
    return compact
def predictors(folder):
    rows=[]
    for i in range(2,17):
        h=Q(1,2**(4*i))
        gap=h
        A=3*h
        B=A+L
        e=6*h*h*(1/A**4-1/B**4)
        for j in range(4):
            lag=Q(1,2**(i*j))
            if lag<A+2*h:continue
            val,free,one=cluster(h,gap,lag)
            two=cluster(h,gap,2*lag)[2]
            three=cluster(h,gap,3*lag)[2]
            linear=2*one-two
            quadratic=3*one-3*two+three
            check(val==quadratic and val+2*e*lag**2==linear,'extrapolation identities')
            blind=late(h,gap,lag)
            test=h**2*blind/lag**2
            if i==16:check(abs(test-Q(3,81))<Q(1,100000),'late limit')
            rows.append([4*i,j,float(h),float(lag),float(h*val),float(h*one),float(h*linear),
                         float(h*quadratic),float(h*blind),float(test)])
    with (folder/'prediction.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['minus_log2_gap','lag_power_quarters','gap_eq_lambda','lag','gap_fixed',
                    'gap_replay','gap_linear','gap_quadratic','gap_unannounced','gap2_unannounced_over_lag2'])
        w.writerows(rows)
    return len(rows)
def root(h,gap):
    lo=Q(0)
    hi=Q(1)
    check(cluster(h,gap,hi)[2]>0,'end sign')
    for _ in range(65):
        mid=(lo+hi)/2
        if cluster(h,gap,mid)[2]>0:hi=mid
        else:lo=mid
    return lo,hi
def envelope():
    with localcontext() as ctx:
        ctx.prec=48
        a,b=D(1),D(4)
        l=b-a
        lam=(b/a).ln()
        G=D('6.67430e-11')
        c=D(299792458)
        mass=D(10)**6
        scale=G*mass/c**3
        phi=D('0.00001462')
        cl=10*lam+6*l/a+8*l/b
        ce=28*lam+12*l/a+28*l/b
        fn={'both_histories_density_le_2f':2*ce,'source_difference_le_1.462e-5_f':phi*cl}
        res={}
        for key,C in fn.items():
            need=c**3*D('1e-9')/(G*C)
            res[key]={k:str(+v) for k,v in {
                'coefficient':C,'seconds_for_million_kg':C*scale,
                'formal_mass_kg_for_1ns':need,'formal_energy_J_for_1ns':need*c*c,
                'formal_mu_at_10m':G*need/(10*c**2)}.items()}
        res.update({'coefficient_per_kappa':str(ce),'coefficient_per_zeta':str(cl),
                    'necessary_mu_zeta_for_1ns_R10m':str(c*D('1e-9')/(10*cl)),
                    'G_SI':str(G),'c_SI':str(c)})
        # Positive series for log(4) = 4 atanh(1/3), independent enclosure.
        n=42
        lo=sum(Q(4,(2*j+1)*3**(2*j+1)) for j in range(n))
        hi=lo+Q(4,(2*n+1)*3**(2*n+1))*Q(9,8)
        check(lo<Q(lam)<hi,'log enclosure')
        check(2*(28*hi+57)<Q(191633,1000),'rounded envelope')
        check(Q(phi)*(10*hi+24)<Q(554,10**6),'rounded difference')
        return res
def sequences(folder):
    rows=[]
    for g in (0,1):
        k=2+g
        lim=(-4*L/k**3,3*((T-2)**2+(T+2*L-2)**2)/k**4,Q(126,k**4))
        for m in (3,4,5,6,7,8,9,10,12,14,16,18,20,24,28,32):
            h=Q(1,2**m)
            E=cluster(h,g*h)
            lo,hi=root(h,g*h)
            vals=(h*E[0],h*h*E[1],h*h*E[2])
            check(E[1]>0 and 0<lo<hi<1,'example signs')
            if m==32:
                for a,b in zip(vals,lim):check(abs(a/b-1)<Q(1,10**7),'small h')
                check(abs(lo/h-Q(k,11))<Q(1,10**7),'lag threshold')
            rows.append([g,m,float(h),*map(float,E),*map(float,vals),
                         float(lo/h),str(lo),str(hi)])
    with (folder/'cluster.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['gap_over_lambda','minus_log2_lambda','lambda','fixed','free','lag_1',
                    'lambda_fixed','lambda2_free','lambda2_lag_1','root_over_lambda','lag_root_lower','lag_root_upper'])
        w.writerows(rows)
    return len(rows)
def critical(folder):
    # Density weights sum to at most 1/6 in the active patches and 1/6 in
    # their static mirror images. At a given exponent they produce n=m^3 terms.
    rows=[]
    sums=[Q(0),Q(0),Q(0)]
    totals=[Q(0),Q(0)]
    for m in range(1,9):
        n=m**3
        for j in range((m-1)**3,n):
            h=Q(1,8*4**j)
            E=cluster(h,Q(0))
            weights=[h,h*h]
            check(3*h/4<h and 3*h<1,'disjoint patches')
            for i in range(2):totals[i]+=weights[i]
            for i in range(3):sums[i]+=weights[int(i>0)]*E[i]
        check(max(totals)<Q(1,6),'mass budget')
        rows.append([m,n,float(totals[0]/m**2),float(totals[1]/m),
                     *[float(x*I*ETA/(m**2 if i==0 else m)) for i,x in enumerate(sums)]])
    with (folder/'critical.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['m','n','active_mass_p_3_over_2','active_mass_p_3','fixed_p_3_over_2','free_p_3','lag1_p_3'])
        w.writerows(rows)
    return len(rows)
def run(folder):
    data=mass_tests()
    data['scales']=envelope()
    data['single_patch_rows']=sequences(folder)
    data['critical_rows']=critical(folder)
    data['predictor_rows']=predictors(folder)
    (folder/'analytic.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n',encoding='utf8')
    print('Mass, sign, optical, delay and concentration checks passed.')
    return data
