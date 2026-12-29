"""A− 表面发信：对全部 u 和 1<b<∞ 的有理 Bernstein 检验。"""
from math import comb
from source_model import Q,P,Z,z,ONE,EDGES,convolution,integrate,require,LAM
from functools import lru_cache

def curve(j):
    wave=convolution()
    p=wave[j]
    i=p.integrate()
    a=EDGES[j]
    if j:
        last=wave[j-1].integrate()
        base=integrate([q if k<j else P(0)for k,q in enumerate(wave)])
    else:base=Q(0)
    i=i+base-i.eval(a)
    # K=-sqrt(6) T/(1-y), y=1/b。路径是 (1-y^n)/n 的线性组合。
    l=-LAM
    h,h1,h2,h3=[p.diff((z,k))for k in range(4)]
    coeff=[P(0),P(0),12*(h2+6*l*h3),
           24*(h1+6*l*h2)+336*l*h2,18*(h+6*l*h1)+1512*l*h1,
           3024*l*h,2520*l*i]
    return [-sum(coeff[k+1:])for k in range(6)]

def slab(j,idx,n,ld,nd):
    # z=u-5 in [EDGES[j]+2idx/n, EDGES[j]+2(idx+1)/n] and y in [ld/nd,(ld+1)/nd].
    a=EDGES[j]+Q(2*idx,n)
    pol=curve(j)
    d=max(q.degree()for q in pol)
    q=[t.compose(a+Z.mul_ground(Q(2,n)))for t in pol]
    bern=[[qk.nth(i)/comb(d,i)for i in range(d+1)]for qk in q]
    vals=[]
    for i in range(d+1):
        coef=[sum(comb(i,r)*row[r]for r in range(i+1))for row in bern]
        h=P(coef[::-1]).compose(Q(ld,nd)+Z.mul_ground(Q(1,nd)))
        v=[h.nth(k)/comb(5,k)for k in range(6)]
        vals.append([sum(comb(k,r)*v[r] for r in range(k+1)) for k in range(6)])
    return vals
def summary(v):
    return min(min(row)for row in v),max(max(row)for row in v),sum(k==0 for row in v for k in row),len(v)
def check(n,nd=1,verbose=False):
    found=[]
    rows=[]
    for j in range(3):
        for idx in range(n):
            for ld in range(nd):
                v=slab(j,idx,n,ld,nd)
                lo,hi,nzeros,size=summary(v)
                if lo<0 or min(v[-1])<=0 or ((j or idx) and min(v[0])<=0):found.append((j,idx,ld,float(lo)))
                if verbose: print(j,idx,ld,float(lo),float(hi),nzeros,size)
                rows.append(dict(u_from=EDGES[j]+5+2*idx/n,u_to=EDGES[j]+5+2*(idx+1)/n,
                      reciprocal_from=ld/nd,reciprocal_to=(ld+1)/nd,degree_u=size-1,
                      coefficients=size*6,zero_count=nzeros,min_exact=str(lo),max_exact=str(hi),
                      right_min=str(min(v[-1])),left_min=str(min(v[0]))))
    return rows,found
if __name__=='__main__':
    for n in [1,2,4]:
        rows,errors=check(n,1,True)
        if not errors:break

def univariate(q,j):
    f=q.compose(Q(EDGES[j])+2*Z)
    d=f.degree()
    return [sum(comb(i,k)*f.nth(k)/comb(d,k) for k in range(i+1))for i in range(d+1)]
def locbounds(q,lo,hi):
    # Horner 移到区间中心后，余项以系数绝对值之和包住。
    f=q.compose((lo+hi)/2+Z.mul_ground((hi-lo)/2))
    r=sum(abs(k)for k in f.all_coeffs()[:-1])
    return (f.nth(0)-r,f.nth(0)+r)
def ratio_bounds(a,b,lo,hi):
    x,y=locbounds(a,lo,hi)
    l,h=locbounds(b,lo,hi)
    require(l>0,'denominator')
    q=[x/l,x/h,y/l,y/h]
    return min(q),max(q)
def exact_limit(data):
    summary0,f=check(1,1)
    require(not f,'whole waveform sign')
    require(sum(r['coefficients']for r in summary0)==744,'size of the rectangle certificate')
    cert=[]
    bounds=[]
    low=Q('0.01629033129707')
    high=Q('0.01629033129708')
    for j,p in enumerate(convolution()):
        a0=12*p.diff((z,2))+24*p.diff()+18*p
        a2=24*p.diff()+18*p
        a3=18*p
        A=[a0,a0,a2,a3,P(0),P(0)]
        B=[8*(a+q)for a,q in zip(A,curve(j))]
        for i in [0,2,3,4,5]:
            b=univariate(B[i],j)
            h=univariate(Q(16,1000)*B[i]-A[i],j)
            require(min(b)>=0 and b[-1]>0 and (not j or b[0]>0),'positive multiplier')
            if (j,i)!=(1,0):
                require(min(h)>=0 and h[-1]>0 and (not j or h[0]>0),'upper envelope')
            cert.append(dict(piece=j,degree_y=i,min_multiplier=str(min(b)),max_multiplier=str(max(b)),
                test_at_016='separate' if (j,i)==(1,0) else 'nonnegative',min_gap=str(min(h)),
                right_gap=str(h[-1]),left_gap=str(h[0])))
        if j!=1:continue
        b=B[0]
        H=a0.diff()*b-a0*b.diff()
        isolated=H.intervals(eps=Q(1,10**25),inf=-1,sup=1)
        require(len(isolated)==3 and all(d==1 for _,d in isolated),'complete root isolation')
        for t in [(Q(-1),Q(-1)),*[t for t,d in isolated],(Q(1),Q(1))]:
            p0,p1=t
            ll,hh=ratio_bounds(a0,b,p0,p1)
            require(hh<high,'critical ratio upper')
            bounds.append(dict(root_lo=str(p0+5),root_hi=str(p1+5),u=float((p0+p1)/2+5),
                ratio_lo=str(ll),ratio_hi=str(hh),value=float((ll+hh)/2)))
        require(low<Q(bounds[1]['ratio_lo']) and all(Q(r['ratio_hi'])<low for k,r in enumerate(bounds)if k!=1),'winner')
        witness_u=Q('4.2221233013513')
        witness_y=Q(1,10**8)
        witness=sum((low*v-t).eval(witness_u-5)*witness_y**k for k,(v,t)in enumerate(zip(B,A)))
        require(witness<0,'counterexample at finite b')
        degree=H.degree()
    xi=bounds[1]['value']**2*4*data['Y_decimal']/(3*data['X_decimal'])
    summary=dict(bernstein_total=sum(r['coefficients']for r in summary0),
       bernstein_zeros=sum(r['zero_count']for r in summary0),numerator_degree=degree,
       critical_phase=bounds[1]['u'],critical_lambda=bounds[1]['value'],
       lower=str(low),upper=str(high),witness_u=float(witness_u),witness_radius=10**8,
       signed_witness_times_sqrt6=float(-witness*(1-witness_y)),
       excess_over_quadrupole=xi,ell4_fraction=xi/(1+xi))
    return summary,summary0,cert,bounds
