"""Certified enclosure of the continuous-time positive-peak minimax.
Only Python's standard library is required. The constrained endpoints satisfy
q=p-B. Here the baseline is p=0, q=-B. Arithmetic is exact on the mesh.
The off-mesh bound applies to a smooth control, not an interpolated plot.
"""
from pathlib import Path
import sys, json, csv
from fractions import Fraction as Q
from math import comb, factorial, isqrt, sqrt
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent))
from certify import vals, enclose, slices, require
from poly_exact import affine, derivative, value
N=16                  # 16-node interpolation from exact integer samples
D=10**22              # one-pulse fixed-point denominator, sqrt(6) included
L=3
W0=135                # last time for compact control, 132+L
QROOT=10**33
SQRT_LOW=Q(isqrt(6*QROOT**2),QROOT)
SQRT_HIGH=SQRT_LOW+Q(1,QROOT)

@lru_cache(None)
def bbern(n):
    return [[Q(comb(j,k),comb(n,k)) for k in range(j+1)] for j in range(n+1)]

def hull(f,lo,hi):
    if not f:return Q()
    a=affine(f,hi-lo,lo)
    return max(abs(sum(z*b for z,b in zip(a,row))) for row in bbern(len(f)-1))

@lru_cache(None)
def Xi(k):
    # Upper bound on integral dy sup_t |sqrt(6)*d_t^k X(t,y)|.
    # Faces checked through order N, so Lagrange and linear interpolation
    # remainders are valid even across all the source knots.
    z=slices()
    total=Q()
    for p in range(3,8):
        for j in range(N+1):
            a,b,c=(derivative(seg[p],j) for seg in z)
            require(value(a,-1)==value(c,129)==0 and value(a,1)==value(b,1)
                    and value(b,127)==value(c,127),'profile regularity')
        a,b,c=(derivative(seg[p],k) for seg in z)
        sup=max(hull(a,-1,1),hull(c,127,129),*(hull(b,l,l+21) for l in range(1,127,21)))
        total+=sup*(1-Q(1,4**(p-1)))/(p-1)
    return total

@lru_cache(None)
def integer_samples():
    out={}
    for u in range(-4,W0+1):
        for name in ['far_O','far_E','near_O','near_E']:
            a,b=enclose(vals(u)[name])
            y=(a+b)*D//2
            require(a*D>=y-1 and b*D<=y+1,'integer sample bound')
            out[name,u]=y
    return out

def mesh_single(K):
    # Exact Lagrange weights for t=n+j/K, j=0,...,K-1.
    # All integer outputs enclose sqrt(6) times the baseline to +/- err.
    raw=integer_samples()
    shifts=list(range(1-N//2,1+N//2))
    rows=[]
    amp=Q()
    for j in range(K):
        q=Q(j,K)
        w=[]
        for i in shifts:
            z=Q(1)
            for v in shifts:
                if v!=i:z*=(q-v)/(i-v)
            w.append(z)
        require(sum(w)==1,'Lagrange weights')
        amp=max(amp,sum(abs(v) for v in w))
        den=K**(N-1)*factorial(N-1)
        nums=[]
        for v in w:
            require(den%v.denominator==0,'Lagrange integrality')
            nums.append(v.numerator*(den//v.denominator))
        rows.append(nums)
    data=[]
    for name,start in [('far_O',-1),('far_E',-4),('near_O',2),('near_E',-4)]:
        arr=[0]*((W0+5)*K+1)
        for n in range(start,W0):
            samples=[raw.get((name,n+i),0) for i in shifts]
            for j,w in enumerate(rows):
                arr[(n+5)*K+j]=sum(a*b for a,b in zip(samples,w))//den
        # The endpoints are known to vanish, no extrapolation.
        require(arr[(start+5)*K]==0 and arr[(W0+5)*K]==0,'support')
        data.append(arr)
    # |prod(t-j)| / N! <= binom(N,N/2)/4^N for symmetric interpolation.
    err=4*Xi(N)*Q(comb(N,N//2),4**N)+Q(1,D)*(amp+1)
    return data,err

def repeat(data,K):
    # Store unscaled sum, with denominator 16*D.
    step=8*K
    arrays=[]
    for arr in data:
        y=arr+[0]*(31*step)
        prefix=[0]*len(y)
        out=[0]*len(y)
        for i,v in enumerate(y):
            prefix[i]=v+(prefix[i-step] if i>=step else 0)
            out[i]=prefix[i]-(prefix[i-32*step] if i>=32*step else 0)
        arrays.append(out)
    return arrays

def constraints(o,e,K,guard):
    """In one residue class t_i=t_0+iL the step is L, not 1/K.
    For x_i=O_i, we know sum x=sum o. The echo rows are
    e_{-1}+o_0-x_0, c_i+x_i-x_{i+1}, c_last+x_last.
    """
    step=L*K
    first=7*K+1+guard   # arrays start at u=-5
    stop=len(o)-1-guard
    low=0
    for m in range(step):
        idx=list(range(first+m-step,stop,step))
        x=[o[i] for i in idx]
        g=[e[i]-z for i,z in zip(idx,x)]
        c=[y+z for y,z in zip(g,x[1:]+[0])]
        d=e[idx[0]-step]+x[0]
        s=sum(x)
        yield idx,x,c,d,s

def high_total(c,H):
    # Largest possible sum of x_i if only upper and echo constraints
    # at the right endpoint are imposed.
    z=total=0
    for v in reversed(c):
        z=min(H,H+z-v)
        total+=z
    return total

def lower_test(chains,den):
    # Prove infeasibility even after relaxing the leading echo constraint.
    best=0
    proof=None
    for idx,x,c,d,s in chains:
        if high_total(c,best)>=s:continue
        a,b=best,den
        require(high_total(c,b)>=s,'lower search endpoint')
        while b-a>1:
            mid=(a+b)//2
            if high_total(c,mid)<s:a=mid
            else:b=mid
        best=a
        proof={'array_start':idx[0],'target_sum':str(s),'allowed_sum':str(high_total(c,a)),
               'H_integer':str(a),'count':len(x)}
    require(best>0 and int(proof['allowed_sum'])<int(proof['target_sum']),'infeasibility')
    return best,proof

def feasible_chain(c,d,s):
    # The least H forced by the leading row and the lower forward envelope.
    r=d
    tot=0
    H=0
    for j,z in enumerate(c):
        H=max(H,-((-r)//(j+2)))
        tot+=r
        r+=z
    n=len(c)
    H=max(H,-((-r)//(n+1)), -((s-tot)//(n*(n+1)//2)))
    return H

def make_control(chains,H,count,guard):
    p=[0]*count
    for idx,x,c,d,s in chains:
        v=0
        U=[]
        for w in c[::-1]:
            v=min(H,H+v-w)
            U.append(v)
        U.reverse()
        T=[]
        z=d-H
        for w in c:
            T.append(z)
            z+=w-H
        require(d-U[0]<=H and z<=0,'feasibility boundaries')
        require(all(lo<=up for lo,up in zip(T,U)),'envelopes')
        alpha=s-sum(T)
        beta=sum(U)-s
        require(alpha>=0 and beta>=0,'target sum')
        if alpha+beta==0:alpha=1
        run=0
        for j,(high,low,reference) in enumerate(zip(U,T,x)):
            # Floor at one grid scale. Full integer rows verified afterwards.
            p[idx[j]]=run//(alpha+beta)
            run+=alpha*high+beta*low-(alpha+beta)*reference
        require(run==0,'reset')
    return p

def certify_case(data,err,K,train,folder,save_knots=False):
    o,e,near_o,near_e=data
    n=len(o)
    mult=2 if train else 1
    den=(16 if train else 1)*D
    tag='train' if train else 'single'
    h0,proof=lower_test(constraints(o,e,K,0),den)
    lower=(Q(h0,den)-err)/SQRT_HIGH
    require(lower>0,'positive lower')
    # Put a one-mesh guard on each side before symmetric smoothing.
    chains=list(constraints(o,e,K,1))
    h1,_=lower_test(chains,den)
    h1=max(h1+1,*[feasible_chain(c,d,s) for _,_,c,d,s in chains])
    # Check directly after rounding rather than relying on optimality
    # or on a particular solver.
    p=make_control(chains,h1,n,1)
    require(not any(p[:7*K+2]) and not any(p[-2:]),'mollifier guard')
    tau=L*K
    ext=p+[0]*(2*tau)
    max_o=max(v+ext[j+tau]-p[j] for j,v in enumerate(o))
    max_e=max(v+2*ext[j+tau]-ext[j+2*tau]-p[j] for j,v in enumerate(e))
    hh=max(0,max_o,max_e)
    # 1/8 from linear interpolation, 1/38 from mollification:
    # normalized (1-x^2)^8 on [-1,1] has variance 1/19.
    M2=mult*4*Xi(2)
    corr=M2*(Q(1,8)+Q(1,38))/(K*K)
    upper=(Q(hh,den)+err+corr)/SQRT_LOW
    require(upper>=lower,'bracket')
    # Obtain an outward-rounded decimal interval, independent of float display.
    scale=10**12
    left=(lower*scale)//1
    right=-((-upper*scale)//1)
    exact=lambda x: f'{x//scale}.{x%scale:012d}'
    # For p=B, q=0, fixed distance with a passive far end leaves no
    # extra degree of freedom. The same derivative bound applies to it.
    def keep(target):
        v=max(target)
        t=Q(target.index(v),K)-5
        lower_grid=(Q(v,den)-err)/SQRT_HIGH
        upper_curve=(Q(v,den)+err+M2/(8*K*K))/SQRT_LOW
        return dict(lower=exact((lower_grid*scale)//1),upper=exact(-((-upper_curve*scale)//1)),
                    witness_time=float(t))
    proof['near']={'O':keep(near_o),'E':keep(near_e)}
    proof['far']={'O':keep(o),'E':keep(e)}
    proof.update(first_t=str(Q(proof['array_start'],K)-5),
                 lower=exact(left),upper=exact(right),K=K,
                 max_O_scaled=str(max_o),max_E_scaled=str(max_e),
                 roundoff_scale=str(den),sqrt6_node_bound=float(err),
                 sqrt6_continuum_correction=float(corr),
                 relative_gap=float(upper/lower-1),
                 control_max_abs=max(map(abs,p))/den/sqrt(6),
                 control_max_slope=K*max(abs(y-x) for x,y in zip(p,p[1:]))/den/sqrt(6))
    normalization=1/(2*sum(Q(comb(8,j)*(-1)**j,2*j+1) for j in range(9)))
    slope_jump=max(abs(p[j+1]-2*p[j]+p[j-1]) for j in range(1,n-1))
    acceleration=2*normalization*K*K*slope_jump/den
    proof['smoothed_p_accel_bound']=float(acceleration/SQRT_LOW)
    proof['smoothed_q_accel_bound']=float((acceleration+mult*Xi(2))/SQRT_LOW)
    if save_knots:
        import gzip,io
        # Portable exact knot file with deterministic gzip header.
        with (folder/(tag+'_knots.csv.gz')).open('wb') as sink:
            with gzip.GzipFile(fileobj=sink,mode='wb',filename='',mtime=0,compresslevel=6) as gz:
                gz.write(b'index_from_u_minus_5,p_scaled_integer\n')
                for j,v in enumerate(p):
                    if v:gz.write(f'{j},{v}\n'.encode('ascii'))
    print(tag,'K',K,'bracket:',proof['lower'],proof['upper'],
          'first t',proof['first_t'],'gap',proof['relative_gap'],flush=True)
    return proof

def certify(folder,K=256,save_knots=False):
    if K<4 or K>4096:raise ValueError('Mesh size 4 to 4096')
    data,err=mesh_single(K)
    result={'single':certify_case(data,err,K,False,folder,save_knots),
            'train':certify_case(repeat(data,K),err*2,K,True,folder,save_knots),
            'Xi_2_scaled':float(Xi(2)),'Xi_16_scaled':float(Xi(N))}
    (folder/f'peak_K{K}.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    return result

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('out',nargs='?',type=Path,default=Path('check_peak'))
    parser.add_argument('--resolution',type=int,default=256)
    parser.add_argument('--knots',action='store_true')
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    certify(args.out,args.resolution,args.knots)
