"""Undamped, uniform longitudinal test rod with traction-free ends.
The light propagates in vacuum alongside the rod. Its speed is never c_s.
The method of characteristics and a separate staggered stress calculation
use the same prescribed spatial strain X, with no fitted endpoint commands.
"""
import sys,csv,json,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from arm import np, radial, clock_grid, roots_legendre, LIGHT, SEC, R, LENGTH
from certify import require
L=3.
A=1.
def X(t,y):
    z=radial(np.asarray(t-y))
    return (z/(1.+y[...,None])**np.arange(3,8)).sum(axis=-1)

def boundary(s,nu,n=64):
    """Retarded integral. Odd reflection of X at each end, period 2L.
    Split the integration at every reflection, before doing Gauss quadrature.
    """
    s=np.asarray(s,dtype=float).reshape(-1)
    if not 0<nu<=1/256:raise ValueError('only slow rods used here')
    half=L/nu
    a,w=roots_legendre(n)
    out=np.zeros((len(s),2))
    for j in range(max(0,int((s.max()-2)//half)+1)):
        z=s-j*half
        lo=np.maximum(2.,z-half)
        hi=np.minimum(135.,z)
        ids=np.flatnonzero(hi>lo)
        if not len(ids):continue
        ht=(hi[ids,None]-lo[ids,None])/2.
        t=(hi[ids,None]+lo[ids,None])/2.+ht*a[None,:]
        u=nu*(z[ids,None]-t)
        for end in (0,1):
            y,sgn=(u,1) if (j+end)%2==0 else (L-u,-1)
            out[ids,end]+=sgn*nu*ht[:,0]*(X(t,y)@w)
    return out
def reading(t,nu,n=64):
    t=np.asarray(t,dtype=float)
    s,ix=np.unique(np.stack([t,t+L,t+2*L]),return_inverse=True)
    e=boundary(s,nu,n)[ix.reshape(3,len(t))]
    free=clock_grid(t,n=38,dyn=False)
    p,q=e[0,:,0],e[0,:,1]
    return np.column_stack((p,q,free['B']+q-p,free['out']+e[1,:,1]-p,
                            free['echo']+2*e[1,:,1]-p-e[2,:,0]))

def chain(nu,N,wanted):
    """Second algorithm. Linear springs at half nodes with natural strain X.
    Two endpoint masses weigh half as much as an interior mass. CFL=1.
    """
    h=L/N
    dt=h/nu
    last=max(wanted)+6
    samples={int(round(t/dt)):t for u in wanted for t in (u,u+3,u+6)}
    require(all(abs(i*dt-t)<1e-10 for i,t in samples.items()),'chain output times')
    records={}
    y=(np.arange(N)+.5)*h
    before=np.zeros(N+1)
    cur=before.copy()
    drift=0.
    for j in range(1+int(round(last/dt))):
        s=j*dt
        if j in samples:records[samples[j]]=cur[[0,-1]]
        drift=max(drift,float(abs(cur[1:-1].sum()+(cur[0]+cur[-1])/2)/N))
        stress=np.diff(cur)
        if 2<s<135:stress+=h*X(s,y)
        after=2*cur-before
        after[1:-1]+=np.diff(stress)
        after[0]+=2*stress[0]
        after[-1]-=2*stress[-1]
        before,cur=cur,after
    ref=clock_grid(np.asarray(wanted,dtype=float),n=38,dyn=False)
    z=[]
    for i,t in enumerate(wanted):
        p,q=records[t]
        mid=records[t+3][1]
        z.append((p,q,ref['B'][i]+q-p,ref['out'][i]+mid-p,
                  ref['echo'][i]+2*mid-p-records[t+6][0]))
    return np.array(z),drift

def check(out):
    tests=[1/256,5000/LIGHT,1000/LIGHT,10000/LIGHT]
    vals={}
    for nu in tests:
        shift=L/nu
        early=[67,135,150,300]
        ts=[*early,150+shift,300+shift,150+2*shift,300+2*shift]
        z=reading(ts,nu,70)
        error=float(np.max(abs(z-reading(ts,nu,52))))
        swap=float(np.max(abs(z[2:4,:2]-z[4:6,1::-1])))
        period=float(np.max(abs(z[2:4,:]-z[6:,:])))
        require(max(error,swap,period)<2e-12,'endpoint quadrature or reflection')
        require(np.all(z[0,-2:]<0) and np.all(z[1:4,-2:]>0)
                and np.all(z[4:6,-2:]<0),'passive rod signs')
        # Linear superposition of the 32 pulses. Re-apply the sign test
        # at a time for which all windows have passed.
        train=np.array([reading(400.+s-8*np.arange(32),nu).sum(axis=0)/16
                        for s in (0.,shift,2*shift)])
        require(np.all(train[0,-2:]>0) and np.all(train[1,-2:]<0)
                and np.max(abs(train[0]-train[2]))<2e-12,'pulse train afterglow')
        vals[str(round(nu*LIGHT,3))]=dict(nu=nu,crossing_s=shift*R/LIGHT,
            rule_difference=error,swap_error=swap,period_error=period,
            single_rows=[dict(u=t,p=v[0],q=v[1],length_difference=v[2],O=v[3],E=v[4],
                              echo_seconds=v[4]*SEC) for t,v in zip(ts,z)],
            train_axes=['p','q','length_difference','O','E'],
            train_400_400plus1crossing_400plus2crossings=train.tolist())
    nu=1/256
    us=[67,135,150,300,918]
    ref=reading(us,nu,70)
    fv=[]
    for N in (768,1536,3072):
        y,drift=chain(nu,N,us)
        err=float(np.max(abs(y-ref)))
        fv.append(dict(cells=N,largest_abs_error=err,centre_of_mass_drift=drift))
        require(drift<5e-11,'elastic chain has zero net impulse')
        if len(fv)>1:require(fv[-2]['largest_abs_error']>3.5*err,'mesh convergence')
    require(err<2e-4,'end state convergence')
    print('Staggered rod vs characteristics:',fv,flush=True)
    print('5000 m/s:',[r['E'] for r in vals['5000.0']['single_rows']])
    summary=dict(speed_in_m_per_s=vals,staggered_cells=fv,
                 finite_difference_speed_fraction=nu,comparison_times=us)
    (out/'rod_checks.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n',encoding='utf8')
    # Three late windows and a close-up of the drive. Nonuniform times include
    # the 6 ms acoustic crossing without implying uniform camera sampling.
    nu=5000./LIGHT
    half=L/nu
    ts=np.unique(np.concatenate((np.arange(-4.,240.125,.5),
        np.arange(300.,half-5,512),half+np.arange(-4.,240.125,.5),
        half+np.arange(300.,half-5,512),2*half+np.arange(-4.,240.125,.5))))
    data=reading(ts,nu,70)
    with (out/'rod_5000.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['u','time_from_u0_ms','p','q','length_difference','O','E','echo_s'])
        for u,row in zip(ts,data):
            w.writerow([format(x,'.16g') for x in [u,u*R/LIGHT*1e3,*row,row[4]*SEC]])
    return summary

if __name__=='__main__':check(Path(sys.argv[1]))
