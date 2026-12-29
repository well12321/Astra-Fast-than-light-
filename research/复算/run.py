"""从空目录生成论文用数据。Python run.py [--out 输出目录]。无需网络或办公软件。"""
import sys,os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import argparse,json,csv
import numpy as np
import scipy,sympy
import tolerance,volume_identity,elastic,independent,sign_full,radar,train,early_late,one_way,source_model as sm,balance,limits,finite_link,sequence,einstein_check
def main():
    options=argparse.ArgumentParser(description=__doc__)
    options.add_argument('--out',type=Path,default=ROOT/'结果')
    output=options.parse_args().out.resolve()
    output.mkdir(exist_ok=True,parents=True)
    counts={}
    def table(name,rows):
        with (output/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            for r in rows:
                for v in r.values():
                    if isinstance(v,(float,np.floating)):sm.require(np.isfinite(v),'nonfinite '+name)
                w.writerow(r)
        counts[name]=len(rows)
        return rows
    def save(name,data):
        def cast(x):
            if isinstance(x,np.generic):return x.item()
            raise TypeError(repr(x))
        (output/(name+'.json')).write_bytes((json.dumps(data,ensure_ascii=False,indent=2,
            allow_nan=False,default=cast)+'\n').encode('utf8'))
    print('1/6   Compact source, stress and multipoles',flush=True)
    stress=sm.stress()
    identity,polys=volume_identity.verify()
    table('volume_identity',polys)
    tol,gains=tolerance.certify()
    table('gain_band',gains)
    a=sm.source_integrals()
    b=finite_link.reset()
    b.update(X_decimal=float(sm.Q(b['X'])),Y_decimal=float(sm.Q(b['Y'])),
             best_ratio_in_family=4*b['optimal_lambda'])
    print('2/6   Vacuum field equations and angular constraints',flush=True)
    angular=balance.prove()
    ricci=einstein_check.extract()
    tests,jump=balance.numerical_check(a,48)
    table('endpoints',jump)
    mem=table('memory_A',balance.memory_curve(a,float(sm.LAM)))
    mem2=table('memory_B',balance.memory_curve(b,float(sm.LAM)))
    table('bondi_A',balance.clock_curve(a))
    print('3/6   Time transfer at finite radius and independent integration',flush=True)
    one,ts=one_way.test(b)
    table('linear_links',ts)
    displacement=table('displacement',finite_link.finite_checks(b))
    print('4/6   Angular and temporal bounds',flush=True)
    spin=limits.spin_matrix()
    table('spin_boundary',limits.spin_curve())
    angles=table('angular_matrix',limits.angular_W())
    bessel=table('temporal_bound',limits.bessel_norms())
    sharp=[limits.saturate(i) for i in (4,5)]
    for k,src in enumerate([a,b]):
        nu=src['contrast_per_energy']/6
        ld=bessel[4+k]['two_mode_factor']
        sm.require(0<nu<ld and src['optimal_lambda']<.25,'source bound')
        src.update(D_over_duration_energy=nu,two_mode_bound=ld,fraction_of_bound=nu/ld)
    print('5/6   Pulse ordering, fixed total energy and SI scales',flush=True)
    table('sequences',sequence.sequence(a,b))
    order=table('balanced_orders',sequence.signs_balance())
    uu=sequence.si(a,b)
    limit,signed,cert,roots=sign_full.exact_limit(a)
    table('whole_sign',signed)
    table('threshold_bernstein',cert)
    table('threshold_candidates',roots)
    rc,rn,rcurve=radar.test()
    table('radar_certificate',rc)
    table('radar_tests',rn)
    table('radar_curve',rcurve)
    limit.update(radar_difference_max=max(q['max_abs_difference']for q in rn))
    train_res,pos,ripple,terms,sweep=train.run(b,uu)
    table('long_sign',pos)
    table('long_ripple',ripple)
    table('long_energy',terms)
    table('long_curve',sweep)
    indep,proof,links,samples0=independent.run(uu)
    table('dual_certificate',proof)
    table('dual_links',links)
    table('dual_curve',samples0)
    windows,samples,certs=early_late.measure()
    table('window_tests',samples)
    table('window_bounds',certs)
    table('pair_recovery',early_late.hold(b))
    table('late_light',early_late.flight(windows,uu))
    print('6/6   Asymptotic clock integration (truncated metric)',flush=True)
    radii=table('asymptotic_clocks',finite_link.convergence(a,b))
    final=[v for v in radii if v['r_a']==16384]
    maxstep=max(v['step_difference'] for v in radii)
    sm.require(maxstep<1.e-8,'step convergence')
    checks=dict(bondi=tests,ricci=ricci,max_relative_volume_error_80=max(r['relative_error']for r in displacement if r['order']==80),
        memory_scaled_error=max(r['absolute_error_scaled']for r in mem+mem2),W_error=angles[-1]['relative_error'],
        max_step_difference=maxstep,scaled_clock_limits=final,
        fixed_limit_error=max(v['fixed_residual']for v in final),free_limit_error=max(v['free_residual']for v in final),
        temporal_bounds=sharp,balanced_sequences_tested=sum(p['balanced_cases']for p in order))
    result=dict(schema=1,scope='Flat conserved matter plus first-order retarded gravity; second-order vacuum asymptotic constraints only. No material or global solution.',
        source_A=a,source_B=b,volume_identity=identity,tolerance=tol,stress=stress,one_way=one,angular=angular,spin2=spin,
        SI=uu,elastic=elastic.limits(indep,uu),independent=indep,critical=limit,train=train_res,windows=windows,checks=checks,csv_rows=counts)
    save('summary',result)
    print('All tests passed.',len(counts),'tables,',sum(counts.values()),'data rows.',flush=True)
    print('Output:',output,'\nPython',sys.version.split()[0],'/ numpy',np.__version__,
          '/ scipy',scipy.__version__,'/ sympy',sympy.__version__)
if __name__=='__main__':main()
