"""Reproduce the prescribed-source study; Python 3.11+.
--exact-only requires just the standard library. Output goes into a NEW folder.
All numerical checks are run locally on one calculation at a time.
"""
from pathlib import Path
import argparse,sys,os,json,platform
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import certify,peak,source_check,rod_bounds,passive,endpoint_limits,latency

def compare(base,out,only,quick):
    # Certificates are deterministic.  Floating calculations can vary across
    # math libraries; their internal absolute tolerances are checked separately.
    names=['source_checks.json','moments.json','lattice.json','witness.csv',
           'rod_bounds.json','laplace_bounds.json','endpoint_limits.json','latency.json']
    if not quick:names+=['peak_K1024.json','single_knots.csv.gz','train_knots.csv.gz']
    floating=[] if only else ['single.csv','train.csv','response.json','metric_checks.json',
        'volume_checks.json','spectral_checks.json','spectrum.csv','rod_checks.json',
        'rod_5000.csv','laplace_bvp.json','latency_curve.csv','latency_check.json']
    if not (only or quick):floating+=['control_checks.json','replay.csv','scales.json']
    if set(p.name for p in out.iterdir())!=set(names+floating):
        raise ArithmeticError('Unexpected or missing outputs')
    changed=0
    import gzip
    for name in names:
        reader=lambda p:gzip.decompress(p.read_bytes()) if name.endswith('.gz') else p.read_bytes().replace(b'\r\n',b'\n')
        if reader(out/name)!=reader(base/name):
            raise ArithmeticError('Exact-route result differs: '+name)
        print('matched:',name)
    for file in sorted(out.iterdir()):
        if file.name in names:continue
        ref=base/file.name
        identical=ref.read_bytes().replace(b'\r\n',b'\n')==file.read_bytes().replace(b'\r\n',b'\n')
        print('matched:' if identical else 'not byte-identical:',file.name)
        changed+=int(not identical)
    print('Compared',len(names+floating),'artifacts. Floating files differing after EOL normalization:',changed)
    if changed:print('Review platform-dependent floating results and test tolerances.')

def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True,help='New directory')
    p.add_argument('--exact-only',action='store_true',help='Do not import NumPy, SciPy or mpmath')
    p.add_argument('--compare',action='store_true',help='Compare with the supplied research package')
    p.add_argument('--quick',action='store_true',help='Skip optimization and replay; still run sign checks')
    args=p.parse_args()
    out=args.out.resolve()
    if out.exists():raise FileExistsError('Choose a new output directory: '+str(out))
    if not __debug__:raise RuntimeError('Run without -O so every check is active')
    if not args.exact_only:
        import hashlib
        inp=HERE.parent/'input'/'published_dual_curve.csv'
        if hashlib.sha256(inp.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()!='56443BEC9D17375877151A7F18E9339F67CAA7DF6A6A6FDCCC2AF1471F58DDB6':
            raise ArithmeticError('Reference curve changed')
        import numpy,scipy,mpmath
        import simulate,geometry,frequency,control_check,lab_scales,volume,rod,laplace_check,latency_check
        print('NumPy',numpy.__version__,'SciPy',scipy.__version__,'mpmath',mpmath.__version__)
    print('Python',platform.python_version(),flush=True)
    out.mkdir(parents=True,exist_ok=False)
    print('1. Matter bound and limiting examples',flush=True)
    source_check.verify(out)
    print('2. Exact optical, lattice and moment certificates',flush=True)
    certify.calculate(out)
    rod_bounds.verify(out)
    passive.verify(out)
    endpoint_limits.check(out)
    latency.check(out)
    if not args.quick:
        print('3. Continuous peak enclosure and control knots',flush=True)
        peak.certify(out,1024,True)
    if not args.exact_only:
        print('4. Direct radial integrals and comparison against the D curves',flush=True)
        simulate.audit(out,HERE.parent/'input'/'published_dual_curve.csv')
        print('5. Harmonic and Fermi calculations independent of input CSVs',flush=True)
        geometry.execute(out)
        volume.check(out)
        print('6. Frequency-domain check',flush=True)
        frequency.check(out)
        rod.check(out)
        laplace_check.verify(out)
        latency_check.check(out)
        if not args.quick:
            print('7. Separate LP, smoothed controls and four histories',flush=True)
            control_check.check(out,1024)
            lab_scales.lab(out)
    if args.compare:compare(HERE.parent/'results',out,args.exact_only,args.quick)
    print('All selected internal tests passed. No hardware, physical realizability,')
    print('independent peer review or faster-than-light travel is established.')
if __name__=='__main__':run()
