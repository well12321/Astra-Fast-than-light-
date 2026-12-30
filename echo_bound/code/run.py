"""Run analytic checks and optional volume quadrature in a fresh folder."""
from pathlib import Path
import os,sys,json,argparse
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import scaling,polynomial
def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path,help='New output folder')
    p.add_argument('--compare',action='store_true')
    p.add_argument('--exact-only',action='store_true',help='Omit the NumPy and SciPy checks')
    args=p.parse_args()
    if not __debug__:raise RuntimeError('Do not run with -O')
    if not args.exact_only:
        import numeric
    out=args.out.resolve()
    out.mkdir(exist_ok=False,parents=True)
    a=polynomial.run()
    print('Boundary and gauge checks',a)
    (out/'polynomial.json').write_text(json.dumps(a,indent=2,sort_keys=True)+'\n',encoding='utf8')
    scaling.run(out)
    names=['polynomial.json','analytic.json','cluster.csv','critical.csv','prediction.csv']
    if not args.exact_only:
        numeric.run(out)
        names.append('numeric.json')
    if set(names)!=set(f.name for f in out.iterdir()):raise ArithmeticError('result set')
    if args.compare:
        n=0
        for name in names:
            raw=lambda f:f.read_bytes().replace(b'\r\n',b'\n')
            if raw(out/name)!=raw(HERE.parent/'data'/name):
                if name=='numeric.json':
                    print('Floating results differ. Compare with tolerances and inspect residuals.')
                    continue
                raise ArithmeticError('Mismatch in '+name)
            n+=1
        print('Matching files after EOL normalization',n,'of',len(names))
    print('Internal consistency and selected examples only.')
if __name__=='__main__':run()
