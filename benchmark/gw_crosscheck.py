"""Compare ideal quadrupolar radiation with unmodified GWMemory 1.1.0.
No network requests. No saved answers are read. Optional --out writes a CSV.
Use --wheel only for the hash-checked original PyPI wheel. Otherwise install
the dependencies listed in requirements.txt in a clean virtual environment.
"""
import argparse
import csv
import hashlib
from math import pi, sqrt
import os
from pathlib import Path
import random
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out', type=Path, help='optional table of all comparisons')
parser.add_argument('--wheel', type=Path, help='optional unmodified PyPI wheel for gwmemory 1.1.0')
args = parser.parse_args()
for key in ('OPENBLAS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

if args.wheel:
    sha256 = 'fdc53afd6a103023bd4631b262327cdf49ac5722f02eaf0835ab426b89f35433'
    if hashlib.sha256(args.wheel.read_bytes()).hexdigest() != sha256:
        raise ValueError('The wheel is not the reference PyPI file.')
    sys.path.insert(0, str(args.wheel.resolve()))
import numpy as np
import scipy
import sympy
import gwmemory
from gwmemory.waveforms import MemoryGenerator

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import optimum, sphere, require

require(gwmemory.__version__ == '1.1.0', 'Use GWMemory 1.1.0 for this comparison')
print('Python', sys.version.split()[0], 'NumPy', np.__version__, 'SciPy', scipy.__version__,
      'SymPy', sympy.__version__, 'GWMemory', gwmemory.__version__)
rows = []


def pulses(n):
    # The derivatives are orthogonal in the discrete energy product by parity.
    t = np.linspace(-1., 1., n)
    f = (1.-t*t)**6
    g = t*f
    df = np.gradient(f, t)
    dg = np.gradient(g, t)
    g *= np.sqrt(np.trapezoid(df*df, t)/np.trapezoid(dg*dg, t))
    require(abs(np.trapezoid(df*np.gradient(g,t),t)) < 1.e-12, 'pulse cross term')
    return t, f, g


def evaluate(t, modes, cutoff, inc=0.):
    # Unit-distance geometric normalization, G=c=1. Input modes and the maximum
    # angular degree of the memory OUTPUT are separate controls in this test.
    h = {(2, i-2): v for i, v in enumerate(modes)}
    energy = sum(np.trapezoid(abs(np.gradient(v, t))**2, t) for v in modes)/(16*pi)
    mem = MemoryGenerator('synthetic_quadrupole', h, t, l_max=cutoff)
    raw, _ = mem.time_domain_memory(inc=inc, phase=0.)
    pol = complex(raw['plus'][-1], -raw['cross'][-1])
    return abs(pol)/(2*energy)


def measure(name, seq, eta, target, t, inputs, inc=0., cuts=(2,3,4)):
    bound, _ = optimum(eta)
    row = dict(case=name, sample=seq, grid=len(t), angle_rad=inc, eta=eta,
               K_bound=bound, K_reference=target)
    for lmax in cuts:
        row['K_Lmax'+str(lmax)] = evaluate(t, inputs, lmax, inc)
    val = row['K_Lmax4']
    row['abs_error_Lmax4'] = abs(val-target)
    require(row['abs_error_Lmax4'] < 3.e-12, row)
    require(val <= bound + 3.e-12, (name, seq, val, bound))
    rows.append(row)
    return row


def run():
    t, f, g = pulses(513)
    # Counterexample independent of the numerical search over t in optimum().
    v = [2/sqrt(10), 0., 1/sqrt(2), 0., 1/sqrt(10)]
    eta, k = sphere([v])
    require(abs(eta+.2) < 2.e-14 and abs(k-sqrt(30)/15) < 2.e-14, 'fixed source')
    for n in (129, 513, 2049):
        ts, wave, _ = pulses(n)
        r = measure('fixed', n, -.2, sqrt(30)/15, ts, [a*wave for a in v])
        require(abs(r['K_Lmax2']-sqrt(30)/14) < 1.e-12, 'projected response')
        require(abs(r['K_Lmax3']-53*sqrt(30)/840) < 1.e-12, 'degree three projected response')
        require(r['K_Lmax2'] > r['K_bound'] > r['K_Lmax4'], 'failure of incomplete output')
        print('fixed n=%d, eta=-0.2   L2 %.12f   L3 %.12f   L4 %.12f   bound %.12f'
              % (n,r['K_Lmax2'],r['K_Lmax3'],r['K_Lmax4'],r['K_bound']))

    # Two conjugate m=+/-2 modes, equal power and zero integrated interference.
    # This tests the averaged angular distribution, not binary dynamics.
    system = [f-1j*g, 0*f, 0*f, 0*f, f+1j*g]
    for deg in range(0, 181, 10):
        inc = np.deg2rad(deg)
        exact = np.sin(inc)**2*(17+np.cos(inc)**2)/48
        measure('binary_pattern', deg, 0., exact, t, system, inc)
    # Sweep the one-dimensional extremal construction independently of the stored CSV.
    for i in range(-100, 101):
        eta = 2*i/300
        p = eta*1.5
        k, b = optimum(eta)
        vec = [sqrt((b-p)/2), 0., sqrt(1-b), 0., sqrt((b+p)/2)]
        measure('boundary', i, eta, k, t, [x*f for x in vec])
    # General complex quadrupoles. Two orthogonal temporal components give
    # a nontrivial positive mixture. The reference is direct sphere quadrature.
    rng = random.Random(730901)
    for i in range(64):
        a, b = [[complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(5)] for _ in range(2)]
        eta, k = sphere([a,b])
        measure('mixed', i, eta, k, t, [x*f+y*g for x,y in zip(a,b)])
    require(len(rows)==287, 'test count')
    for name in ('fixed','binary_pattern','boundary','mixed'):
        group=[r for r in rows if r['case']==name]
        e=max(r['abs_error_Lmax4'] for r in group)
        flags=sum(r['K_Lmax2']>r['K_bound']+1.e-10 for r in group)
        print('%s   n=%d   max abs difference (L4) %.3e   above bound (L2) %d' %
              (name,len(group),e,flags))
    print('Total: %d synthetic cases, %d GWMemory evaluations.' % (len(rows),3*len(rows)))
    print('K is dimensionless and energy-normalized. This is a code comparison, not a detector measurement.')
    if args.out:
        with args.out.open('w',newline='',encoding='utf-8-sig') as handle:
            w=csv.DictWriter(handle,fieldnames=rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)


if __name__ == '__main__':
    run()
