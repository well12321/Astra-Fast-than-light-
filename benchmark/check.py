"""Independent checks for the research note. Python 3.10+. Standard library only.
No inputs needed. Optional --curve reads the 203 samples in spin_boundary.csv.
No files are written. The numbers are first-order or leading-memory model outputs.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, cos, factorial, fsum, isclose, pi, prod, sin, sqrt
from pathlib import Path


def require(cond, what):
    if not cond:
        raise ArithmeticError(what)


def near(x, y, tol=2.e-13):
    require(isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y))


# 1. Time transfer. Integrate the full source slice via its exact polynomial moments.
# Only inside 4 <= u <= 130, so the entire slice is in the polynomial support.
def slice_jet(u, a, b, denominator, order):
    require(4 <= u <= 130, "The slice crosses an edge of the support.")
    # Expand (u-3+v)^a (131-u-v)^b. The Taylor coefficients are integers.
    lo = [comb(a, j)*(u-3)**(a-j) for j in range(a+1)]
    hi = [comb(b, j)*(131-u)**(b-j)*(-1)**j for j in range(b+1)]
    poly = [sum(lo[i]*hi[n-i] for i in range(max(n-b, 0), min(n, a)+1))
            for n in range(a+b+1)]
    scale = Q(4**32, denominator * 128**(a+b)) / (11*Q(4096, 45045))

    def raw_moment(j):
        # int_{-1}^{1} v^j (1-v^2)^11 dv, j even.
        return Q(2**12*factorial(11), prod(range(j+1, j+24, 2)))

    return [scale * sum(poly[k+j]*comb(k+j, k)*factorial(k)*raw_moment(j)
                        for j in range(0, a+b-k+1, 2)) for k in range(order+1)]


@lru_cache(None)
def primitives(u):
    v = slice_jet(u, 32, 32, 1, 2)
    i = slice_jet(u, 39, 31, 210, 4)
    w = [6*i[k+2]+42*i[k+1]+105*i[k]-v[k] for k in range(3)]
    direct = (72*i[4]-12*w[2], 480*i[3]-24*w[1],
              1620*i[2]-18*w[0], 3024*i[1], 2520*i[0])
    back = (24*i[3]-4*w[1], 204*i[2]-6*w[0], 672*i[1], 840*i[0])
    require(sum(back) == 4*v[1]+6*v[0]+210*i[0], "J surface")
    return direct, back


def leg(u, r, returning=False):
    coeff = primitives(u)[int(returning)]
    return sum(c / r**k for k, c in enumerate(coeff, 2+int(returning)))


def links():
    # All three rational numbers equal sqrt(6) times the corresponding L.
    x, y, z = (leg(75, r) for r in [1, 8, 16])
    require(y-x < z-x < 0 < z-y, "Positive subsegment")
    require((y-x)+(z-y) == z-x, "Additivity")
    abc = [float(k)/sqrt(6) for k in (y-x, z-x, z-y)]
    for p, q in zip(abc, [-1.9222285345464274, -1.9220831633157245, .0001453712307027946]):
        near(p, q)
    one = leg(67, 4) - leg(67, 1)
    # Emitted at u=67, reflected at b=4, received at u=73 to zeroth order.
    both = one + 3*(leg(67, 4, True) - leg(73, 1, True))
    near(float(one)/sqrt(6), -3.754900871952339)
    near(float(both)/sqrt(6), -6.438386504219034)
    print("D  u=75   L(1,8), L(1,16), L(8,16)", *(f"{k:+.13f}" for k in abc))
    print("D  u=67   L(1,4), echo(1,4)", f"{float(one)/sqrt(6):+.13f}",
          f"{float(both)/sqrt(6):+.13f}")


# 2. Leading null memory due to quadrupole radiation. q = cos(inclination)^2.
# Garfinkle 1605.06687, Eqs. (5),(17) and Agazie et al. 2307.13797, Eq. (4).
def binary_reference():
    # u is the cosine of the angle between emission and observer. The orbital
    # cosine is A+B cos(phi). F=1+6(A+B cos(phi))^2+(A+B cos(phi))^4.
    # Evaluate all azimuthal moments from <cos(phi)^(2j)> = C(2j,j)/4^j.
    def c(k):
        return Q(comb(2*k, k), 4**k)

    def moment(a, b):
        # average of u^(2a) (1-u^2)^b
        return sum((-1)**l*comb(b, l)*Q(1, 2*(a+l)+1) for l in range(b+1))

    def angular(q):
        den = num = Q(0)
        for power, coeff in enumerate((1, 6, 1)):
            for j in range(power+1):
                k = power-j
                term = coeff*comb(2*power, 2*j)*q**k*(1-q)**j*moment(k, j)
                den += term*c(j)
                # Odd powers integrate to zero. cos(2 phi) = 2 cos^2(phi)-1.
                num += term*(2*c(j+1)-c(j))
        return num, den

    # Both sides are polynomials of degree <=2 once den=16/5 is shown.
    for q in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)):
        num, den = angular(q)
        require(den == Q(16, 5), "Binary power")
        require(num/den == (1-q)*(17+q)/48, "Binary displacement")
        require(2*num/den == (1-q)*(17+q)/24, "Binary strain")
    n, d = angular(Q(0))
    print("Binary: edge-on K =", n/d, "  strain in the same units =", 2*n/d)
    print("Binary: fraction of zero-axial-momentum bound (edge-on) =", f"{float(n/d)*4/sqrt(3):.8f}")


# 3. The sharp envelope at any given axial momentum fraction, only for ell=2.
def optimum(eta):
    """Return (max |K|, t) for the all-m quadrupolar angular class."""
    p = 1.5*eta
    if abs(p) > 1:
        raise ValueError("Outside the quadrupole momentum range")
    if abs(p) == 1:
        return 0., 1.
    lo, hi = abs(p), 1.
    for _ in range(64):
        t = (lo+hi)/2
        root = sqrt((t-abs(p))*(t+abs(p)))
        slope = (1-t)*(5*root+4*t) - (5*t+3*p+4*root)*root
        if slope > 0:
            lo = t
        else:
            hi = t
    t = (lo+hi)/2
    root = sqrt((t-abs(p))*(t+abs(p)))
    return sqrt((1-t)*(5*t+3*p+4*root)/12), t


def sphere(modes):
    """Integrate the angular intensity directly, without building either matrix.
    Each vector is a time sample already weighted by sqrt(dt). The 8 azimuths
    integrate Fourier orders up to 6. The remaining polynomial is deg <= 5.
    """
    vals = []
    for u, w in [(-sqrt(3/5), 5/18), (0., 4/9), (sqrt(3/5), 5/18)]:
        z = (1+u)/2
        for j in range(8):
            phi = 2*pi*j/8
            basis = [sqrt(5*comb(4,k)*z**k*(1-z)**(4-k)) *
                     complex(cos((k-2)*phi), sin((k-2)*phi)) for k in range(5)]
            e = w/8 * fsum(abs(sum(v*b for v,b in zip(vec, basis)))**2 for vec in modes)
            vals.append((e, u*e, (1+u)*cos(2*phi)*e, (1+u)*sin(2*phi)*e))
    energy, axial, k1, k2 = [fsum(s) for s in zip(*vals)]
    near(energy, fsum(abs(v)**2 for row in modes for v in row))
    return axial/energy, abs(complex(k1, k2))/energy


def cutoff_identity():
    # m=-2,0,2 amplitudes 2/sqrt(10), 1/sqrt(2), 1/sqrt(10).
    # Divide by sqrt(30). Project the memory kernel on the output modes.
    def beta(a,b):
        return Q(factorial(a)*factorial(b),factorial(a+b+1))
    def moment(a,b):
        return (2*beta(a+1,b+3)+beta(a+3,b+1))/2
    full = 2*moment(1,0)
    through2 = 5*moment(1,1)
    through3 = through2+7*(2*moment(2,1)-moment(1,1))
    require((through2, through3, full)==(Q(1,14),Q(53,840),Q(1,15)), 'exact cutoffs')
    # The linear support bound at eta = -1/5 is 9 sqrt(3)/40.
    margin2 = 30*through2**2 - 3*Q(9,40)**2
    require(margin2 == Q(93,78400), 'analytic violation witness')
    print("Output cutoffs 2, 3, 4 in units of sqrt(30):", str(through2), str(through3), str(full))
    print("Square excess over the linear support bound:", str(margin2))


def envelope(curve):
    from random import Random
    near(optimum(0.)[0], sqrt(3)/4)
    near(optimum(.2)[0], sqrt(30)/12)
    worst = 0.
    for i in range(-100, 101):
        eta = (2*i)/300
        p = eta*1.5
        k, t = optimum(eta)
        vec = [sqrt((t-p)/2), 0., sqrt(1-t), 0., sqrt((t+p)/2)]
        a, b = sphere([vec])
        worst = max(worst, abs(a-eta), abs(b-k))
        near(eta, a)
        near(k, b)
    print("Envelope: 201 explicit patterns, max angular quadrature difference", f"{worst:.3e}")
    rng = Random(20261229)
    for k in range(1000):
        samples = [[complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(5)]
                   for _ in range(1+k%4)]
        eta, value = sphere(samples)
        require(value <= optimum(eta)[0]+2.e-13, "Mixed quadrupole")
    print("Envelope: 1000 deterministic mixed-mode tests within bound")
    if curve:
        with curve.open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        require(len(rows) == 203, "Use the original 203-row table")
        gaps = [abs(float(r["memory"]) - optimum(float(r["eta"]))[0]) for r in rows]
        print("Original matrix boundary:", len(gaps), "samples, max difference", f"{max(gaps):.3e}")
        require(max(gaps) < 5.e-12, "Boundary comparison")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--curve", type=Path, help="Optional matrix-solver sample file spin_boundary.csv")
    options = parser.parse_args()
    links()
    binary_reference()
    cutoff_identity()
    envelope(options.curve)
    print("All checks passed. These tests do not establish novelty or physical feasibility.")

