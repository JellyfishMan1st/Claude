"""Exact arithmetic in the cyclotomic field Q(z), z = exp(i*pi/21).

Every point of the construction is stored as an integer vector c of length 12
meaning (1/DEN) * sum_j c[j] * z**j. Adding points is adding vectors, and two
points are at distance exactly 1 when their difference d satisfies
d * conj(d) == 1, which we test with integer polynomial arithmetic.
"""

from fractions import Fraction
from functools import reduce
from math import lcm

import numpy as np
import sympy as sp

N = 42                       # z is a primitive 42nd root of unity
DEG = 12                     # phi(42)
_x = sp.symbols("x")
PHI = sp.Poly(sp.cyclotomic_poly(N, _x), _x, domain=sp.QQ)

# POW[m] = coefficients of z**m reduced mod PHI, for 0 <= m < 2*N.
POW = np.zeros((2 * N, DEG), dtype=np.int64)
for m in range(2 * N):
    r = sp.Poly(_x**m, _x, domain=sp.QQ).rem(PHI)
    for (k,), c in r.terms():
        POW[m, k] = int(c)

Z = np.exp(1j * np.pi / 21) ** np.arange(DEG)   # numeric basis values


def frac_vec(expr_poly):
    """sympy Poly (mod PHI) -> list of 12 Fractions."""
    out = [Fraction(0)] * DEG
    for (k,), c in expr_poly.rem(PHI).terms():
        out[k] = Fraction(int(c.p), int(c.q))
    return out


def unit_ratio(a, b):
    """Exact z**a / (z**b - z**-b) as a vector of Fractions."""
    num = sp.Poly(_x ** (a % N), _x, domain=sp.QQ)
    den = sp.Poly(_x ** (b % N) - _x ** ((-b) % N), _x, domain=sp.QQ)
    inv = sp.invert(den.as_expr(), PHI.as_expr(), _x)
    return frac_vec(num * sp.Poly(inv, _x, domain=sp.QQ))


def root(m):
    """Exact z**m."""
    return [Fraction(int(v)) for v in POW[m % N]]


def common_den(vecs):
    return reduce(lcm, (f.denominator for v in vecs for f in v), 1)


def to_int(vecs, den):
    return np.array([[int(f * den) for f in v] for v in vecs], dtype=np.int64)


def to_complex(ivecs, den):
    return (np.asarray(ivecs, dtype=float) @ Z) / den


def conj(v):
    """Complex conjugate of integer vectors (rows): z**j -> z**(42-j)."""
    v = np.atleast_2d(v)
    idx = (N - np.arange(DEG)) % N
    return v @ POW[idx]


def mul(a, b):
    """Product of integer vectors (rows), reduced mod PHI."""
    a = np.atleast_2d(a)
    b = np.atleast_2d(b)
    full = np.zeros((a.shape[0], 2 * DEG - 1), dtype=object)
    for i in range(DEG):
        for j in range(DEG):
            full[:, i + j] += a[:, i].astype(object) * b[:, j].astype(object)
    out = np.zeros((a.shape[0], DEG), dtype=object)
    for m in range(2 * DEG - 1):
        out += full[:, m : m + 1] * POW[m].astype(object)
    return out


def is_unit(diffs, den):
    """Exact test that each row d (scaled by den) has |d/den| == 1."""
    n = mul(diffs, conj(diffs))
    target = np.zeros(DEG, dtype=object)
    target[0] = den * den
    return np.all(n == target, axis=1)
