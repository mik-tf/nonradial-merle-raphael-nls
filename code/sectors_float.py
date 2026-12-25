"""Floating point sector counts and thresholds (illustration, not proof).

In x = ln r the sector l of L_i is -h'' + (l + (d-2)/2)^2 h - c d^2 S(x) h with S = aP,
c = 2(1+4/d) for L1 and 2 for L2.  If -nu_k^2 are the negative eigenvalues of -h'' - c d^2 S h,
sector l has as many negative directions as there are nu_k > l + (d-2)/2.
Prints the threshold mu = nu_1 - (d-2)/2, the counts by sector and the total number of
negative directions with multiplicity.   usage: sectors_float.py d [d ...]
"""
import sys
from math import comb
import numpy as np
from scipy.linalg import eigh_tridiagonal
from landscape_float import solve


def dim_harm(d, l):
    return comb(d + l - 1, l) - (comb(d + l - 3, l - 2) if l >= 2 else 0)


def spectrum(d, n=48000):
    g = solve(d)
    X = np.linspace(g["x"][0] - 4, g["x"][-1] + 6, n)     # S is negligible on the added parts
    h = X[1] - X[0]
    S = np.interp(X, g["x"], g["a"] * g["P"], left=0, right=0)
    out = []
    for c in (2 * (1 + 4 / d), 2.0):
        w = eigh_tridiagonal(2 / h**2 - c * d * d * S, -np.ones(n - 1) / h**2,
                             eigvals_only=True, select="v", select_range=(-4.0 * d * d, 0))
        out.append(np.sqrt(-w))
    return out


def counts(d):
    res = []
    for nu in spectrum(d):
        q = nu - (d - 2) / 2
        c = [int((q > l).sum()) for l in range(int(max(q[0], 0)) + 1)]
        res.append((q[0], c, sum(n * dim_harm(d, l) for l, n in enumerate(c))))
    return res


if __name__ == "__main__":
    for d in map(int, sys.argv[1:]):
        (m1, c1, n1), (m2, c2, n2) = counts(d)
        print(f"d={d} L1: mu={m1:.4f} counts={c1} total={n1}  L2: mu={m2:.4f} counts={c2} total={n2}"
              f"  ln(total)/d={np.log(n1 + n2) / d:.5f}", flush=True)
