"""Floating point look at the scaled ground state (illustration and sanity check, not proof).

a = -r Q'/(d Q), T = (r/d)^2, P = T Q^(4/d), x = ln r:
    a' = d (P - T - a (m - a)),  (ln u)' = -4 a,  m = 1 - 2/d.
Checks the monotonicity and barrier lemmas of the paper, prints the peak S* of a P,
and gives the sector thresholds of L1.   usage: landscape_float.py d [d ...]
"""
import sys
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp


def solve(d, n=20001):
    m = 1 - 2 / d
    x0 = np.log(1e-3)
    x1 = np.log(2.0 * d + 20)

    def f(x, s):
        T = np.exp(2 * x) / d**2
        return [d * (T * np.expm1(min(s[1], 50.0)) - s[0] * (m - s[0])), -4 * s[0]]

    down = lambda x, s: f(x, s)[0]                       # a stops increasing: u(0) too small
    up = lambda x, s: s[0] - (np.exp(x) / d + 1.5)       # a leaves its asymptote: u(0) too big
    down.terminal = up.terminal = True
    down.direction, up.direction = -1, 1

    def run(u0, dense=False):
        r2 = np.exp(2 * x0)
        return solve_ivp(f, [x0, x1], [(u0 - 1) * r2 / d**2, np.log(u0) - 2 * (u0 - 1) * r2 / d**2],
                         method="LSODA", rtol=1e-11, atol=1e-13, events=[down, up], dense_output=dense)
    lo, hi = 1.5, 4.0 * d + 4
    for _ in range(52):
        mid = (lo + hi) / 2
        if len(run(mid).t_events[0]):
            lo = mid
        else:
            hi = mid
    s, s2 = run(lo, True), run(hi, True)
    x = np.linspace(x0, min(s.t[-1], s2.t[-1]), n)
    A, B = s.sol(x), s2.sol(x)
    k = np.argmax(np.abs(A[0] - B[0]) > 1e-4)            # keep the part where both shots agree
    k = max((k if k else n) * 49 // 50, 2)
    # Forward shooting is unstable at rate d in x, so beyond this point the shots are only a
    # starting guess: the final profile solves the two-point problem a = P - T at the left end,
    # a = r/d + (d-1)/(2d) + (d-1)(d-3)/(8dr) at the right end, with unknowns a and ln P.
    asym = lambda x: np.exp(x) / d + (d - 1) / (2 * d) + (d - 1) * (d - 3) / (8 * d * np.exp(x))
    X = np.unique(np.concatenate([x[:k:40], x[k - 1:k], np.linspace(x[k - 1], x1, 600)[1:]]))
    a = np.interp(X, x[:k], A[0][:k])
    out = X > x[k - 1]
    a[out] = asym(X[out]) + (a[~out][-1] - asym(x[k - 1])) * np.exp(-2 * (X[out] - x[k - 1]))
    L = np.interp(X, x[:k], A[1][:k] + 2 * x[:k] - 2 * np.log(d))
    dX = np.diff(X)
    j = np.searchsorted(X, x[k - 1])
    L[j + 1:] = L[j] + np.cumsum(((2 - 4 * a[1:]) * dX)[j:])
    sol = solve_bvp(lambda x, s: np.array([d * (np.exp(s[1]) - np.exp(2 * x) / d**2 - s[0] * (m - s[0])), 2 - 4 * s[0]]),
                    lambda p, q: np.array([p[0] - np.exp(p[1]) + np.exp(2 * x0) / d**2, q[0] - asym(x1)]),
                    X, np.array([a, L]), tol=1e-8, max_nodes=200000)
    if not sol.success:
        raise RuntimeError(f"d={d}: {sol.message}")
    x = np.linspace(x0, x1, n)
    a, L = sol.sol(x)
    T, P = np.exp(2 * x) / d**2, np.exp(L)
    return dict(d=d, m=m, u0=lo, x=x, r=np.exp(x), a=a, u=P / T, T=T, P=P,
                y=d * (P - T - a * (m - a)))

if __name__ == "__main__":
    for d in map(int, sys.argv[1:]):
        g = solve(d)
        a, y, P, T, m, e = g["a"], g["y"], g["P"], g["T"], g["m"], 1 / d
        S = a * P
        i = S.argmax()
        v = y - 2 * a * (2 * a - 1)
        w = (a > 1e-3)
        th = np.sqrt(2 * (1 + 4 * e) * S[i]) * d - (d - 2) / 2
        dT = [d * np.interp(q, a, T) for q in (0.25, 0.5, 0.75)]
        print("d=%d u0=%.4f amax=%.3f min(y-2P/(1+2/d))/a=%.2e min(y-2a(m-a))/a=%.2e signchanges(v)=%d a_c=%.4f "
              "S*=%.6f d(S*-4/27)=%.4f dT(1/4,1/2,3/4)=%.3f,%.3f,%.3f l_pot=%.4f"
              % (d, g["u0"], a[-1], ((y - 2 * P / (1 + 2 * e)) / a)[w].min(), ((y - 2 * a * (m - a)) / a)[w].min(),
                 (np.diff(np.sign(v[w])) != 0).sum(), a[i], S[i], d * (S[i] - 4 / 27), *dT, th), flush=True)
