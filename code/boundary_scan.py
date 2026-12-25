#!/usr/bin/env python3
"""Floating-point scan on and near the edges of the hypotheses of every statement.

Evidence, not proof: no statement of the paper relies on this file. It shares no
code with the certificate or with the other scripts. The profile is computed by
shooting in r (d <= 20) and by two-sided matching in ln a (d >= 10); the sectors
are finite-difference matrices in x = ln r whose inertia is counted, with the
conditions entering through n_-(A on C-perp) = n_-(A) + n_+(C^T A^-1 C) - k.

Usage: boundary_scan.py            (one thread; prints a count per statement)
"""
import math, random, sys
from fractions import Fraction as Fr
import numpy as np
from mpmath import mp, mpf
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import kve

tally = {}
order = []


def chk(name, ok, what=""):
    """Record one test point of the statement `name`."""
    if name not in tally:
        tally[name] = [0, 0]
        order.append(name)
    tally[name][0] += 1
    if not ok:
        tally[name][1] += 1
        if tally[name][1] <= 5:
            print("  FAILED %s: %s" % (name, what), flush=True)


def say(s):
    print(s, flush=True)


# ---------------------------------------------------------------- profiles
class Profile:
    """a, y=a_x, T, P on a grid in x = ln r; Q relative to Q(0)."""


def shoot(d):
    """Bisection on u(0) for q = Q/Q(0), then the tail by the Riccati equation
    for p = Q'/Q, integrated backwards (stable) with the Bessel value at R."""
    e = 1 + 4 / d

    def run(u0, dense=False):
        f = lambda r, w: [w[1], w[0] - u0 * abs(w[0]) ** e * np.sign(w[0]) - (d - 1) / r * w[1]]
        zero = lambda r, w: w[0]
        turn = lambda r, w: w[1]
        zero.terminal = turn.terminal = True
        zero.direction, turn.direction = -1, 1
        r0 = 1e-4
        c = (1 - u0) / d
        s = solve_ivp(f, (r0, 60), [1 + c * r0 ** 2 / 2, c * r0], method="DOP853",
                      rtol=1e-12, atol=1e-30, events=(zero, turn), dense_output=dense)
        return (1 if len(s.t_events[0]) else -1), s

    lo, hi = 1.5, 3 * d + 12.0
    while hi - lo > 4e-16 * hi:
        mid = (lo + hi) / 2
        if mid in (lo, hi):
            break
        if run(mid)[0] > 0:
            hi = mid
        else:
            lo = mid
    A, B = run(lo, True)[1], run(hi, True)[1]
    rr = np.linspace(1, min(A.t[-1], B.t[-1]) * 0.999, 4000)
    pa, pb = A.sol(rr), B.sol(rr)
    bad = np.abs(pa[1] / pa[0] - pb[1] / pb[0]) > 1e-7
    r1 = rr[np.argmax(bad)]
    R = 75.0
    q1 = A.sol(r1)[0]
    nu = (d - 2) / 2
    pR = -kve(nu + 1, R) / kve(nu, R)
    g = np.linspace(r1, R, 6000)
    lu = math.log(lo) + 4 / d * math.log(q1) - 4 / d * (g - r1)
    for _ in range(40):
        U = CubicSpline(g, np.exp(lu))
        s = solve_ivp(lambda r, p: 1 - U(r) - p * p - (d - 1) * p / r, (R, r1), [pR],
                      rtol=1e-12, atol=1e-13, t_eval=g[::-1])
        p = s.y[0][::-1]
        I = CubicSpline(g, p).antiderivative()
        new = math.log(lo) + 4 / d * (math.log(q1) + I(g) - I(r1))
        step = np.max(np.abs(new - lu))
        lu = new
        if step < 1e-12:
            break
    jump = abs(p[0] - A.sol(r1)[1] / q1)
    pt, lt = CubicSpline(g, p), CubicSpline(g, lu)

    def grid(x):
        r = np.exp(x)
        P_ = np.empty_like(r)
        lnq = np.empty_like(r)
        i, j = r < 1e-4, r > r1
        k = ~(i | j)
        c = (1 - lo) / d
        P_[i], lnq[i] = c * r[i], c * r[i] ** 2 / 2
        w = A.sol(r[k])
        P_[k], lnq[k] = w[1] / w[0], np.log(w[0])
        P_[j], lnq[j] = pt(r[j]), (lt(r[j]) - math.log(lo)) * d / 4
        o = Profile()
        o.d, o.x, o.r, o.u0 = d, x, r, lo
        o.a, o.T = -r * P_ / d, (r / d) ** 2
        o.lnq, o.P = lnq, o.T * lo * np.exp(4 / d * lnq)
        o.y = d * (o.P - o.T - o.a * (1 - 2 / d - o.a))
        o.S = o.a * o.P
        return o
    return grid, lo, jump


class TwoSided:
    """The ground state as a curve over s = ln a, Y = a_x/a, for d >= 10."""

    def __init__(self, d, top=1.6):
        self.d, self.m = d, 1 - 2 / d
        self.s0, self.sm, self.s1 = math.log(1e-7), math.log(0.5), math.log(top)
        top_a = top

        def back(lT):
            T = math.exp(lT)
            Y = 2 * (self.m - top_a) + 4 * T / (2 * top_a - 1)
            return self._run(self.s1, self.sm, Y, lT)

        def forw(lk):
            return self._run(self.s0, self.sm, 2.0, self.s0 + lk)

        # forward family: T/a -> 1/(u0-1).  For each trial, match T, compare Y.
        def gap(lk, keep=False):
            F = forw(lk)
            Tm = F.y[1, -1]
            lo, hi = math.log(top_a * (top_a - self.m) * 0.5 + 1e-9), math.log(4 * top_a ** 2)
            # smallest admissible T at the top: Y must stay positive on the way down
            fun = lambda lT: self._end(back, lT) - Tm
            a, b = lo, hi
            for _ in range(200):
                c = (a + b) / 2
                if fun(c) > 0:
                    b = c
                else:
                    a = c
                if b - a < 1e-14 * max(1, abs(b)):
                    break
            B = back((a + b) / 2)
            if keep:
                return F, B
            return F.y[0, -1] - B.y[0, -1]
        g = lambda u0: gap(-math.log(u0 - 1))
        a, b = 2 * d - 0.5, 2 * d + 1.0
        a, b = (a, b) if d >= 30 else (2 * d - 3.0, 2 * d + 3.0)
        self.u0 = brentq(g, a, b, xtol=1e-13 * d, rtol=1e-14)
        self.F, self.B = gap(-math.log(self.u0 - 1), True)
        self.miss = max(abs(self.F.y[0, -1] - self.B.y[0, -1]), abs(self.F.y[1, -1] - self.B.y[1, -1]))

    def _end(self, back, lT):
        B = back(lT)
        return B.y[1, -1] if B.status == 0 else -1e9

    def _run(self, s, t, Y, lT):
        d, m = self.d, self.m

        def f(s, w):
            a, T, Y = math.exp(s), math.exp(w[1]), w[0]
            return [d * ((1 - 2 * a) * (2 * (m - a) - Y) - 4 * T) / Y + 4 * (1 - a) - Y, 2 / Y]
        stop = lambda s, w: w[0] - 1e-3
        stop.terminal = True
        return solve_ivp(f, (s, t), [Y, lT], method="LSODA", rtol=1e-12, atol=1e-13,
                         events=stop, dense_output=True)

    def at(self, a):
        """y, T, P, S at the given values of a."""
        a = np.asarray(a, float)
        s = np.log(a)
        w = np.where(s <= self.sm, self.F.sol(np.minimum(s, self.sm)), self.B.sol(np.maximum(s, self.sm)))
        y, T = w[0] * a, np.exp(w[1])
        P = T + a * (self.m - a) + y / self.d
        return y, T, P, a * P


# ----------------------------------------------------------------- sectors
def pivots(D, e):
    """Number of negative pivots of the tridiagonal matrix (D, e)."""
    n, q = 0, 1.0
    e2 = np.concatenate([[0.0], e * e]).tolist()
    for a, b in zip(D.tolist(), e2):
        q = a - b / q
        if q == 0:
            q = -1e-300
        n += q < 0
    return n


def matrix(pr, op, l, dl):
    """Finite differences for (1-dl)(eta_x^2 + k^2 eta^2) + r^2 V eta^2 - dl r^2 e^-r eta^2."""
    d, x = pr.d, pr.x
    h = x[1] - x[0]
    k = l + (d - 2) / 2
    c = 2 * (1 + 4 / d) if op == 1 else 2.0
    q = (1 - dl) * k * k - c * d * d * pr.S - dl * pr.r ** 2 * np.exp(-pr.r)
    w = np.full(len(x), h)
    w[0] = w[-1] = h / 2
    D = w * q + 2 * (1 - dl) / h
    D[0] -= (1 - dl) / h
    D[-1] -= (1 - dl) / h
    D[0] += (1 - dl) * k
    D[-1] += (1 - dl) * k
    return D, np.full(len(x) - 1, -(1 - dl) / h), w


def weights(pr, op, l):
    """The conditions (4), (6) of the sector as vectors against eta."""
    d, a = pr.d, pr.a
    Q = np.exp(pr.lnq)                       # Q/Q(0), the scale of Table 3
    L = d / 2 * (1 - 2 * a) * Q
    if op == 1:
        F = {0: [Q, L], 1: [Q], 2: [Q]}.get(l, [])
    else:
        F = {0: [L, (d / 2) ** 2 * (1 - 2 * a) ** 2 * Q - d * pr.y * Q], 1: [-d * a * Q / pr.r ** 2]}.get(l, [])
    return [f * pr.r ** (l + (d + 2) / 2) for f in F]


def sector(pr, op, l, dl, cond=True):
    """(n_-(A), n_- under the conditions, K)."""
    D, e, w = matrix(pr, op, l, dl)
    n = pivots(D, e)
    C = weights(pr, op, l) if cond else []
    if not C:
        return n, n, None
    C = np.array(C).T * w[:, None]
    ab = np.zeros((3, len(D)))
    ab[0, 1:] = ab[2, :-1] = e
    ab[1] = D
    K = C.T @ solve_banded((1, 1), ab, C)
    ev = np.linalg.eigvalsh((K + K.T) / 2 / np.sqrt(np.outer(np.abs(np.diag(K)), np.abs(np.diag(K)))))
    return n, n + int((ev > 0).sum()) - len(ev), K


def zeros(pr, op, l, dl):
    """Zeros of the regular solution of (20), by Numerov's method in x."""
    d, x = pr.d, pr.x
    h2 = (x[1] - x[0]) ** 2 / 12
    k = l + (d - 2) / 2
    c = 2 * (1 + 4 / d) if op == 1 else 2.0
    q = k * k - (c * d * d * pr.S + dl * pr.r ** 2 * np.exp(-pr.r)) / (1 - dl)
    f = (1 - h2 * q).tolist()
    u, v, n = 1.0, math.exp(k * (x[1] - x[0])), 0
    for i in range(1, len(f) - 1):
        t = ((12 - 10 * f[i]) * v - f[i - 1] * u) / f[i + 1]
        n += t * v < 0
        u, v = v, t
        if abs(v) > 1e100:
            u, v = u * 1e-100, v * 1e-100
    return n


ROWS = [(1, 0), (1, 1), (1, 2), (1, 3), (2, 0), (2, 1), (2, 2)]
XG = np.linspace(-6.0, math.log(70.0), 2601)
XF = np.linspace(-6.0, math.log(70.0), 5201)


def count(op, prof_d, S, x, l):
    """n_- of a sector without conditions, from S on a grid (Dirichlet ends)."""
    d = prof_d
    h = x[1] - x[0]
    k = l + (d - 2) / 2
    c = 2 * (1 + 4 / d) if op == 1 else 2.0
    return pivots(h * h * (k * k - c * d * d * S) + 2, np.full(len(x) - 1, -1.0))


# =================================================================== small d
say("profiles by shooting, d = 2..20")
G = {}
for d in range(2, 21):
    G[d], u0, jump = shoot(d)
    ref = {11: 22.36733886575, 12: 24.34467018838}.get(d)
    if ref:
        chk("profile", abs(u0 - ref) < 1e-9, "u(0), d=%d: %r" % (d, u0))
        say("  d=%d: u(0)=%.12f, mismatch of Q'/Q at the junction %.1e" % (d, u0, jump))
    chk("profile", jump < 1e-5, "junction d=%d %.1e" % (d, jump))

say("Theorem repair, Proposition cert: d = 11, 12, all delta up to the edge")
EDGE = {11: 1 / 100, 12: 1 / 500}
TABLE2 = {(1, 0): 2, (1, 1): 1, (1, 2): 1, (1, 3): 0, (2, 0): 1, (2, 1): 1, (2, 2): 0}
TABLE3 = {11: (-1.1322, 3.70484, -14.05291, -2153.368, -155.5372, -223.6635),
          12: (-2.042264, 7.361257, -24.87828, -3530.641, -376.983, -302.248)}
for d in (11, 12):
    pr, fine = G[d](XG), G[d](XF)
    ed = EDGE[d]
    dls = [0.0] + [ed * 10.0 ** -k for k in range(1, 12)] + [ed * (1 - 10.0 ** -k) for k in range(1, 9)] \
        + [ed * j / 12 for j in range(1, 12)] + [ed]
    for dl in dls:
        for op, l in ROWS:
            n, nc, K = sector(pr, op, l, dl)
            chk("thm:repair", nc == 0, "d=%d delta=%g L%d l=%d: n_-=%d" % (d, dl, op, l, nc))
        chk("thm:repair (fewer conditions fail)", sector(pr, 1, 2, dl, False)[0] >= 1, "d=%d delta=%g" % (d, dl))
        for l in (4, 5):
            chk("thm:repair", sector(pr, 1, l, dl)[1] == 0, "L1 l=%d" % l)
            chk("thm:repair", sector(pr, 2, l - 1, dl)[1] == 0, "L2 l=%d" % (l - 1))
    for op, l in ROWS:
        z = TABLE2[op, l]
        chk("prop:cert (zeros)", zeros(fine, op, l, ed) <= z, "d=%d L%d l=%d" % (d, op, l))
        chk("prop:cert (zeros)", sector(pr, op, l, ed)[0] <= z, "inertia d=%d L%d l=%d" % (d, op, l))
    got = []
    KK = {}
    for op, l in ROWS:
        K1, K2 = sector(pr, op, l, ed)[2], sector(fine, op, l, ed)[2]
        KK[op, l] = None if K1 is None else (4 * K2 - K1) / 3
    al = {11: 7.721, 12: 8.573}[d]
    k0 = KK[2, 0]
    got = [KK[1, 0][0, 0], np.linalg.det(KK[1, 0]), KK[1, 1][0, 0], KK[1, 2][0, 0],
           al * al * k0[0, 0] + 2 * al * k0[0, 1] + k0[1, 1], KK[2, 1][0, 0]]
    for g, t in zip(got, TABLE3[d]):
        chk("prop:cert (Table 3)", abs(g / t - 1) < 2e-4, "d=%d got %.7g table %.7g" % (d, g, t))
    say("  d=%d Table 3 by finite differences: %s" % (d, " ".join("%.7g" % g for g in got)))
    # where does the statement stop being true?  (the paper claims no optimum)
    lo, hi = ed, 0.9
    fails = lambda t: any(sector(pr, op, l, t)[1] > 0 for op, l in ROWS)
    chk("delta above the edge", fails(0.5), "d=%d delta=1/2 is not refused" % d)
    for _ in range(14):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if fails(mid) else (mid, hi)
    say("  d=%d: the scan first fails near delta = %.5f (theorem: %g)" % (d, hi, ed))
    chk("delta above the edge", lo > ed, "d=%d" % d)

say("Corollary range: d = 2..20")
for d in range(2, 21):
    pr = G[d](XG)
    if d <= 12:
        for dl in (0.0, 1e-9, 1e-7, 1e-6, 1e-5):
            for op, l in ROWS:
                nc = sector(pr, op, l, dl)[1]
                chk("cor:range (d <= 12 holds)", nc == 0, "d=%d delta=%g L%d l=%d: %d" % (d, dl, op, l, nc))
    else:
        for dl in (0.0, 1e-9, 1e-6, 1e-3, 1e-2, 0.1):
            chk("cor:range (d >= 13 fails)", sector(pr, 1, 0, dl)[1] >= 1, "d=%d delta=%g" % (d, dl))

say("Lemma index: sectors for many delta, and random Jacobi matrices")
for d in (5, 10, 11, 12, 13, 20):
    pr = G[d](XG)
    for dl in (0.0, 1e-6, 2e-3, 1e-2, 0.1, 0.3):
        for op, l in ROWS:
            chk("lem:index (part 1)", zeros(pr, op, l, dl) == sector(pr, op, l, dl, False)[0],
                "d=%d delta=%g L%d l=%d" % (d, dl, op, l))
rng = np.random.default_rng(58)
used = 0
while used < 300:
    N, k = 40, int(rng.integers(1, 4))
    A = np.diag(rng.uniform(0, 4, N))
    A += np.diag(e := -rng.uniform(0.2, 1.5, N - 1), 1) + np.diag(e, -1)
    ev = np.linalg.eigvalsh(A)
    z = int(rng.integers(0, 4))
    A -= (ev[z] - 10.0 ** -rng.uniform(1, 9)) * np.eye(N)     # eigenvalue z+1 just above 0
    C = rng.normal(size=(N, k)) + 6 * np.linalg.eigh(A)[1][:, :k] @ rng.normal(size=(k, k))
    K = C.T @ np.linalg.solve(A, C)
    if (np.linalg.eigvalsh(K) < 0).sum() < z:
        continue
    used += 1
    B = np.linalg.svd(C.T)[2][k:].T
    chk("lem:index (part 2, matrices)", np.linalg.eigvalsh(B.T @ A @ B)[0] > -1e-11, "random case")

# ================================================================ identities
say("identities (12)-(15), exact rational arithmetic")
R = random.Random(58)
for i in range(200):
    d = [5, 6, 11, 12, 13, 1000][i % 6] if i < 60 else R.randint(5, 5000)
    a = [Fr(1, 4), Fr(1, 2), Fr(2, 3), Fr(3, 4), 1 - Fr(2, d)][i % 5] if i < 60 else Fr(R.randint(1, 3000), 1000)
    T = Fr(R.randint(0, 2000), 1000)
    P = Fr(R.randint(0, 4000), 1000)
    m = 1 - Fr(2, d)
    y = d * (P - T - a * (m - a))
    yx = d * (2 * (1 - 2 * a) * P - 2 * T - (m - 2 * a) * y)
    f12 = lambda y: d * ((1 - 2 * a) * (2 * a * (m - a) - y) - 4 * a * T) + 4 * (1 - a) * y
    chk("identity (12)", yx == f12(y), "")
    z = y - 2 * a * (m - a)
    chk("identity (13)", f12(y) - 2 * (m - 2 * a) * y == -d * (1 - 2 * a) * z - 4 * a * d * T + (2 + Fr(4, d)) * y, "")
    yv = 2 * a * (2 * a - 1)
    s = (1 - Fr(4, d)) * (2 * a - 1) * (3 * a - 2) - 2 * T
    chk("identity (15)", f12(yv) - (8 * a - 2) * yv == 2 * a * d * s, "")
    chk("identity (14)", a * (T + a * (m - a) + yv / d) == a * T + (1 - Fr(4, d)) * a * a * (1 - a), "")
    a1 = max(a, Fr(2, 3))
    top = (1 - Fr(4, d)) * (2 * a1 - 1) * (3 * a1 - 2) / 2
    for T1, y1 in ((top, 2 * a1 * (2 * a1 - 1)), (top * Fr(R.randint(0, 99), 100), 2 * a1 * (2 * a1 - 1) * Fr(R.randint(100, 300), 100))):
        chk("bound for s_x", (1 - Fr(4, d)) * (12 * a1 - 7) * y1 - 4 * T1 >= 4 * (1 - Fr(4, d)) * (2 * a1 - 1) ** 2 * (3 * a1 - 1), "a=%s d=%d" % (a1, d))
    y9 = 9 * a * a
    chk("identity for w_x", f12(y9) - 18 * a * y9 == d * ((2 * a - 1) * a * (11 * a - 2 * m) - 4 * a * T) + 36 * a * a * (1 - a) - 162 * a ** 3, "")

# ================================================================== the well
say("the well, d = 5..20 by shooting in r")


def well(d, a, y, T, P, S, u0):
    """Lemmas below, onewell, T on points sorted by a."""
    m = 1 - 2 / d
    for i in range(len(a)):
        A, Y, t, p = a[i], y[i], T[i], P[i]
        tag = "d=%d a=%.6g" % (d, A)
        chk("lem:below", Y > 0 and Y > 2 * A * (m - A) and S[i] > A * A * (m - A), tag)
        chk("Pohozaev", A * A - m * A - t + p / (1 + 2 / d) > 0, tag + " %.3e" % (A * A - m * A - t + p / (1 + 2 / d)))
        if A <= 0.5:
            chk("lem:T (y <= 4a-2a^2)", Y <= (4 * A - 2 * A * A), tag + " %.3e" % (Y - 4 * A + 2 * A * A))


def onewell(d, a, y, T, S, name="lem:onewell"):
    v = y - 2 * a * (2 * a - 1)
    sg = v > 0
    ch = np.nonzero(sg[1:] != sg[:-1])[0]
    chk(name + " (one critical point)", len(ch) == 1 and sg[0], "d=%d: %d sign changes" % (d, len(ch)))
    i = ch[0]
    w = v[i] / (v[i] - v[i + 1])
    ac, Tc = a[i] + w * (a[i + 1] - a[i]), T[i] + w * (T[i + 1] - T[i])
    chk(name + " (a_c > 1/2)", ac > 0.5, "d=%d" % d)
    f14 = ac * Tc + (1 - 4 / d) * ac ** 2 * (1 - ac)
    chk(name + " (14)", abs(f14 / S.max() - 1) < 1e-4, "d=%d %.8g %.8g" % (d, f14, S.max()))
    ok = (a > 0.5) & (2 * T <= (1 - 4 / d) * (2 * a - 1) * (3 * a - 2))
    for A in a[ok][:12]:                       # the first ones are the edge
        chk(name + " (a_c <= a_0)", ac <= A, "d=%d a0=%.5f a_c=%.5f" % (d, A, ac))
    return ac, Tc, S.max()


for d in range(5, 21):
    gx = np.linspace(-7, 3.6, 4001)
    pr = G[d](gx)
    i = np.arange(0, 4001, 80)
    well(d, pr.a[i], pr.y[i], pr.T[i], pr.P[i], pr.S[i], pr.u0)
    onewell(d, pr.a, pr.y, pr.T, pr.S)
    m = 1 - 2 / d
    lT = CubicSpline(np.log(pr.a), np.log(pr.T))
    T4 = math.exp(lT(math.log(0.25)))
    chk("lem:T (dT(1/4) < 6.68)", d * T4 < 6.68, "d=%d %.4f" % (d, d * T4))
    for a0 in [0.25, 0.25 * (1 + 1e-6), 0.26, 0.3, 0.4, 0.5, 0.55] + [m - (m - 0.25) * 10.0 ** -k for k in range(1, 7)]:
        if 0.25 <= a0 < m:
            rhs = T4 * (a0 * (m - 0.25) / (0.25 * (m - a0))) ** (1 / m)
            chk("lem:T (16)", math.exp(lT(math.log(a0))) <= rhs * (1 + 1e-9), "d=%d a0=%g" % (d, a0))
    sm = pr.S.max()
    for op, c in ((1, 2 * (1 + 4 / d)), (2, 2.0)):
        k = math.sqrt(c * d * d * sm)            # equality, as a real degree
        for f in (1.0, 1 + 1e-9, 1 + 1e-3):
            chk("prop:centrifugal", count(op, d, pr.S, pr.x, f * k - (d - 2) / 2) == 0, "d=%d op=%d" % (d, op))
        l = math.ceil(k - (d - 2) / 2)
        chk("prop:centrifugal", count(op, d, pr.S, pr.x, l) == 0, "d=%d op=%d l=%d" % (d, op, l))
    S1 = 2 * (1 + 4 / d) * d * d * sm
    l0 = max(0, math.floor(math.sqrt(S1) - (d - 2) / 2) + 1)
    k2 = (l0 + (d - 2) / 2) ** 2
    dl = 0.999 * (k2 - S1) / (k2 + 4 * math.exp(-2))   # the delta of the proof, just inside
    for l in range(l0, l0 + 3):
        for op in (1, 2):
            chk("prop:centrifugal (one delta)", sector(G[d](XG), op, l, dl, False)[0] == 0, "d=%d l=%d" % (d, l))

say("Table 1, d = 10, 11, 12, 20 by shooting; 20, 40, 80 by matching")
LAM = math.sqrt(8 / 27) - 0.5
TAB = {10: (1.987, [2, 1], 0.970, [1]), 11: (2.038, [2, 1, 1], 1.016, [1, 1]), 12: (2.089, [2, 1, 1], 1.062, [1, 1]),
       20: (2.475, [3, 2, 1], 1.425, [2, 1]), 40: (3.389, [3, 3, 2, 1], 2.320, [2, 2, 1]),
       80: (5.178, [5, 4, 3, 2, 2, 1], 4.099, [4, 3, 2, 1, 1])}


def table1(d, S, x):
    for op, mu, prof in ((1,) + TAB[d][:2], (2,) + TAB[d][2:]):
        got = [count(op, d, S, x, l) for l in range(len(prof) + 1)]
        chk("Table 1", got == prof + [0], "d=%d L%d %s" % (d, op, got))
        chk("Table 1", count(op, d, S, x, mu - 0.0008) == 1 and count(op, d, S, x, mu + 0.0008) == 0, "mu d=%d L%d" % (d, op))


for d in (10, 11, 12, 20):
    pr = G[d](np.linspace(-6, 4.2, 8001))
    table1(d, pr.S, pr.x)

# =================================================================== large d
say("two-sided matching for large d")


def phase(kap):
    """Limit of n_-/d for k/d = kap: the phase integral of the well a^2(1-a), dx = da/(2a(1-a))."""
    a = np.linspace(0, 1, 400002)[1:-1]
    return float(np.sum(np.sqrt(np.maximum(2 * a * a * (1 - a) - kap * kap, 0)) / (2 * a * (1 - a))) * (a[1] - a[0]) / math.pi)


def resample(t, n):
    """S on a uniform grid in x, from the curve over a."""
    a = np.concatenate([np.exp(np.linspace(math.log(1e-3), math.log(0.05), 1500)), np.linspace(0.05, 1.55, 24000)[1:]])
    y, T, P, S = t.at(a)
    x = 0.5 * np.log(T)
    g = np.linspace(x[0], x[-1], n)
    return g, CubicSpline(x, S)(g)


mp.dps = 40
first18 = None
for d in (11, 12, 20, 40, 80, 160, 320, 640, 999, 1000, 1001, 1500, 2000, 3000, 5000, 7000, 10000):
    t = TwoSided(d)
    m = 1 - 2 / d
    if d in G:
        _, u0, _ = G[d], None, None
        chk("profile", abs(t.u0 - G[d](XG[:2]).u0) < 1e-5, "two methods, d=%d %.9f" % (d, t.u0))
    chk("profile", t.miss < 1e-6, "matching d=%d %.1e" % (d, t.miss))
    a = np.concatenate([10.0 ** -np.arange(5.0, 1.0, -0.5), np.linspace(0.12, 1.5, 30), [0.25, 0.4, 0.5, 2 / 3, 0.75, m, m * (1 + 1e-6), m * (1 - 1e-6)]])
    y, T, P, S = t.at(a)
    well(d, a, y, T, P, S, t.u0)
    fa = np.linspace(0.3, 1.5, 24001)
    fy, fT, fP, fS = t.at(fa)
    ac, Tc, sm = onewell(d, fa, fy, fT, fS)
    T4 = float(t.at([0.25])[1][0])
    chk("lem:T (dT(1/4) < 6.68)", d * T4 < 6.68, "d=%d %.4f" % (d, d * T4))
    for a0 in [0.25, 0.250001, 0.3, 0.4, 0.5, 0.6, 0.75] + [m - (m - 0.25) * 10.0 ** -k for k in range(1, 7)]:
        chk("lem:T (16)", float(t.at([a0])[1][0]) <= T4 * (a0 * (m - 0.25) / (0.25 * (m - a0))) ** (1 / m) * (1 + 1e-9), "d=%d a0=%g" % (d, a0))
    x, SS = resample(t, max(8001, 12 * d + 1))
    if d in TAB:
        table1(d, SS, x)
    chk("max S > 4/27-8/(9d)", sm > 4 / 27 - 8 / (9 * d), "d=%d" % d)
    w = (fa >= 0.6) & (fa <= 0.75)
    r18 = float((fy[w] / (9 * fa[w] ** 2)).max())
    if d >= 40:
        chk("bound (18), sampled", r18 < 1, "d=%d ratio %.3f" % (d, r18))
    note = ""
    if d >= 1000:
        T34 = float(t.at([0.75])[1][0])
        chk("lem:T (T(3/4) <= 61/d)", T34 <= 61 / d, "d=%d" % d)
        chk("bound (17)", sm <= 4 / 27 * (1 - 4 / d) + 45.75 / d, "d=%d" % d)
        chk("proof of (i): a_c <= 3/4", ac <= 0.75, "d=%d" % d)
        l = math.ceil(LAM * d + 86)
        for j in (l, l + 1, l + 10):
            for op in (1, 2):
                chk("thm:asym (i)", count(op, d, SS, x, j) == 0, "d=%d l=%d L%d" % (d, j, op))
        chk("thm:asym (i)", 2 * (1 + 4 / d) * d * d * sm < (l + (d - 2) / 2) ** 2, "pointwise d=%d" % d)
        lo = max(j for j in range(0, l) if count(1, d, SS, x, j) > 0)
        note = ", last negative degree of L1 %d, lambda_* d = %.1f" % (lo, LAM * d)
        for A, B in ((0.4, 0.192), (0.9, 0.162)):
            chk("proof of (iii), sampled", 2 * (1 + 4 / d) * float(t.at([A])[3][0]) <= 0.2, "S at a=%g d=%d" % (A, d))
        ln = 0.5 * math.log(float(t.at([0.9])[1][0]) / float(t.at([0.4])[1][0]))
        chk("proof of (iii), sampled", ln < 1.4, "length of I d=%d %.4f" % (d, ln))
        for f in (0.0, 0.25, 0.5, 0.75, 0.9):
            c = [count(op, d, SS, x, math.floor(f * LAM * d)) / d for op in (1, 2)]
            w = phase(math.floor(f * LAM * d) / d + 0.5 - 1 / d)
            chk("thm:asym (ii), sampled", min(c) > 0 and max(abs(q - w) for q in c) * d < 2,
                "d=%d lambda=%.2f lambda_*: %s, phase integral %.5f" % (d, f, c, w))
    say("  d=%d: u(0)=%.6f, matching error %.0e, a_c=%.5f, max S=%.7f, y/9a^2 <= %.3f%s" % (d, t.u0, t.miss, ac, sm, r18, note))

say("Theorem asym (i): the chain of inequalities at 40 digits, d >= 1000")
lam = mp.sqrt(mpf(8) / 27) - mpf(1) / 2
for i in range(250):
    d = 1000 + i if i < 100 else int(mpf(10) ** (3 + mpf(i - 99) / 10))
    D = mpf(d)
    S = mpf(4) / 27 * (1 - 4 / D) + mpf("45.75") / D
    lhs = 2 * (1 + 4 / D) * D ** 2 * S
    m1 = mpf(8) / 27 * D ** 2 + mpf("91.5") * D + 366
    m2 = mpf(8) / 27 * D ** 2 + mpf("91.9") * D
    l = mp.ceil(lam * D + 86)
    ok = lhs <= m1 <= m2 and mp.sqrt(m2) < mp.sqrt(mpf(8) / 27) * D + mpf("84.5") and lhs < (lam * D + 86 + (D - 2) / 2) ** 2 <= (l + (D - 2) / 2) ** 2
    chk("chain (17) to (i)", ok, "d=%d" % d)
    chk("chain at a=3/4", 2 * 61 / D <= (1 - 4 / D) / 8 and 1 - 2 / D >= mpf("0.998"), "d=%d" % d)

say("Theorem asym (iii): growth of (19), exact integers")
h = (1 + lam) * mp.log(1 + lam) - lam * mp.log(lam)
prev = None
for d in (100, 300, 1000, 3000, 10000, 30000, 100000):
    l = int(lam * d)
    D = math.comb(d + l - 1, l) - math.comb(d + l - 3, l - 2)
    g = mp.log(D) / d
    chk("thm:asym (iii), sampled", g < h and (prev is None or g > prev), "d=%d" % d)
    chk("thm:asym (iii), sampled", (h - g) * d < 8 * mp.log(d), "d=%d" % d)
    prev = g
say("  h = %s, ln D/d at d = 100000: %s" % (mp.nstr(h, 8), mp.nstr(g, 8)))
for d in (2, 3, 5, 11, 12, 13, 100, 1000):
    D = [math.comb(d + l - 1, l) - (math.comb(d + l - 3, l - 2) if l > 1 else 0) for l in range(60)]
    chk("(19) and the count in (6)", all(a < b or (d == 2 and a == b) for a, b in zip(D[1:], D[2:])) and D[2] == (d - 1) * (d + 2) // 2, "d=%d" % d)

say("")
tot = bad = 0
for k in order:
    n, f = tally[k]
    tot, bad = tot + n, bad + f
    say("%-44s %6d points %4d failures" % (k, n, f))
say("%-44s %6d points %4d failures" % ("total", tot, bad))
sys.exit(1 if bad else 0)
