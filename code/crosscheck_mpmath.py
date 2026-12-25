"""Independent check of repair_cert.c in mpmath: Taylor steps, 75 digits, no interval code, no shared code.

For d = 11, 12 it shoots the ground state, solves every sector of repair_cert.c again, and tests
that each number lies in the certified interval and that each zero count agrees.
usage: crosscheck_mpmath.py d del_num del_den CERT_OUTPUT_FILE
"""
import os
import re
import sys
from mpmath import mp, mpf, fdot, exp

mp.dps = 75
NT, END = 28, 64                                          # Taylor order, end of the integration


def grid(end):
    r = [mpf(0)]
    while r[-1] < end:
        r.append(r[-1] + (mpf(1) / 16 if r[-1] < 2 else mpf(1) / 8 if r[-1] < 8 else mpf(1) / 4))
    return r


def conv(a, b, k):
    return fdot(zip(a[:k + 1], b[k::-1]))


def horner(c, h):
    s = mpf(0)
    for q in reversed(c):
        s = s * h + q
    return s


def ground(d, u0, end, keep=False):
    """series of p = Q'/Q, u, B = Q/Q(0), w = 1/r on each step; returns the series, or the side on which the shot misses"""
    g, out, p0, u, B0 = grid(end), [], mpf(0), u0, mpf(1)
    for a, b in zip(g, g[1:]):
        p, U, B = [p0], [u], [B0]
        w = [(-1) ** k / a ** (k + 1) for k in range(NT)] if a else None
        for k in range(NT - 1):
            t = (1 if k == 0 else 0) - U[k] - conv(p, p, k)
            p.append(t / (k + d) if not a else (t - (d - 1) * conv(w, p, k)) / (k + 1))
            U.append(mpf(4) / d * conv(p, U, k) / (k + 1))
            B.append(conv(p, B, k) / (k + 1))
        h = b - a
        p0, u, B0 = horner(p, h), horner(U, h), horner(B, h)
        if keep:
            out.append((a, h, p, U, B, w))
        elif p0 > 0 or p0 < -1 - (d - 1) / b:
            return -1 if p0 > 0 else 1
    return out if keep else (-1 if p0 > -1 - mpf(d - 1) / (2 * end) else 1)


def shoot(d):
    """bisection: p > 0 means u(0) too small, p < -1 - (d-1)/r means u(0) too big"""
    lo, hi = mpf(1.5 * d), mpf(3 * d)
    for _ in range(int(3.33 * mp.dps)):
        m = (lo + hi) / 2
        s = ground(d, m, END)
        lo, hi = (m, hi) if s < 0 else (lo, m)
    return (lo + hi) / 2


def sector(d, bg, typ, l, dl):
    D = d + 2 * l
    c = (1 + mpf(4) / d if typ == 1 else mpf(1)) * 2 / d
    fk = {(1, 0): [0, 1], (2, 0): [1, 2], (1, 1): [0], (1, 2): [0], (2, 1): [3]}.get((typ, l), [])
    n = len(fk)
    S = [[mpf(1), mpf(0)]] + [[mpf(0), mpf(0)] for _ in fk]
    K = [[mpf(0)] * n for _ in S]
    zeros, last = 0, 1
    for a, h, p, U, B, w in bg:
        e0 = exp(-a)
        mulr = lambda s: [a * s[k] + (s[k - 1] if k else 0) for k in range(NT)]
        P = [conv(p, U, k) for k in range(NT)]
        V, e = mulr(P), e0
        for k in range(NT):
            V[k] = (c * V[k] - dl * e) / (1 - dl)
            e = -e / (k + 1)
        Z, F = mulr(p), []
        for t in fk:
            if t == 0:
                F.append(B)
            elif t == 3:
                q = p[1:] + [mpf(0)] if not a else [conv(w, p, k) for k in range(NT)]
                F.append([conv(q, B, k) for k in range(NT)])
            else:
                q = list(Z)
                q[0] += mpf(d) / 2
                f1 = [conv(q, B, k) for k in range(NT)]
                if t == 2:                                # Lam(Lam Q) = (d/2) f1 + r f1'
                    f1 = [mpf(d) / 2 * f1[k] + a * (k + 1) * (f1[k + 1] if k + 1 < NT else 0) + k * f1[k] for k in range(NT)]
                F.append(f1)
        # weight r^{D-1} as a series
        W = [mpf(0)] * NT
        bc = mpf(1)
        for k in range(min(D, NT)):
            W[k] = bc * a ** (D - 1 - k)
            bc = bc * (D - 1 - k) / (k + 1)
        FW = [[conv(W, f, k) for k in range(NT)] for f in F] if a else None
        for i, s in enumerate(S):
            G, Hh = [s[0]], [s[1]]
            for k in range(NT - 1):
                t = conv(V, G, k) - (F[i - 1][k] / (1 - dl) if i else 0)
                Hh.append(t / (k + D) if not a else (t - (D - 1) * conv(w, Hh, k)) / (k + 1))
                G.append(Hh[k] / (k + 1))
            if i == 0:
                for q in (1, 2, 3, 4):
                    sg = 1 if horner(G, h * q / 4) > 0 else -1
                    zeros += sg != last
                    last = sg
            for j in range(n):
                if a:
                    K[i][j] += h * horner([conv(FW[j], G, k) / (k + 1) for k in range(NT)], h)
                else:
                    K[i][j] += h ** D * horner([conv(F[j], G, k) / (k + D) for k in range(NT)], h)
            S[i] = [horner(G, h), horner(Hh, h)]
    R = bg[-1][0] + bg[-1][1]
    L = [s[0] + R * s[1] / (D - 2) for s in S]            # limit at infinity
    zeros += (L[0] > 0) != (last > 0)
    KK = [[K[i + 1][j] - L[i + 1] / L[0] * K[0][j] for j in range(n)] for i in range(n)]
    return zeros, KK


def run_case(d, num, den, case_file):
    dl = mpf(num) / den
    text = open(case_file).read()
    u0 = shoot(d)
    bg = ground(d, u0, END, True)
    print("d=%d u(0)=%s  slope at %d: %s" % (d, mp.nstr(u0, 30), END, mp.nstr(bg[-1][2][0], 12)))
    bad = tests = 0
    for typ, l in ((1, 0), (1, 1), (1, 2), (1, 3), (2, 0), (2, 1), (2, 2)):
        line = [s for s in text.splitlines() if s.startswith("  L%d l=%d:" % (typ, l))][0]
        z, K = sector(d, bg, typ, l, dl)
        zc = sum(map(int, re.search(r"\] <= (\d+), tail <= (\d+)", line).groups()))
        val = {}
        if len(K) == 1:
            val = {"K": K[0][0]}
        elif K:
            val = {"K11": K[0][0], "K12": K[0][1], "K22": K[1][1], "det": K[0][0] * K[1][1] - K[0][1] * K[1][0]}
            assert abs(K[0][1] - K[1][0]) < mpf(10) ** -6 * (1 + abs(K[0][1]))
        res = ["zeros %d/%d" % (z, zc)]
        tests += 1
        bad += z != zc
        for name, v in val.items():
            a, b = map(mpf, re.search(r" %s ?= ?\[([^,]+),([^\]]+)\]" % name, line).groups())
            ok = a < v < b                              # no slack: the certificate prints outward
            tests += 1
            bad += not ok
            res.append("%s %s %s" % (name, mp.nstr(v, 11), "in" if ok else "OUTSIDE [%s, %s]" % (a, b)))
        print("  L%d l=%d: " % (typ, l) + "; ".join(res))
    print("d=%d: %d tests, %d violations" % (d, tests, bad))
    return bad


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--both":
        cases = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "cases")
        bad = run_case(11, 1, 100, os.path.join(cases, "d11_1e-2.txt"))
        bad += run_case(12, 1, 500, os.path.join(cases, "d12_2e-3.txt"))
        sys.exit(bad > 0)
    bad = run_case(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    sys.exit(bad > 0)
