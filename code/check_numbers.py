"""The hand constants of paper.md, recomputed at 60 digits and matched to the text, and Tables 1 and 3.

Part 1 (seconds): constants of (7), the hand estimates in the proofs of Theorem asym, lemma T and prop. centrifugal,
the counts 65, 77, 2(d+2), the totals of Table 1, and Table 3 against results/cases. Each constant tested is also
looked up in paper.md as printed there, so that a changed digit in the text is a failure.
Not recomputed here: the other rows of Table 3 (crosscheck_mpmath.py) and mu and the profiles in Table 1 (boundary_scan.py).
Part 2 (about 5 minutes, argument "full"): K(alpha,1) for L2, l=0 at 75 digits with the shooting code of
crosscheck_mpmath.py, strict containment in the interval of Table 3.
usage: check_numbers.py [full]
"""
import os
import re
import sys
from mpmath import mp, mpf, sqrt, log, exp, pi, binomial, nstr

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
bad = n = 0


def ck(name, ok, val=""):
    global bad, n
    n += 1
    bad += not ok
    print("%-62s %-26s %s" % (name, val if isinstance(val, str) else nstr(val, 18), "ok" if ok else "FAIL"))


mp.dps = 60
F = lambda s: mpf(s)
q = lambda a, b=1: mpf(a) / b
s827 = sqrt(q(8, 27))
lam = s827 - q(1, 2)
h = (1 + lam) * log(1 + lam) - lam * log(lam)
ck("(7) lambda_* = 0.04433... (truncated)", F("0.04433") <= lam < F("0.04434"), lam)
ck("(7) h = 0.18343... (truncated)", F("0.18343") <= h < F("0.18344"), h)
ck("(lambda_*+1/2)^2 = 2*4/27", abs((lam + q(1, 2)) ** 2 - q(8, 27)) < mpf(10) ** -55)
ck("slope 0.0444 per dimension, near lambda_*", abs(lam - F("0.0444")) < F("0.0002"), lam)
for d, c in ((11, 65), (12, 77)):
    ck("(d-1)(d+2)/2 = %d for d=%d" % (c, d), (d - 1) * (d + 2) == 2 * c)
# lemma T
v = 3 * q(7, 8) / (1 - exp(-q(1, 2)))
ck("tau < 3*(7/8)/(1-e^(-1/2)) < 6.68", v < F("6.68"), v)
m = 1 - q(2, 1000)
fac = (q(3, 4) * (m - q(1, 4)) / (q(1, 4) * (m - q(3, 4)))) ** (1 / m)
ck("m >= 0.998 at d=1000", m >= F("0.998"), m)
ck("factor in (16) at a0=3/4, d=1000, <= 9.1", fac <= F("9.1"), fac)
ck("6.68*9.1 < 61", F("6.68") * F("9.1") < 61, F("6.68") * F("9.1"))
# theorem asym (i)
ck("2T <= 2*61/1000 = 0.122", q(122, 1000) == F("0.122"))
ck("(1-4/d)/8 >= 0.1245 at d=1000", (1 - q(4, 1000)) / 8 >= F("0.1245") - mpf(10) ** -50, (1 - q(4, 1000)) / 8)
ck("(3/4)*61 = 45.75", q(3, 4) * 61 == F("45.75"))
# 2(1+4/d)d^2[(4/27)(1-4/d)+45.75/d] = (8/27)d^2 + 91.5 d + 366 - 128/27
ck("2*45.75 = 91.5 and 8*45.75 = 366", 2 * F("45.75") == F("91.5") and 8 * F("45.75") == 366)
ck("91.5 d + 366 <= 91.9 d at d=1000", F("91.5") * 1000 + 366 <= F("91.9") * 1000, F("91.5") + F("0.366"))
v = F("91.9") / (2 * s827)
ck("sqrt((8/27)d^2+91.9d) - sqrt(8/27)d < 91.9/(2 sqrt(8/27)) < 84.5", v < F("84.5"), v)
ck("86 - 1 = 85 > 84.5 (degree threshold)", 86 - 1 > F("84.5"))
ck("(2/3)^2(1-2/3) = 4/27; (2/3)^2*2 = 8/9", q(4, 9) * q(1, 3) == q(4, 27) or abs(q(4, 9) * q(1, 3) - q(4, 27)) < mpf(10) ** -55)
# parts (ii), (iii)
ck("9*0.75^2 < 5.1", 9 * F("0.75") ** 2 < F("5.1"), 9 * F("0.75") ** 2)
lo = min((2 * a - 1) * (11 * a - 2) / a ** 2 for a in (q(3, 5) + q(k, 1000) * q(3, 20) for k in range(1001)))
ck("(2a-1)a(11a-2m) >= const a^3 on [0.6,0.75], m<=1", lo > 0, lo)
ck("S at a=0.4 is 0.096", abs(F("0.4") ** 2 * F("0.6") - F("0.096")) < mpf(10) ** -55)
ck("S at a=0.9 is 0.081", abs(F("0.9") ** 2 * F("0.1") - F("0.081")) < mpf(10) ** -55)
ck("1/4 - 2*0.096 = 0.058 >= 0.05", q(1, 4) - F("0.192") >= F("0.05"), q(1, 4) - F("0.192"))
ck("1/4 - 8/27 > -0.06", q(1, 4) - q(8, 27) > -F("0.06"), q(1, 4) - q(8, 27))
v = log(F("0.9") * F("0.6") / (F("0.1") * F("0.4"))) / 2
ck("length of I: (1/2) ln 13.5 < 1.4", abs(v - log(F("13.5")) / 2) < mpf(10) ** -50 and v < F("1.4"), v)
v = F("1.4") * sqrt(F("0.12")) / pi
ck("1.4 sqrt(0.12)/pi < 0.155", v < F("0.155"), v)
ck("(3/4)*0.12 = 0.09 > 0.06", abs(q(3, 4) * F("0.12") - F("0.09")) < mpf(10) ** -55)
# Tables, read from paper.md
text = open(os.path.join(root, "paper.md")).read()
# the constants tested above and below, as they stand in the text
for s in (r"\lambda_*=\sqrt{\tfrac8{27}}-\tfrac12=0.04433\ldots", r"-\lambda_*\ln\lambda_*=0.18343\ldots", r"\sqrt{8/27}-1/2=0.0443\ldots$",
          r"$h=0.1834\ldots$", "$0.0444$ per dimension", "which is 65 for $d=11$ and 77 for $d=12$", r"dT(\frac14)<6.68", "(1-e^{-1/2})<6.68",
          r"$T(\frac34)\le61/d$", r"m\ge0.998", "at most $9.1$", "less than $61$", r"2T\le0.122", r"\ge0.1245", r"\frac{45.75}d", r"91.5\,d+366",
          r"+91.9\,d", r"\sqrt{8/27}\,d+84.5", r"\ell\ge\lambda_*d+86", r"\sqrt{8/27}\,d+85", r"0.6\le a\le0.75", r"2\rho/5.1", "0.4\\le a\\le0.9",
          "S=0.096+", "S=0.081+", r"\frac14-0.192-", r"\ge0.05d^2", r"\ge-0.06d^2", r"\frac12\ln13.5+O(\frac1d)<1.4", r"\le0.12d^2",
          "$1+0.155d$", "(0.09-0.06)", r"u(0)\approx22.36733887$ for $d=11$ and $24.34467019$ for $d=12$"):
    ck("printed in paper.md: " + s[:39], s in text)
D = lambda d, l: int(binomial(d + l - 1, l)) - (int(binomial(d + l - 3, l - 2)) if l >= 2 else 0)
rows = re.findall(r"^\| *(\d+) *\| *([\d.]+) *\| *([\d, ]+?) *\| *([\d.]+) *\| *([\d, ]+?) *\| *([\d ,\\]+?) *\| *(\d+) *\|", text, re.M)
for d, mu1, p1, mu2, p2, tot, cond in rows:
    d = int(d)
    c = sum(int(k) * D(d, l) for p in (p1, p2) for l, k in enumerate(p.split(",")))
    ck("Table 1, d=%d: total %s, conditions %s" % (d, tot, cond), c == int(re.sub(r"\D", "", tot)) and 2 * (d + 2) == int(cond), str(c))
    ck("Table 1, d=%d: number of degrees = ceil(mu)" % d, len(p1.split(",")) == int(mp.ceil(F(mu1))) and len(p2.split(",")) == int(mp.ceil(F(mu2))))
case = {d: open(os.path.join(root, "results", "cases", f)).read() for d, f in ((11, "d11_1e-2.txt"), (12, "d12_2e-3.txt"))
        if os.path.exists(os.path.join(root, "results", "cases", f))}
for d in (11, 12):
    if d not in case:
        case[d] = ""
        ck("case file for d=%d" % d, False)
alpha = {}
t3 = re.findall(r"^\| \$L_(\d)\$, \$\\ell=(\d)\$: \$(.*?)\$ \| \$\[(.*?),\\,(.*?)\]\$ \| \$\[(.*?),\\,(.*?)\]\$ \|", text, re.M)
ck("Table 3 has 6 rows", len(t3) == 6, str(len(t3)))
for L, l, name, a1, b1, a2, b2 in t3:
    key = {"K_{11}": "K11=", "\\det K": "det=", "K": "K = ", "K(\\alpha,1)": "K(al,1)="}[name]
    for d, a, b in ((11, a1, b1), (12, a2, b2)):
        line = [s for s in case[d].splitlines() if s.startswith("  L%s l=%s:" % (L, l))]
        g = re.search(re.escape(key) + r"\[([^,]*),([^\]]*)\]", line[0]) if line else None
        ck("Table 3, L%s l=%s %s, d=%d = certificate line" % (L, l, name, d), bool(g) and (g.group(1), g.group(2)) == (a, b), "[%s,%s]" % (a, b))
        if "al,1" in key:
            alpha[d] = (re.search(r"al=([\d.]+)", line[0]).group(1), F(a), F(b))
            ck("alpha of Table 3 caption, d=%d" % d, "alpha\\approx%s$" % alpha[d][0] in text, alpha[d][0])
if "full" in sys.argv[1:]:
    sys.path.insert(0, here)
    import crosscheck_mpmath as X
    mp.dps = 75
    for d, dl, pub in ((11, q(1, 100), "22.36733887"), (12, q(1, 500), "24.34467019")):
        u0 = X.shoot(d)
        ck("u(0) = %s for d=%d (rounded, 8 decimals)" % (pub, d), abs(u0 - F(pub)) <= F("0.5e-8"), nstr(u0, 32))
        z, K = X.sector(d, X.ground(d, u0, X.END, True), 2, 0, dl)
        al, a, b = alpha[d]
        # alpha is printed to 4 digits; the true alpha of the program differs by at most half a unit
        vals = [(F(al) + e) ** 2 * K[0][0] + 2 * (F(al) + e) * K[0][1] + K[1][1] for e in (-F("0.0005"), 0, F("0.0005"))]
        ck("K(alpha,1), d=%d, strictly inside for all alpha that print as %s" % (d, al), all(a < v < b for v in vals), nstr(vals[1], 32))
print("%d checks, %d failures" % (n, bad))
sys.exit(1 if bad else 0)
