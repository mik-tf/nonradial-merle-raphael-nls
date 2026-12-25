"""Figures of the paper and the introduction (floating point).  Run in figures/."""
import json, os, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, "../code")
from style import plt, BLUE, ORANGE, GREEN, GREY
from landscape_float import solve
from sectors_float import counts

LAM = np.sqrt(8 / 27) - 0.5
H = (1 + LAM) * np.log(1 + LAM) - LAM * np.log(LAM)

# 1. the well S against its limit a^2(1-a)
fig, ax = plt.subplots(figsize=(7, 3.9))
for d, c in ((5, GREEN), (12, ORANGE), (40, BLUE)):
    g = solve(d)
    S = g["a"] * g["P"]
    x = g["x"] - np.interp(0.5, g["a"], g["x"])
    ax.plot(x, S, color=c, lw=1.8, label=f"$d={d}$")
x = np.linspace(-2.5, 2.5, 400)
a = 1 / (1 + np.exp(-2 * x))
ax.plot(x, a**2 * (1 - a), color="black", lw=1.6, ls="--", label=r"limit $a^2(1-a)$")
ax.axhline(4 / 27, color=GREY, lw=0.8, ls=":")
ax.text(-2.45, 4 / 27 + 0.003, "4/27", color=GREY)
ax.set(xlim=(-2.5, 2.5), ylim=(0, 0.18), xlabel=r"$\ln r$, shifted so that $a=1/2$ at $0$", ylabel="$S$")
ax.legend(loc="upper right")
fig.savefig("well.png", bbox_inches="tight")
# the same curves with plain labels, for the introduction
ax.set(xlabel="logarithm of the distance from the centre (shifted)", ylabel="scaled strength $S$ of the well")
fig.savefig("../intro/figures/well.png", bbox_inches="tight")

# 2-3. thresholds and total count
cache = "../results/sectors_float.json"
if not os.path.exists(cache):
    ds = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 18, 20, 23, 26, 30, 35, 40, 50, 60, 80, 100, 120, 140, 160]
    with Pool(2) as p:
        res = p.map(counts, ds, chunksize=1)
    json.dump([list(z) for z in zip(ds, res)], open(cache, "w"))
R = json.load(open(cache))
ds = np.array([r[0] for r in R])
fig, ax = plt.subplots(figsize=(7, 4.1))
for i, c in ((0, BLUE), (1, ORANGE)):
    ax.plot(ds, [r[1][i][0] for r in R], "o-", ms=3.5, color=c, lw=1.5, label=f"$L_{i+1}$")
t = np.linspace(0, 165, 2)
ax.plot(t, LAM * t, "--", color="black", lw=1.4, label=r"$\lambda_* d$")
ax.set(xlim=(0, 165), ylim=(0, 9.5), xlabel="dimension $d$", ylabel=r"threshold $\mu(d)$")
ax.legend(loc="upper left")
fig.savefig("thresholds.png", bbox_inches="tight")

fig, ax = plt.subplots(figsize=(7, 4.1))
tot = np.array([r[1][0][2] + r[1][1][2] for r in R], float)
ax.semilogy(ds, tot, "o", ms=4, color=BLUE, label="negative directions, $L_1$ and $L_2$")
ax.semilogy(t[1] * np.linspace(0, 1, 50), np.exp(H * t[1] * np.linspace(0, 1, 50)), "--", color="black", label=r"$e^{hd}$")
ax.semilogy(ds, 2 * (ds + 2), "-", color=ORANGE, label="number of conditions (4), $2(d+2)$")
ax.set(xlim=(0, 165), xlabel="dimension $d$", ylabel="count")
ax.legend(loc="upper left")
fig.savefig("count.png", bbox_inches="tight")

# 4. bar chart for the introduction
fig, ax = plt.subplots(figsize=(7, 3.6))
lab = ["10", "11", "12"]
have, extra = [12, 13, 14], [0, 65, 77]
ax.barh(lab, have, color=BLUE, label="conditions of Merle and Raphaël")
ax.barh(lab, extra, left=have, color=ORANGE, label="new: the shape conditions")
for i in range(3):
    ax.text(have[i] + extra[i] + 1.5, i, str(have[i] + extra[i]), va="center")
ax.invert_yaxis()
ax.set(xlim=(0, 105), xlabel="number of conditions on the first operator", ylabel="dimension")
ax.legend(loc="upper right")
fig.savefig("../intro/figures/conditions.png", bbox_inches="tight")

