"""Phase 3 charts, drawn from results/E15_E16, E18, E19, E20, E22."""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.record import CHARTS, RESULTS  # noqa: E402

S1, S2, S3, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "axes.axisbelow": True, "figure.dpi": 150, "savefig.bbox": "tight"})
J = lambda n: json.loads((RESULTS / f"{n}.json").read_text())


def done(fig, name):
    fig.savefig(CHARTS / f"{name}.png"); plt.close(fig); print("chart", name)


# 1. Even/odd Hit difference = -(3/p) h(-3p)
rows = J("E18_class_histograms")["rows"]
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for cond, col, lab in ((lambda r: r["p"] % 12 == 1, S1, "p = 1 mod 12: difference = -h(-3p)"), (lambda r: r["p"] % 12 == 5, S2, "p = 5 mod 12: difference = +h(-3p)")):
    R = [r for r in rows if cond(r)]
    ax.scatter([r["h3p"] for r in R], [r["delta"] for r in R], s=10, color=col, label=lab, zorder=3)
x = np.array([0, max(r["h3p"] for r in rows)])
ax.plot(x, x, color=INK2, lw=1); ax.plot(x, -x, color=INK2, lw=1)
ax.set_xlabel("class number h(-3p)"); ax.set_ylabel("Hits on even ticks - Hits on odd ticks")
ax.set_title("A plane's even/odd Hit balance is a class number (p = 1 mod 4)", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8, loc="upper left")
done(fig, "e18_class_numbers")

# 2. The exact sieve for two-state pairs
s = J("E15_E16_sieve_1000000")
fig, ax = plt.subplots(figsize=(6.5, 2.2))
labels = ["all pairs below 10^6", "pass the exact sieve", "two-state at some dial"]
vals = [s["all_pairs"], s["candidate_pairs"], len(s["two_state_pairs"])]
ax.barh(labels[::-1], vals[::-1], color=[S2, S1, S1], height=0.55)
ax.set_xscale("log"); ax.grid(axis="y", visible=False)
for i, v in enumerate(vals[::-1]):
    ax.text(v * 1.3, i, f"{v:,}" + ("  (7, 19)" if v == 1 else ""), va="center", color=INK)
ax.set_xlim(0.5, 5e10)
ax.set_title("Two different primes almost never lock in two states", loc="left", color=INK)
done(fig, "e16_sieve")

# 3. Dial-landscape spread vs period ratio
e19 = J("E19_identical_periods")
d = e19["different_period_cv_sqrt_m_by_period_ratio"]
j = np.array([1] + [int(k) for k in d][:-1], float)
y = np.array([e19["median_cv_sqrt_m_identical"]] + list(d.values())[:-1])
fig, ax = plt.subplots(figsize=(6.5, 3.2))
jj = np.linspace(1, j.max(), 100)
ax.plot(jj, math.sqrt(8) / np.sqrt(jj), color=S2, lw=2, label="sqrt(8 / ratio): random Hit sets")
ax.plot(j, y, "o", color=S1, ms=7, label="measured median (identical periods at ratio 1)")
ax.set_xlabel("ratio of the two periods (the shorter divides the longer)"); ax.set_ylabel("CV of N over dials x sqrt(m)")
ax.set_title("How strongly two planes couple falls with their period ratio", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8)
done(fig, "e19_coupling")

# 4. Costs for the class-histogram quantity
e22 = J("E22_quantum_comparison")["rows"]
p = np.array([r["p"] for r in e22], float)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.loglog(p, p, color=S3, lw=2, marker="o", ms=5, label="enumeration: about p steps (measured)")
ax.loglog(p, [r["mc_samples_10pct"] for r in e22], color=S2, lw=2, marker="s", ms=5, label="Monte Carlo samples for 10% (computed)")
ax.loglog(p, [r["ae_queries_10pct"] for r in e22], color=S1, lw=2, marker="o", ms=5, label="amplitude-estimation queries for 10% (computed)")
ax.loglog(p, 3 * p ** 0.25, color=INK2, lw=1.5, ls="--", label="classical class-number route ~ p^(1/4) (cited, scale arbitrary)")
ax.set_xlabel("prime p"); ax.set_ylabel("operations (log scale)")
ax.set_title("Quantum estimation beats sampling but not the algebra", loc="left", color=INK)
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
done(fig, "e22_costs")

# 5. Artin probe
e20 = J("E20_artin_language")
cp = e20["checkpoints"]
x = np.array([c["primes"] for c in cp], float)
dens = np.array([c["density"] for c in cp]); A = e20["artin_constant"]
sd = np.sqrt(A * (1 - A) / x)
fig, ax = plt.subplots(figsize=(6.5, 3))
ax.fill_between(x, A - 2 * sd, A + 2 * sd, color=S1, alpha=0.15, lw=0, label="Artin's constant +- 2 binomial SD")
ax.axhline(A, color=S1, lw=1.5)
ax.plot(x, dens, "o-", color=S2, lw=2, ms=6, label="share of primes with 10 as primitive root")
ax.set_xscale("log"); ax.set_xlabel("number of primes counted (bounds 10^3 to 10^7)"); ax.set_ylabel("share")
ax.set_title("Artin's conjecture, probed to 10^7 (evidence, not proof)", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8)
done(fig, "e20_artin")
