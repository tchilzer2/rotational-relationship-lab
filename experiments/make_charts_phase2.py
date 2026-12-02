"""Phase 2 charts, drawn from results/E10, E11 and E12."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.record import CHARTS, RESULTS  # noqa: E402

S1, S2, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "axes.axisbelow": True, "figure.dpi": 150, "savefig.bbox": "tight"})
R = {k: json.loads((RESULTS / f"{k}.json").read_text()) for k in ("E10_controls", "E11_mixed_base", "E12_dials_1024")}

fig, ax = plt.subplots(figsize=(7, 3.2))
rows = R["E10_controls"]["rows"]
bins = np.linspace(0, 1, 21)
for sel, col, lab in ((lambda r: r["g"] == 2, S2, "periods share only the factor 2"), (lambda r: r["g"] > 2, S1, "periods share more")):
    x = [r["pct_midy"] for r in rows if sel(r)]
    ax.hist(x, bins=bins, weights=[100 / len(x)] * len(x), histtype="step", lw=2, color=col, label=f"{lab} ({len(x)} pairs)")
ax.axhline(5, color=INK2, lw=1, ls=":", label="even spread")
ax.set_xlabel("percentile of the real probe among Midy-preserving shuffles"); ax.set_ylabel("% of pairs in bin")
ax.set_title("Excess over controls: only pairs whose periods share just a factor 2", loc="left", color=INK)
ax.legend(loc="upper left", frameon=False, fontsize=8)
fig.savefig(CHARTS / "e10_excess.png"); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.5, 3.2))
b3 = R["E11_mixed_base"]["b3"]
x = [np.mean(s["range"]) for s in b3]
y = np.array([s["median_cv_sqrt_p"] for s in b3])
err = np.array([[s["median_cv_sqrt_p"] - s["q10"], s["q90"] - s["median_cv_sqrt_p"]] for s in b3]).T
ax.errorbar(x, y, yerr=err, fmt="o", color=S1, ms=6, capsize=3, label="median, 10th to 90th percentile")
ax.axhline(np.sqrt(8), color=S2, lw=2, label="random Hit sets: sqrt(8)")
ax.set_xscale("log"); ax.set_ylim(2.5, 3.1)
ax.set_xlabel("prime p"); ax.set_ylabel("CV of N over dials x sqrt(p)")
ax.set_title("Same prime, two bases: dial spread follows 1/sqrt(p)", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8)
fig.savefig(CHARTS / "e11_spread.png"); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.5, 2.4))
d = R["E12_dials_1024"]["density"]
for i, (name, v) in enumerate(d.items()):
    lo, hi = v["wilson95"]
    ax.plot([lo, hi], [i, i], color=S1, lw=3); ax.plot(v["estimate"], i, "o", color=S1, ms=7)
ax.axvline(1 / 81, color=S2, lw=2); ax.text(1 / 81 + 8e-6, 1.45, "1/81", color=INK2)
ax.set_yticks(range(len(d))); ax.set_yticklabels(list(d)); ax.set_ylim(-.6, 1.8)
ax.set_xlabel("joint Hit density of four 1024-bit planes, 95% interval")
ax.set_title("Four-plane density, 200,000 samples each", loc="left", color=INK, pad=14)
fig.savefig(CHARTS / "e12_density.png"); plt.close(fig)
