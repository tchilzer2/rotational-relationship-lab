"""Phase 4 charts, drawn from results/E26_node_noise and E28_E29_staggers."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.record import CHARTS, RESULTS  # noqa: E402

S1, S2, S3, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "axes.axisbelow": True, "figure.dpi": 150, "savefig.bbox": "tight"})
J = lambda n: json.loads((RESULTS / f"{n}.json").read_text())


def done(fig, name):
    fig.savefig(CHARTS / f"{name}.png"); plt.close(fig); print("chart", name)


# 1. where nodes fall short of independent planes: observed / independent count of ticks with K planes Hitting
e26 = J("E26_node_noise")
fig, ax = plt.subplots(figsize=(7.5, 4))
for col, nm, mk in ((S1, "7core", "o"), (S2, "17core", "s"), (S3, "23core", "^")):
    r = next((x for x in e26["K_distribution"] if x["node"] == nm), None)
    if r is None:  # quick mode skips nodes with large periods
        continue
    k = list(range(len(r["ratio"])))
    ax.plot(k, r["ratio"], color=col, lw=2, marker=mk, ms=8, label=nm)
ax.axhline(1, color=INK2, lw=1, ls="--")
ax.set_xlabel("K = number of planes Hitting at the tick (11 = all hands in)")
ax.set_ylabel("observed / independent planes")
ax.set_title("11-plane nodes match independent planes until the last hands go in", loc="left", color=INK)
ax.legend(frameon=False, loc="lower left")
done(fig, "p4_K_shortfall")

# 2. staggers: N after each hand, rotation order vs block order (log scale)
e28 = J("E28_E29_staggers")
fig, ax = plt.subplots(figsize=(7.5, 4))
for col, key, mk, lab in ((S1, "rotation", "o", "rotation (hands stacked in turn)"), (S2, "block", "s", "block (one node at a time)")):
    rows = e28["staggers"][key]["rows"]
    h = [r["hand"] for r in rows if r["N"]]
    n = [r["N"] for r in rows if r["N"]]
    ax.semilogy(h, n, color=col, lw=2, marker=mk, ms=8, label=lab)
ax.axhline(2, color=INK2, lw=1, ls="--", label="two states (N = 2)")
ax.set_xlabel("hands in (planes added from the three 11-plane cores)")
ax.set_ylabel("admissible ticks N")
ax.set_title("Stacking the three cores' planes: when the lock closes", loc="left", color=INK)
ax.legend(frameon=False)
done(fig, "p4_staggers")
