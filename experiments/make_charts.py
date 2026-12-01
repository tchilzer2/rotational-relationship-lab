"""Draws every chart in charts/ from the JSON records in results/ (plus two small exact recomputations)."""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import digits, triple_landscape  # noqa: E402
from lab.record import CHARTS, RESULTS  # noqa: E402

CHARTS.mkdir(exist_ok=True)
S1, S2, S3 = "#257de0", "#f47230", "#00b894"  # categorical slots 1-3 (validated all-pairs)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
                     "figure.dpi": 150, "savefig.bbox": "tight"})
R = {p.stem: json.loads(p.read_text()) for p in RESULTS.glob("E*.json")}


def done(fig, name):
    fig.savefig(CHARTS / f"{name}.png")
    plt.close(fig)
    print("chart", name)


# 1. Dial map of the 3-plane two-state lock (17, 19, 97)
L = triple_landscape((17, 19, 97))
fig, ax = plt.subplots(figsize=(7.5, 3.6))
im = ax.imshow(L, aspect="auto", cmap="Blues", origin="lower")
ys, xs = np.nonzero(L == 2)
ax.scatter(xs, ys, s=22, facecolors="none", edgecolors=S2, linewidths=1.6, label="N = 2 (two-state lock)")
ax.set_xlabel("dial of plane 97 (mod 48; a half-turn of 48 gives the same map)")
ax.set_ylabel("dial of plane 19")
ax.grid(False)
cb = fig.colorbar(im, ax=ax); cb.set_label("joint Hits N per period")
ax.set_title("Dial map of the roster (17, 19, 97), plane 17 fixed at dial 0", loc="left", color=INK)
ax.legend(loc="upper left", bbox_to_anchor=(0, -0.18), frameon=False, fontsize=8)
done(fig, "e1_dial_map_17_19_97")

# 2. Core dial landscapes
cores = R["E1_dial_landscape"]["cores"]
fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
for ax, (name, c) in zip(axs, cores.items()):
    h = {int(k): v for k, v in c["histogram"].items()}
    vals = np.repeat(list(h), list(h.values()))
    bins = np.arange(-1, vals.max() + 2, 2 if vals.max() < 40 else 10)
    ax.hist(vals, bins=bins, color=S1, edgecolor="white", linewidth=1)
    ax.axvline(c["independence_estimate"], color=S2, lw=2, label=f"dial average = independence estimate ({c['independence_estimate']:.1f})")
    ax.axvline(c["N_zero_dial"], color=S3, lw=2, ls="--", label="zero dial (N = 2)")
    ax.set_title(f"{name}: {c['dial_samples']} random dial settings", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("joint Hits N")
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.22), frameon=False, fontsize=7)
axs[0].set_ylabel("dial settings")
done(fig, "e1_core_dial_landscapes")

# 3. Why 3
inv = R["E2_why_three"]["invariance_by_h"]
hs = sorted(inv, key=int)
fig, ax = plt.subplots(figsize=(6.5, 3))
ax.bar([int(h) for h in hs], [inv[h]["share"] * 100 for h in hs], color=[S2 if h == "3" else S1 for h in hs], width=0.7)
ax.set_xticks([int(h) for h in hs])
ax.set_xlabel("Hit modulus h  (Hit means h divides p + r)")
ax.set_ylabel("% of planes")
ax.set_title("Planes whose Hit set survives the half-turn, by Hit modulus", loc="left", color=INK)
ax.annotate("h = 3: 100%", (3, 100), xytext=(4.2, 85), color=INK, arrowprops=dict(arrowstyle="-", color=INK2))
done(fig, "e2_why_three")

# 4. Noise probe: one unequal-valuation pair (silent) vs one equal pair


def probe(p, q):
    dp, dq = 2 * digits(p).astype(int) - 9, 2 * digits(q).astype(int) - 9
    g = math.gcd(p - 1, q - 1)
    A, B = dp.reshape(-1, g).sum(0), dq.reshape(-1, g).sum(0)
    return np.array([np.dot(A, np.roll(B, -k)) for k in range(g)])


fig, axs = plt.subplots(1, 2, figsize=(10, 3), sharey=True)
for ax, (p, q), col in zip(axs, [(17, 97), (113, 337)], [S1, S2]):
    C = probe(p, q)
    ax.plot(range(len(C)), C, color=col, lw=2, marker="o" if len(C) < 40 else None, ms=4)
    ax.axhline(0, color=INK2, lw=0.8)
    vp, vq = ((p - 1) & -(p - 1)).bit_length() - 1, ((q - 1) & -(q - 1)).bit_length() - 1
    ax.set_title(f"probe {p} -> {q}: v2 = {vp}, {vq}", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("lag k (mod gcd of periods)")
axs[0].set_ylabel("cross-correlation C(k)")
done(fig, "e6_noise_probe")

# 5. Lock solving: CRT vs blind search
lock = R["E4_astronomical"]["lock"]
fig, ax = plt.subplots(figsize=(6.5, 3.2))
k = [r["planes"] for r in lock]
ax.plot(k, [r["crt_plane_evaluations"] for r in lock], color=S1, lw=2, marker="o", ms=5, label="CRT: plane evaluations")
kb = [r for r in lock if "blind_tries" in r]
ax.plot([r["planes"] for r in kb], [r["blind_tries"] for r in kb], color=S2, lw=2, marker="s", ms=5,
        label="blind search: random ticks tried")
ax.plot(k, [3 ** x for x in k], color=INK2, lw=1, ls=":", label="3^k (expected blind tries)")
ax.set_yscale("log"); ax.set_xlabel("planes (each ~1024-bit prime)"); ax.set_ylabel("count (log scale)")
ax.set_title("Opening the synchronized lock on astronomical planes", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8)
done(fig, "e4_lock_solving")

# 6. QAE vs Monte Carlo
e8 = R["E8_quantum_stage"]
fig, ax = plt.subplots(figsize=(6.5, 3.2))
ax.loglog([r["oracle_calls"] for r in e8["qae"]], [r["error_90pct"] for r in e8["qae"]], color=S1, lw=2, marker="o", ms=5,
          label="amplitude estimation (simulated, oracle calls)")
ax.loglog([r["samples"] for r in e8["monte_carlo"]], [r["error_90pct"] for r in e8["monte_carlo"]], color=S2, lw=2,
          marker="s", ms=5, label="Monte Carlo (samples)")
Ms = np.array([r["oracle_calls"] + 1 for r in e8["qae"]]); a = e8["a_true"]
ax.loglog(Ms - 1, 2 * np.pi * np.sqrt(a * (1 - a)) / Ms + np.pi ** 2 / Ms ** 2, color=S1, lw=1, ls=":",
          label="amplitude estimation textbook bound (Brassard et al. 2002)")
ax.set_xlabel("queries"); ax.set_ylabel("90th-percentile error of density")
ax.set_title("Estimating joint-Hit density of (7, 19, 23): theory, not hardware", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8)
done(fig, "e8_qae_vs_mc")
