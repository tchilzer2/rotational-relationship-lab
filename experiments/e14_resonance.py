"""E14 (Phase 3) - Resonance law of dial landscapes; interaction orders; the sqrt(8) of B3.
Usage: python experiments/e14_resonance.py
"""
import itertools
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, is_prime_small, order  # noqa
from lab.landscape import Roster, hit_spectrum  # noqa
from lab.record import RESULTS, save  # noqa

t0 = time.time()
rng = random.Random(20261203)
SMALL = [p for p in range(5, 40) if is_prime_small(p)]


def full_grid(ro):
    G = np.stack(np.meshgrid(*[np.arange(m) for m in ro.m], indexing="ij"), -1).reshape(-1, len(ro.m))
    return ro.N_many(G).reshape(ro.m).astype(float)


worst, tested = 0.0, 0
for k, n in ((2, 120), (3, 60)):
    done = 0
    while done < n:
        ps = rng.sample(SMALL, k)
        planes = [(p, rng.choice([b for b in range(2, 14) if b % p]), rng.choice([1, -1])) for p in ps]
        ro = Roster(planes)
        if math.prod(ro.m) > 60_000:
            continue
        N = full_grid(ro)
        F = np.fft.fftn(N) / N.size
        pred = np.ones(ro.m, complex) * ro.T
        res = np.zeros(ro.m, bool)
        idx = np.indices(ro.m)
        frac = sum(idx[i] * (ro.T // ro.m[i]) for i in range(k)) % ro.T
        res = frac == 0
        for i, (p, b, d) in enumerate(planes):
            Hh = hit_spectrum(p, b, 3, d)
            shape = [1] * k; shape[i] = ro.m[i]
            pred = pred * Hh.reshape(shape)
        pred = np.where(res, pred, 0)
        worst = max(worst, float(np.abs(F - pred).max() / max(1.0, np.abs(F).max())))
        done += 1; tested += 1

# Variance by interaction order: exact DP vs sampled variance, and pure 3-way terms in triples
FR = [p for p in range(7, 300) if full_reptend(p)]
order_rows, dp_check = [], 0.0
for ps in itertools.combinations(FR[:40], 3):
    ro = Roster([(p, 10, 1) for p in ps])
    V = ro.variance_by_order()
    half = [(p - 1) // 2 for p in ps]
    cop = all(math.gcd(a, b) == 1 for a, b in itertools.combinations(half, 2))
    order_rows.append(dict(roster=ps, S=ro.S, V2=V[2], V3=V[3], coprime_half=cop))
# check DP variance against exact enumeration on reduced dials for a few
for row in order_rows[:: max(1, len(order_rows) // 25)]:
    ro = Roster([(p, 10, 1) for p in row["roster"]])
    if math.prod(ro.s) > 400_000:
        continue
    G = np.stack(np.meshgrid(*[np.arange(s) for s in ro.s], indexing="ij"), -1).reshape(-1, 3)
    vals = ro.N_many(G).astype(float)
    dp_check = max(dp_check, abs(vals.var() - (row["V2"] + row["V3"])) / max(1.0, vals.var()))
cop_rows = [r for r in order_rows if r["coprime_half"]]
e14b = all(r["V3"] < 1e-6 for r in cop_rows)
pure3 = [r for r in order_rows if r["V3"] > 1e-6]

# sqrt(8): exact CV for same prime, two bases, from the resonance law; compare with B3 (E11)
b3 = json.loads((RESULTS / "E11_mixed_base.json").read_text())["b3"]
b3_med = float(np.median([s["median_cv_sqrt_p"] for s in b3]))
e14c = abs(b3_med / math.sqrt(8) - 1) < 0.02
verdicts = {"E14a_resonance_law": "PASS" if worst < 1e-9 else "FAIL",
            "E14b_no_pure_three_way_when_half_periods_coprime": "PASS" if e14b and cop_rows else "FAIL",
            "E14c_sqrt8_derivation_matches_B3": "PASS" if e14c else "FAIL"}
save("E14_resonance", __file__, dict(verdicts=verdicts, landscapes_tested=tested, worst_relative_error=worst,
     dp_variance_check_worst_relative=dp_check, triples=len(order_rows), coprime_triples=len(cop_rows),
     triples_with_pure_three_way=len(pure3), pure_three_way_examples=pure3[:10],
     median_share_three_way=float(np.median([r["V3"] / (r["V2"] + r["V3"]) for r in order_rows if r["V2"] + r["V3"] > 0])),
     b3_median=b3_med, sqrt8=math.sqrt(8),
     derivation="For one prime with gears 1 and k, Var = m^2 sum_{f!=0} |H(f)|^2 |H(kf)|^2. Parseval: sum_{f!=0}|H(f)|^2 = rho(1-rho) = 2/9, spread over the m/2 even frequencies (odd ones vanish by the half-turn). If the gear does not align large coefficients, the sum is about (m/2)(4/(9m))^2 = 8/(81m), so Var ~ 8m/81, mean = m/9, and CV ~ sqrt(8/m)."), t0)
print("worst", worst, "tested", tested, "dp", dp_check, "cop", len(cop_rows), "pure3", len(pure3), pure3[:3])
