"""E6 - The user's idea: "treat statistical outcomes as noise through a deterministic process".
E7 - Cross-cycle digit matches at every relative offset, forward and reverse.

Plane p's deterministic noise signal is D_p(t) = 2*digit - 9 (the digit's deviation from its mean 4.5, doubled to
stay in integers). Probing plane q with plane p at lag k gives C(k) = sum over one joint period of D_p(t) D_q(t+k).
Midy's half-turn gives D_p(t + m_p/2) = -D_p(t) exactly; the prediction is that C vanishes at every lag whenever
v2(m_p) != v2(m_q).
Three records are kept, as Patch suggested: the original values, the deviations, and the probe output.
Usage: python experiments/e6_noise_probe.py [PRIME_BOUND=700] [SHUFFLES=200]
"""
import itertools
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import digits, full_reptend, v2  # noqa
from lab.record import save  # noqa

t0 = time.time()
PB = int(sys.argv[1]) if len(sys.argv) > 1 else 700
SH = int(sys.argv[2]) if len(sys.argv) > 2 else 200
FR = [p for p in range(7, PB) if full_reptend(p)]
D = {p: 2 * digits(p).astype(np.int64) - 9 for p in FR}
midy = all(np.array_equal(D[p], -np.roll(D[p], -(p - 1) // 2)) for p in FR)


def folded(x, g):
    return x.reshape(-1, g).sum(0)


def probe(dp, dq):
    """C(k) for k in Z_g over one joint period. Each compatible residue pair (a, b) with b - a = k mod g meets at
    exactly one tick mod T (generalized CRT), so C(k) = sum_c A_c B_{c+k} with A, B the folded sums mod g."""
    g = math.gcd(len(dp), len(dq))
    A, B = folded(dp, g), folded(dq, g)
    return np.array([int(np.dot(A, np.roll(B, -k))) for k in range(g)], dtype=np.int64)


rows, unequal_zero, equal_nonzero, equal_total = [], True, 0, 0
rng = random.Random(5)
for p, q in itertools.combinations(FR, 2):
    C = probe(D[p], D[q])
    eq = v2(p - 1) == v2(q - 1)
    if not eq:
        unequal_zero &= not C.any()
    else:
        equal_total += 1
        equal_nonzero += bool(C.any())
    rows.append(dict(p=p, q=q, equal_v2=eq, max_abs=int(np.abs(C).max()), T=math.lcm(p - 1, q - 1)))

# brute-force spot check of the folded formula
for p, q in [(7, 19), (17, 97), (23, 47), (29, 61)]:
    T = math.lcm(p - 1, q - 1)
    t = np.arange(T)
    g = math.gcd(p - 1, q - 1)
    bf = [int((D[p][t % (p - 1)] * D[q][(t + k) % (q - 1)]).sum()) for k in range(g)]
    assert bf == probe(D[p], D[q]).tolist(), (p, q)

# For equal valuations: is the probe stronger than for shuffled controls with the same digits?
control = []
for p, q in [(a, b) for a, b in itertools.combinations(FR[:40], 2) if v2(a - 1) == v2(b - 1)][:60]:
    real = np.abs(probe(D[p], D[q])).max()
    null = []
    for _ in range(SH):
        sq = D[q].copy(); rng.shuffle(sq)
        null.append(np.abs(probe(D[p], sq)).max())
    null_m = []  # fairer control: shuffle the first half and keep Midy's antisymmetry D(t + m/2) = -D(t)
    for _ in range(SH):
        h = D[q][: (q - 1) // 2].copy(); rng.shuffle(h)
        null_m.append(np.abs(probe(D[p], np.concatenate([h, -h]))).max())
    control.append(dict(p=p, q=q, real_max=int(real), null_median=float(np.median(null)),
                        percentile_vs_shuffled=float(np.mean(np.array(null) < real)),
                        percentile_vs_midy_shuffled=float(np.mean(np.array(null_m) < real))))

# ---------------------------------------------------------------- E7: digit matches, forward vs reverse
dig = []
for p, q in itertools.combinations(FR[:30], 2):
    dp, dq = digits(p), digits(q)
    g = math.gcd(p - 1, q - 1)
    T = math.lcm(p - 1, q - 1)
    res = {}
    for name, dq2 in (("forward", dq), ("reverse", dq[::-1].copy())):
        cnt_p = np.zeros((g, 10), np.int64); cnt_q = np.zeros((g, 10), np.int64)
        np.add.at(cnt_p, (np.arange(p - 1) % g, dp), 1)
        np.add.at(cnt_q, (np.arange(q - 1) % g, dq2), 1)
        M = np.array([(cnt_p * np.roll(cnt_q, -k, axis=0)).sum() for k in range(g)]) 
        expect = T * (np.bincount(dp, minlength=10) * np.bincount(dq2, minlength=10)).sum() / ((p - 1) * (q - 1))
        res[name] = dict(mean_ok=bool(abs(M.mean() - expect) < 1e-9), min_rate=float(M.min() / T), max_rate=float(M.max() / T))
    dig.append(dict(p=p, q=q, **res))

verdicts = {"E6_midy_antisymmetry": "PASS" if midy else "FAIL",
            "E6_probe_silent_when_v2_differs": "PASS" if unequal_zero else "FAIL",
            "E7_mean_match_rate_exact": "PASS" if all(d["forward"]["mean_ok"] and d["reverse"]["mean_ok"] for d in dig) else "FAIL"}
save("E6_noise_probe", __file__, dict(params=dict(prime_bound=PB, shuffles=SH), verdicts=verdicts,
     summary=dict(pairs=len(rows), unequal_v2_pairs=sum(not r["equal_v2"] for r in rows), equal_v2_pairs=equal_total,
                  equal_v2_pairs_nonzero=equal_nonzero,
                  control_median_percentile=float(np.median([c["percentile_vs_shuffled"] for c in control])),
                  control_share_above_95=float(np.mean([c["percentile_vs_shuffled"] >= 0.95 for c in control])),
                  midy_control_median_percentile=float(np.median([c["percentile_vs_midy_shuffled"] for c in control])),
                  midy_control_share_above_95=float(np.mean([c["percentile_vs_midy_shuffled"] >= 0.95 for c in control])),
                  digit_match_rate_range=[min(d["forward"]["min_rate"] for d in dig), max(d["forward"]["max_rate"] for d in dig)]),
     controls=control, digit_matches=dig, rows=rows), t0)
