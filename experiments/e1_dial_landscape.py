"""E1 - The combination lock: how the joint Hit count N depends on the dials (offsets).

Usage: python experiments/e1_dial_landscape.py [PAIR_BOUND=3000] [TRIPLE_BOUND=200] [CORE_SAMPLES=200]
"""
import itertools
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, full_reptend, hit_indicator, joint, pair_landscape, pair_landscape_fft, triple_landscape  # noqa
from lab.record import save  # noqa

t0 = time.time()
PB = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
TB = int(sys.argv[2]) if len(sys.argv) > 2 else 200
CS = int(sys.argv[3]) if len(sys.argv) > 3 else 200
FR = [p for p in range(7, PB) if full_reptend(p)]
hits = {p: int(hit_indicator(p).sum()) for p in FR}

# ---------------------------------------------------------------- pairs (exact, every dial)
pairs, mean_ok, half_ok, parity_ok = [], True, True, True
rng = random.Random(2026)
for p, q in itertools.combinations(FR, 2):
    L = pair_landscape_fft(p, q)
    if rng.random() < 0.02:  # spot-check the FFT against exact integer arithmetic
        assert np.array_equal(L, pair_landscape(p, q))
    g = len(L)
    mean_ok &= Fraction(int(L.sum()), g) == Fraction(hits[p] * hits[q], g)  # = T*(h_p/m_p)*(h_q/m_q)
    half_ok &= bool(np.array_equal(L, np.roll(L, (q - 1) // 2 % g))) and bool(np.array_equal(L, np.roll(L, (p - 1) // 2 % g)))
    parity_ok &= bool(np.all(L % 2 == 0))
    N0 = int(L[0])
    pairs.append(dict(p=p, q=q, g=g, T=math.lcm(p - 1, q - 1), N0=N0, min=int(L.min()), max=int(L.max()),
                      mean=float(L.mean()), below=float((L < N0).mean()), at_or_below=float((L <= N0).mean()),
                      argmin=int(L.argmin())))

pmins = [d for d in pairs if d["min"] <= 2]
no7 = [d for d in pairs if d["p"] != 7]
pair_summary = dict(
    n_pairs=len(pairs), bound=PB,
    zero_dial_ratio_to_mean_median=float(np.median([d["N0"] / d["mean"] for d in no7])),
    share_zero_dial_below_mean=float(np.mean([d["N0"] < d["mean"] for d in no7])),
    share_zero_dial_is_global_min=float(np.mean([d["N0"] == d["min"] for d in no7])),
    share_zero_dial_is_global_max=float(np.mean([d["N0"] == d["max"] for d in no7])),
    share_flat_landscape=float(np.mean([d["min"] == d["max"] for d in no7])),
    share_zero_dial_strict_min_nonflat=float(np.mean([d["N0"] == d["min"] for d in no7 if d["min"] < d["max"]])),
    share_zero_dial_strict_max_nonflat=float(np.mean([d["N0"] == d["max"] for d in no7 if d["min"] < d["max"]])),
    smallest_min_over_dials=min(d["min"] for d in no7),
    pairs_with_two_state_dial=[(d["p"], d["q"], d["argmin"], d["min"]) for d in pmins][:50],
    n_pairs_with_two_state_dial=len([d for d in pmins if d["min"] == 2]),
    n_pairs_with_two_state_dial_excluding_7=len([d for d in pmins if d["min"] == 2 and d["p"] != 7]),
    n_pairs_lock_closable=int(sum(d["min"] == 0 for d in pairs)),
)

# ---------------------------------------------------------------- triples (exact, every dial)
FT = [p for p in FR if 11 <= p < TB]
triples, t_mean_ok, t_parity_ok = [], True, True
for ps in itertools.combinations(FT, 3):
    L = triple_landscape(ps)
    m = [p - 1 for p in ps]
    est = Fraction(math.lcm(*m))
    for p in ps:
        est *= Fraction(hits[p], p - 1)
    t_mean_ok &= Fraction(int(L.sum()), L.size) == est
    t_parity_ok &= bool(np.all(L % 2 == 0))
    N0 = int(L[0, 0])
    triples.append(dict(ps=ps, N0=N0, min=int(L.min()), max=int(L.max()), mean=float(est), median=float(np.median(L)),
                        below=float((L < N0).mean()), at_or_below=float((L <= N0).mean()),
                        two_state_dials=int((L == 2).sum()),
                        example_two_state_dial=[0, *map(int, np.argwhere(L == 2)[0])] if (L == 2).any() else None))
trip_summary = dict(
    n_triples=len(triples), bound=TB,
    zero_dial_ratio_to_mean_median=float(np.median([d["N0"] / d["mean"] for d in triples])),
    share_zero_dial_below_mean=float(np.mean([d["N0"] < d["mean"] for d in triples])),
    median_ratio_median_to_mean=float(np.median([d["median"] / d["mean"] for d in triples])),
    share_zero_dial_below_median=float(np.mean([d["N0"] < d["median"] for d in triples])),
    smallest_min_over_dials=min(d["min"] for d in triples),
    n_triples_with_two_state_dial=int(sum(d["min"] == 2 for d in triples)),
    examples_two_state=[(d["ps"], d["example_two_state_dial"]) for d in triples if d["min"] == 2][:20],
)

# ---------------------------------------------------------------- the recorded 11-plane cores (sampled dials)
CORES = {"7core": [7, 19, 109, 17, 29, 61, 97, 379, 3137, 7057, 1153],
         "17core": [17, 113, 337, 193, 2017, 257, 433, 541, 1297, 487, 4051],
         "23core": [23, 229, 571, 181, 2971, 11287, 1621, 1783, 30781, 26731, 46171]}
cores = {}
for name, ps in CORES.items():
    N0 = len(joint([Plane(p) for p in ps])[0])
    est = Fraction(math.lcm(*[p - 1 for p in ps]))
    for p in ps:
        est *= Fraction(int(hit_indicator(p).sum()), p - 1)
    rs = random.Random(name)
    sample = [len(joint([Plane(p, dial=rs.randrange(p - 1)) for p in ps])[0]) for _ in range(CS)]
    arr = np.array(sample)
    cores[name] = dict(primes=ps, N_zero_dial=N0, independence_estimate=float(est), dial_samples=CS,
                       sample_mean=float(arr.mean()), sample_sd=float(arr.std(ddof=1)),
                       sample_median=float(np.median(arr)), sample_min=int(arr.min()), sample_max=int(arr.max()),
                       share_samples_at_or_below_zero_dial=float((arr <= N0).mean()),
                       share_samples_zero=float((arr == 0).mean()), all_even=bool(np.all(arr % 2 == 0)),
                       histogram=dict(zip(*map(lambda x: x.tolist(), np.unique(arr, return_counts=True)))))

verdicts = {
    "E1a_mean_equals_independence_estimate_pairs": "PASS" if mean_ok else "FAIL",
    "E1a_mean_equals_independence_estimate_triples": "PASS" if t_mean_ok else "FAIL",
    "E1b_half_turn_dial_invariance_pairs": "PASS" if half_ok else "FAIL",
    "E1c_N_even_every_dial": "PASS" if (parity_ok and t_parity_ok and all(c["all_even"] for c in cores.values())) else "FAIL",
}
save("E1_dial_landscape", __file__, dict(params=dict(pair_bound=PB, triple_bound=TB, core_samples=CS),
                                         verdicts=verdicts, pairs=pair_summary, triples=trip_summary, cores=cores,
                                         pair_rows=pairs, triple_rows=triples), t0)
print(pair_summary)
print(trip_summary)
for k, v in cores.items():
    print(k, {x: v[x] for x in ("N_zero_dial", "independence_estimate", "sample_mean", "share_samples_at_or_below_zero_dial", "share_samples_zero")})
