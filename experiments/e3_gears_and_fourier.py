"""E3 - Same prime, different bases = one wheel at different gear ratios.  E5 - the pair dial landscape is a
cross-correlation, so one FFT gives every dial at once.

Usage: python experiments/e3_gears_and_fourier.py [PRIME_BOUND=2000]
"""
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, hit_indicator, order, pair_landscape, pair_landscape_fft, primes_upto, remainders  # noqa
from lab.record import save  # noqa

t0 = time.time()
PB = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
PR = [p for p in primes_upto(PB) if p > 5]

# ---------------------------------------------------------------- E3a: gear law r_{b2}(t) = r_{b1}(k t)
checked = mismatches = 0
hitset_same = True
for p in PR:
    roots = [b for b in range(2, 31) if b % p and order(b, p) == p - 1]
    if len(roots) < 2:
        continue
    b1 = roots[0]
    R1 = remainders(p, b1)
    log = np.empty(p, np.int64)
    log[R1] = np.arange(p - 1)
    S1 = set(np.nonzero(hit_indicator(p, b1))[0].tolist())
    for b2 in roots[1:]:
        k = int(log[b2 % p])  # b2 = b1^k
        R2 = remainders(p, b2)
        checked += 1
        if not np.array_equal(R2, R1[(k * np.arange(p - 1)) % (p - 1)]):
            mismatches += 1
        # The set of Hit remainders {r : 3 | p + r} does not depend on the base at all
        hitset_same &= set(R2[hit_indicator(p, b2)].tolist()) == set(R1[hit_indicator(p, b1)].tolist())

# ---------------------------------------------------------------- E3b: base 100 = base 10 at gear 2
FR = [p for p in PR if full_reptend(p)]
b100 = all(order(100, p) == (p - 1) // 2 for p in FR)

# ---------------------------------------------------------------- E3c: same-prime vs same-base pairs (dial landscapes)
same_prime, same_base = [], []
for p in FR[:120]:
    roots = [b for b in range(2, 31) if b % p and order(b, p) == p - 1 and b != 10]
    if not roots:
        continue
    L = pair_landscape(p, p, b=10, bq=roots[0])
    h = int(hit_indicator(p).sum())
    est = h * h / (p - 1)
    same_prime.append(dict(p=p, b2=roots[0], cv=float(L.std() / L.mean()), min_over_mean=float(L.min() / est),
                           max_over_mean=float(L.max() / est)))
for p, q in zip(FR[:120], FR[1:121]):
    L = pair_landscape(p, q)
    same_base.append(dict(p=p, q=q, cv=float(L.std() / L.mean()), min_over_mean=float(L.min() / L.mean()),
                          max_over_mean=float(L.max() / L.mean())))

# ---------------------------------------------------------------- E5: FFT = brute force, and timing
fft_ok, timing = True, []
for p, q in [(97, 193), (1153, 2017), (7057, 3137), (46171, 30781)]:
    a = time.perf_counter(); Lf = pair_landscape_fft(p, q); tf = time.perf_counter() - a
    a = time.perf_counter(); Lb = pair_landscape(p, q); tb = time.perf_counter() - a
    fft_ok &= bool(np.array_equal(Lf, Lb))
    timing.append(dict(p=p, q=q, g=len(Lf), dial_settings=math.gcd(p - 1, q - 1), fft_seconds=tf, direct_seconds=tb,
                       spectrum_top=[int(x) for x in np.argsort(-np.abs(np.fft.fft(Lf - Lf.mean())))[:6]]))

verdicts = {"E3a_gear_law": "PASS" if mismatches == 0 else "FAIL",
            "E3a_hit_remainders_base_independent": "PASS" if hitset_same else "FAIL",
            "E3b_base100_half_period": "PASS" if b100 else "FAIL",
            "E5_fft_equals_exact": "PASS" if fft_ok else "FAIL"}
save("E3_gears_and_fourier", __file__, dict(params=dict(prime_bound=PB), verdicts=verdicts,
     gear=dict(base_pairs_checked=checked, mismatches=mismatches, full_reptend_primes_checked_base100=len(FR)),
     same_prime_pairs=same_prime, same_base_pairs=same_base,
     summary=dict(same_prime_median_cv=float(np.median([d["cv"] for d in same_prime])),
                  same_base_median_cv=float(np.median([d["cv"] for d in same_base])),
                  same_prime_median_min=float(np.median([d["min_over_mean"] for d in same_prime])),
                  same_base_median_min=float(np.median([d["min_over_mean"] for d in same_base]))),
     fft_timing=timing), t0)
