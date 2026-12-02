"""E10 (Phase 2, experiment D) - Deterministic controls beyond the Midy relationship.
Usage: python experiments/e10_controls.py [PRIME_BOUND=700] [SHUFFLES=200]
"""
import itertools
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import class_bits, digits, full_reptend, hit_indicator, order, remainders, v2  # noqa
from lab.record import save  # noqa

t0 = time.time()
PB = int(sys.argv[1]) if len(sys.argv) > 1 else 700
SH = int(sys.argv[2]) if len(sys.argv) > 2 else 200
rng = np.random.default_rng(20261202)
FR = [p for p in range(7, PB) if full_reptend(p)]
D = {p: 2 * digits(p).astype(np.int64) - 9 for p in FR}
HIT = {p: hit_indicator(p).astype(np.int64) for p in FR}
HD = {p: HIT[p] * (p - 1) - HIT[p].sum() for p in FR}  # Hit deviation, scaled to integers
CS = {p: HIT[p] * (2 * class_bits(p).astype(np.int64) - 1) for p in FR}


def corr(x, y):
    g = math.gcd(len(x), len(y))
    A, B = x.reshape(-1, g).sum(0), y.reshape(-1, g).sum(0)
    return np.array([int(np.dot(A, np.roll(B, -k))) for k in range(g)], dtype=np.int64)


def class_number(d):  # h(-d) for d = 3 mod 4, by counting reduced forms ax^2 + bxy + cy^2 of discriminant -d
    h, b = 0, 1
    while 3 * b * b <= d:
        n = (b * b + d) // 4
        for a in range(b, math.isqrt(n) + 1):
            if n % a == 0:
                h += 1 if a in (b, n // a) else 2
        b += 2
    return h


d1 = d2 = True
n1 = n2 = odd_even_nonzero = odd_even_free = 0
for p, q in itertools.permutations(FR, 2):
    for odd in (D[p], CS[p]):
        C = corr(odd, HD[q])
        if v2(p - 1) >= v2(q - 1):
            n1 += 1
            d1 &= not C.any()
        else:
            odd_even_free += 1
            odd_even_nonzero += bool(C.any())
    if p < q and v2(p - 1) != v2(q - 1):
        n2 += 1
        d2 &= not corr(CS[p], CS[q]).any()

worst = 0.0
for p in FR:
    n, r = p - 1, remainders(p).astype(float)
    j = np.arange(1, n)
    Fd, Fr = np.fft.fft(D[p].astype(float))[1:], np.fft.fft(r)[1:]
    # FFT of r_{t+1} is w^{+j} times FFT of r_t
    pred = 2 * (10 - np.exp(2j * np.pi * j / n)) / p * Fr
    worst = max(worst, float(np.abs(Fd - pred).max() / np.abs(Fd).max()))

three = [p for p in FR if p % 4 == 3 and p > 7]
h = {p: class_number(p) for p in three}
alt = {p: int(D[p][::2].sum() - D[p][1::2].sum()) for p in three}
d4a = all(alt[p] == -22 * h[p] for p in three)
g2 = [(p, q) for p, q in itertools.combinations(three, 2) if math.gcd(p - 1, q - 1) == 2]
d4b = all(int(corr(D[p], D[q])[0]) == 242 * h[p] * h[q] for p, q in g2)

pairs = [(p, q) for p, q in itertools.combinations(FR, 2) if v2(p - 1) == v2(q - 1)]
rows = []
for p, q in pairs:
    g = math.gcd(p - 1, q - 1)
    real = int(np.abs(corr(D[p], D[q])).max())
    A = D[p].reshape(-1, g).sum(0)
    half = np.tile(D[q][: (q - 1) // 2], (SH, 1))
    half = rng.permuted(half, axis=1)
    B = np.concatenate([half, -half], axis=1).reshape(SH, -1, g).sum(1)
    null = np.abs(np.fft.ifft(np.conj(np.fft.fft(A))[None, :] * np.fft.fft(B, axis=1), axis=1).real).max(1)
    # gear controls: D at k*t, k a unit mod q-1. Base-10 digits of the base-10 wheel are kept, the reading speed changes.
    units = [k for k in range(1, q - 1) if math.gcd(k, q - 1) == 1]
    gear = []
    seen = set()
    for k in units:
        if k % g in seen:
            continue
        seen.add(k % g)
        gear.append(int(np.abs(corr(D[p], D[q][(k * np.arange(q - 1)) % (q - 1)])).max()))
    rows.append(dict(p=p, q=q, g=g, real_max=real, pct_midy=float((null < real - 1e-6).mean()),
                     gears=len(gear), gear_rank_below=float(np.mean([x < real for x in gear])),
                     gear_rank_tied=float(np.mean([x == real for x in gear]))))


def summ(R):
    if not R:
        return None
    x = np.array([r["pct_midy"] for r in R])
    return dict(pairs=len(R), median_pct=float(np.median(x)), share_above_95=float((x >= .95).mean()), share_below_5=float((x < .05).mean()))


multi = [r for r in rows if r["gears"] >= 8]
d5 = dict(all=summ(rows), gcd2=summ([r for r in rows if r["g"] == 2]), gcd_above_2=summ([r for r in rows if r["g"] > 2]))
d6 = dict(pairs_with_8_or_more_gears=len(multi),
          mean_mid_rank=float(np.mean([r["gear_rank_below"] + r["gear_rank_tied"] / 2 for r in multi])) if multi else None)
verdicts = {"D1_mixed_parity_silence": "PASS" if d1 else "FAIL", "D2_class_sign_silence": "PASS" if d2 else "FAIL",
            "D3_filter_law": "PASS" if worst < 1e-9 else "FAIL", "D4_class_number": "PASS" if d4a and d4b else "FAIL"}
save("E10_controls", __file__, dict(params=dict(prime_bound=PB, shuffles=SH, seed=20261202), verdicts=verdicts,
     d1=dict(checked=n1, other_case=odd_even_free, other_case_nonzero=odd_even_nonzero), d2_pairs=n2, d3_worst_relative_error=worst,
     d4=dict(primes=len(three), gcd2_pairs=len(g2), h={str(p): h[p] for p in three}), d5=d5, d6=d6, rows=rows), t0)
print("d1", n1, odd_even_free, odd_even_nonzero, "d2", n2, "d3", worst, "d4", len(three), len(g2), d4a, d4b)
print(d5, d6, sep="\n")
bad = [(p, alt[p], h[p]) for p in three if alt[p] != -22 * h[p]][:6]
print("d4 mismatches", bad)
