"""E11 (Phase 2, experiment B) - Mixed-base combinations.  Usage: python experiments/e11_mixed_base.py"""
import itertools
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, hit_indicator, order, pair_landscape, primes_upto  # noqa
from lab.record import save  # noqa

t0 = time.time()
rng = np.random.default_rng(20261202)
FR = [p for p in range(7, 2000) if full_reptend(p)]

# ---- B1
b1_ok, n_pairs, n_coprime, exc = True, 0, 0, []
for p, q in itertools.combinations(FR, 2):
    L = pair_landscape(p, q)
    flat = L.min() == L.max()
    cop = math.gcd((p - 1) // 2, (q - 1) // 2) == 1
    n_pairs += 1
    n_coprime += cop
    if flat != cop:
        exc.append((p, q, math.gcd((p - 1) // 2, (q - 1) // 2)))
b1_ok = not exc


def gear(H, k):
    n = len(H)
    return H[(k * np.arange(n)) % n]


def corr(a, b):  # N(d) = #{x: a(x) and b(x + d)}
    return np.rint(np.fft.ifft(np.conj(np.fft.fft(a.astype(float))) * np.fft.fft(b.astype(float))).real).astype(np.int64)


# ---- B2
b2_ok, b2_n = True, 0
for p in [p for p in FR if p < 400]:
    H = hit_indicator(p)
    n = p - 1
    for k in [k for k in range(3, n) if math.gcd(k, n) == 1][:25]:
        # N_k(d): first plane at x, second reads gear k with its own dial: H(kx + d)
        ki = pow(k, -1, n)
        Nk = np.array([int((H & H[(k * np.arange(n) + d) % n]).sum()) for d in range(n)])
        Ni = np.array([int((H & H[(ki * np.arange(n) + d) % n]).sum()) for d in range(n)])
        b2_ok &= bool(np.array_equal(Nk, Ni[(-ki * np.arange(n)) % n]))
        b2_n += 1

# ---- B3: spread over dials against p
spread = []
for lo, hi in [(1000, 1200), (3000, 3300), (10000, 10600), (30000, 31000)]:
    ps = [p for p in primes_upto(hi) if p > lo and order(10, p) == p - 1][:25]
    vals = []
    for p in ps:
        H = hit_indicator(p)
        n = p - 1
        for _ in range(3):
            while True:
                k = int(rng.integers(2, n - 1))
                if math.gcd(k, n) == 1:
                    break
            L = corr(H, gear(H, k))
            vals.append(float(L.std() / L.mean() * math.sqrt(p)))
    spread.append(dict(range=[lo, hi], primes=len(ps), median_cv_sqrt_p=float(np.median(vals)), q10=float(np.quantile(vals, .1)), q90=float(np.quantile(vals, .9))))
med = [s["median_cv_sqrt_p"] for s in spread]
b3_ok = max(med) / min(med) < 1.5

# ---- B4
def roots(p, top=40):
    return [b for b in range(2, min(top, p)) if order(b, p) == p - 1]

PR = [p for p in primes_upto(200) if p > 7]
pair_min = []
for p in PR:
    R = roots(p)
    H = {b: hit_indicator(p, b) for b in R}
    best = min(((int(corr(H[a], H[b]).min()), a, b) for a, b in itertools.combinations(R, 2)), default=None)
    if best:
        pair_min.append(dict(p=p, min_N=best[0], bases=best[1:]))
two_pairs = [x for x in pair_min if x["min_N"] == 2]
# Added after the first run (no prediction attached): the minimum is usually 0 and hides where N = 2 occurs.
n2 = []
for p in PR:
    R = roots(p)
    H = {b: hit_indicator(p, b) for b in R}
    for x, y in itertools.combinations(R, 2):
        L = corr(H[x], H[y])
        for d in np.nonzero(L == 2)[0][:1]:
            t = np.arange(p - 1)
            assert int((H[x][t] & H[y][(t + d) % (p - 1)]).sum()) == 2
            n2.append(dict(p=p, bases=[x, y], dial=int(d), period=p - 1))
n2_primes = sorted({r["p"] for r in n2})

two_state, searched = [], 0
S = [p for p in PR if p < 62]
for p in S:
    R = roots(p, 20)[:5]
    Hp = {b: hit_indicator(p, b) for b in R}
    for q in S:
        if q == p:
            continue
        for b3 in roots(q, 12)[:3]:
            Hq = hit_indicator(q, b3)
            T = math.lcm(p - 1, q - 1)
            g = math.gcd(p - 1, q - 1)
            F = np.fft.fft(np.bincount(np.nonzero(Hq)[0] % g, minlength=g).astype(float))
            for a, b in itertools.combinations(R, 2):
                for o2 in range((p - 1) // 2):
                    J = Hp[a] & np.roll(Hp[b], -o2)
                    C = np.bincount(np.nonzero(J)[0] % g, minlength=g).astype(float)
                    N = np.rint(np.fft.ifft(np.conj(np.fft.fft(C)) * F).real).astype(int)
                    searched += g
                    for o3 in np.nonzero(N == 2)[0]:
                        two_state.append(dict(planes=[(p, a, 0), (p, b, o2), (q, b3, int(o3))], T=T))
two_state.sort(key=lambda r: r["T"])
# direct re-check of the smallest period found
if two_state:
    r = two_state[0]
    t = np.arange(r["T"])
    ok = np.ones(r["T"], bool)
    for p, b, d in r["planes"]:
        ok &= hit_indicator(p, b)[(t + d) % (p - 1)]
    r["ticks"] = np.nonzero(ok)[0].tolist()

verdicts = {"B1_flat_iff_coprime_half_periods": "PASS" if b1_ok else "FAIL", "B2_gear_duality": "PASS" if b2_ok else "FAIL",
            "B3_spread_scales_as_inverse_sqrt": "PASS" if b3_ok else "FAIL"}
save("E11_mixed_base", __file__, dict(params=dict(seed=20261202), verdicts=verdicts,
     b1=dict(pairs=n_pairs, coprime=n_coprime, exceptions=exc[:50], exceptions_count=len(exc)), b2_checked=b2_n, b3=spread,
     b4=dict(same_prime_pairs=pair_min, two_state_pairs=two_pairs, n2_primes=n2_primes, n2_examples=n2[:20], n2_pairs=len(n2), triples_dial_settings=searched, two_state_triples=len(two_state),
             smallest=two_state[:10])), t0)
print("B1", n_pairs, n_coprime, len(exc), exc[:8], "\nB2", b2_ok, b2_n, "\nB3", spread, "\nB4 two-state pairs", two_pairs[:5],
      "\ntriples", searched, len(two_state), two_state[:2])
print("N=2 primes", len(n2_primes), n2_primes[:12], "of", len(PR), n2[:2])
