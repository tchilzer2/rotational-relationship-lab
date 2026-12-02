"""E9 (Phase 2, experiment C) - Multi-plane Hit landscapes: partial, simultaneous and repeated Hits across dials.

Usage: python experiments/e9_multiplane.py [TRIPLE_BOUND=200] [DIALS_PER_ROSTER=300]
"""
import itertools
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, hit_indicator, pair_landscape, triple_landscape  # noqa
from lab.record import save  # noqa

t0 = time.time()
TB = int(sys.argv[1]) if len(sys.argv) > 1 else 200
DS = int(sys.argv[2]) if len(sys.argv) > 2 else 300
rng = np.random.default_rng(20261202)
FR = [p for p in range(7, 800) if full_reptend(p)]
HALF = {p: hit_indicator(p)[: (p - 1) // 2] for p in FR}  # one half-turn of the Hit set
for p in FR:  # this is what allows the half-period arrays; checked, not assumed
    assert np.array_equal(hit_indicator(p), np.tile(HALF[p], 2))


def tiled(ind, dial, n):
    return np.resize(np.roll(ind, -dial), n)  # ind(t + dial), repeated to length n


def profile(inds, dials, n):
    W = np.zeros(n, np.int8)
    for a, d in zip(inds, dials):
        W += tiled(a, d, n)
    return W


def poisson_binomial(qs):
    c = [Fraction(1)]
    for q in qs:
        c = [(c[j] * (1 - q) if j < len(c) else 0) + (c[j - 1] * q if j else 0) for j in range(len(c) + 1)]
    return c


# ---- C1 (all dials, exact), C2/C3 on full periods (no half-turn shortcut)
c1_ok, c1_rosters = True, []
for ps in [(7, 17, 19), (7, 19, 23), (7, 17, 23), (17, 19, 23), (7, 19, 29), (7, 17, 29), (7, 19, 61)]:
    H = [hit_indicator(p) for p in ps]
    m = [len(a) for a in H]
    T = math.lcm(*m)
    tot = np.zeros(len(ps) + 1, np.int64)
    settings = 0
    for d in itertools.product([0], *[range(x) for x in m[1:]]):  # a global shift changes nothing
        tot += np.bincount(profile(H, d, T), minlength=len(ps) + 1)
        settings += 1
    want = [T * x for x in poisson_binomial([Fraction(int(a.sum()), len(a)) for a in H])]
    ok = [Fraction(int(x), settings) for x in tot] == want
    c1_ok &= ok
    c1_rosters.append(dict(roster=ps, T=T, dial_settings=settings, mean_n_j=[str(x) for x in want], exact=ok))

c2_ok, c3_ok, checked = True, True, 0
while checked < 2000:
    k = int(rng.integers(2, 6))
    ps = [int(x) for x in rng.choice(FR[:14], k, replace=False)]
    H = [hit_indicator(p) for p in ps]
    T = math.lcm(*[len(a) for a in H])
    if T > 300_000:
        continue
    d = [int(rng.integers(len(a))) for a in H]
    W = profile(H, d, T).astype(np.int64)
    c2_ok &= bool(np.array_equal(W, np.roll(W, -(T // 2)))) and not (np.bincount(W) % 2).any()
    h = [Fraction(int(a.sum()), len(a)) for a in H]
    c3_ok &= Fraction(int(W.sum()), T) == sum(h)
    second = Fraction(0)
    for i, j in itertools.combinations(range(k), 2):  # N_ij counted over lcm(m_i, m_j), from the pair landscape
        Tij = math.lcm(len(H[i]), len(H[j]))
        L = pair_landscape(ps[i], ps[j])
        second += 2 * Fraction(int(L[(d[j] - d[i]) % len(L)]), Tij)
    c3_ok &= Fraction(int((W * W).sum()), T) == sum(h) + second
    checked += 1

# ---- C4: pairwise coprime half-periods give dial-independent counts
c4_ok, c4 = True, []
for k in (2, 3, 4):
    for ps in itertools.combinations(FR[:16], k):
        n = [(p - 1) // 2 for p in ps]
        if any(math.gcd(a, b) > 1 for a, b in itertools.combinations(n, 2)) or math.prod(n) > 2_000_000:
            continue
        T2 = math.prod(n)
        ref = np.bincount(profile([HALF[p] for p in ps], [0] * k, T2), minlength=k + 1)
        for _ in range(20):
            d = [int(rng.integers(x)) for x in n]
            c4_ok &= bool(np.array_equal(ref, np.bincount(profile([HALF[p] for p in ps], d, T2), minlength=k + 1)))
        c4.append(dict(roster=ps, n_j_per_T=[int(2 * x) for x in ref]))

# ---- C5: all pairs flat, triple not flat?
flat = {}
small = [p for p in FR if p < TB]
for a, b in itertools.combinations(small, 2):
    L = pair_landscape(a, b)
    flat[a, b] = bool(L.min() == L.max())
c5_tested, c5_nontrivial, c5_found = 0, 0, []
for ps in itertools.combinations(small, 3):
    if all(flat[x] for x in itertools.combinations(ps, 2)):
        c5_tested += 1
        c5_nontrivial += any(math.gcd((a - 1) // 2, (b - 1) // 2) > 1 for a, b in itertools.combinations(ps, 2))
        L = triple_landscape(ps)
        if L.min() != L.max():
            c5_found.append(dict(roster=ps, min=int(L.min()), max=int(L.max()), mean=float(L.mean())))

# ---- C6: 4 to 7 planes, random dials, against random half-turn-invariant Hit sets of the same sizes


def survey(inds, n):
    N, runs = [], []
    k = len(inds)
    for _ in range(DS):
        d = [int(rng.integers(len(a))) for a in inds]
        full = profile(inds, d, n) == k
        N.append(int(2 * full.sum()))
        runs.append(int((full & np.roll(full, -1)).sum() * 2))
    N, runs = np.array(N), np.array(runs)
    return dict(median_N=float(np.median(N)), mean_N=float(N.mean()), share_N0=float((N == 0).mean()),
                share_N2=float((N == 2).mean()), share_repeated=float((runs > 0).mean()))


c6 = []
for k in (4, 5, 6, 7):
    made, seen, attempts = 0, set(), 0
    while made < 12 and attempts < 200_000:
        attempts += 1
        ps = tuple(sorted(int(x) for x in rng.choice(FR, k, replace=False)))
        n = math.lcm(*[(p - 1) // 2 for p in ps])
        if n > 400_000 or ps in seen:
            continue
        seen.add(ps)
        inds = [HALF[p] for p in ps]
        ctrl = [rng.permutation(a) for a in inds]
        est = 2 * n * math.prod(a.sum() / len(a) for a in inds)
        c6.append(dict(planes=k, roster=ps, half_T=n, estimate=float(est), real=survey(inds, n), control=survey(ctrl, n)))
        made += 1
    print("k", k, "rosters", made, "attempts", attempts, round(time.time() - t0), "s", flush=True)

c6_summary = {}
for k in (4, 5, 6, 7):
    R = [r for r in c6 if r["planes"] == k]
    if R:
        c6_summary[k] = dict(rosters=len(R), **{f"{w}_{f}": float(np.mean([r[w][f] for r in R]))
                             for w in ("real", "control") for f in ("share_N0", "share_N2", "share_repeated")})
verdicts = {"C1_dial_mean_is_poisson_binomial": "PASS" if c1_ok else "FAIL",
            "C2_half_turn_profile_and_even_counts": "PASS" if c2_ok else "FAIL",
            "C3_mean_and_variance_law": "PASS" if c3_ok else "FAIL",
            "C4_coprime_half_periods_flat": "PASS" if c4_ok and c4 else "FAIL"}
save("E9_multiplane", __file__, dict(params=dict(triple_bound=TB, dials_per_roster=DS, seed=20261202), verdicts=verdicts,
     c1=c1_rosters, c2_c3_rosters_checked=checked, c4_rosters=len(c4), c4=c4,
     c5=dict(primes_below=TB, all_pairs_flat_triples=c5_tested, of_which_not_coprime=c5_nontrivial, not_flat=c5_found),
     c6_summary=c6_summary, c6=c6), t0)
print("C4 rosters", len(c4), "| C5", c5_tested, c5_nontrivial, len(c5_found), c5_found[:8])
for k, v in c6_summary.items():
    print(k, {a: round(b, 4) for a, b in v.items()})
