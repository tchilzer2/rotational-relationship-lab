"""E20 (Phase 3) - Artin probe to 10^7, and the 0-9 digit language across scales.
Usage: python experiments/e20_artin_language.py [BOUND=10000000]
"""
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.landscape import fast_remainders  # noqa
from lab.record import save  # noqa

t0 = time.time()
X = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000
ARTIN = 0.3739558136192022880547280543464164151116
spf = np.zeros(X + 1, np.int32)
for i in range(2, int(X ** 0.5) + 1):
    if spf[i] == 0:
        blk = spf[i * i::i]
        blk[blk == 0] = i
spf[(spf == 0)] = np.arange(X + 1, dtype=np.int32)[spf == 0]
primes = np.nonzero(spf[2:] == np.arange(2, X + 1))[0] + 2


def factors(n):
    out = set()
    while n > 1:
        q = int(spf[n]); out.add(q)
        while n % q == 0:
            n //= q
    return out


fr = np.zeros(len(primes), bool)
for i, p in enumerate(primes.tolist()):
    if p in (2, 5):
        continue
    fr[i] = all(pow(10, (p - 1) // q, p) != 1 for q in factors(p - 1))
checkpoints = []
for e in range(3, int(math.log10(X)) + 1):
    k = int(np.searchsorted(primes, 10 ** e, side="right"))
    d = fr[:k].mean()
    checkpoints.append(dict(bound=f"10^{e}", primes=k, full_reptend=int(fr[:k].sum()), density=float(d),
                            relative_error=float(d / ARTIN - 1), binomial_sd_relative=float(math.sqrt(ARTIN * (1 - ARTIN) / k) / ARTIN)))
    print(checkpoints[-1], flush=True)

# 0-9 language: exact digit counts and Hit counts (full reptend => r runs over every residue 1..p-1)
FRP = primes[fr]
worst_digit, hits_ok, direct_checked = 0.0, True, 0
for p in FRP[FRP < 10 ** 6].tolist():
    if p < 7:
        continue
    counts = [((d + 1) * p - 1) // 10 - (d * p - 1) // 10 - (1 if d == 0 else 0) for d in range(10)]
    worst_digit = max(worst_digit, max(abs(c - (p - 1) / 10) for c in counts))
    a = (-p) % 3
    h = (p - 1 - a) // 3 + 1
    hits_ok &= h * 3 - (p - 1) == (2 if p % 3 == 2 else 0)
    if p < 10 ** 5:  # direct check of the counting formulas
        r = fast_remainders(p)
        assert np.bincount((10 * r) // p, minlength=10).tolist() == counts
        assert int(((p + r) % 3 == 0).sum()) == h
        direct_checked += 1
final = checkpoints[-1]
verdicts = {"E20a_artin_density_within_0.5pct": "PASS" if abs(final["relative_error"]) < 0.005 else "FAIL",
            "E20b_digit_counts_within_1": "PASS" if worst_digit < 1 else "FAIL",
            "E20b_hit_offsets_as_stated": "FAIL" if hits_ok else "FAIL (and formula wrong)"}
save("E20_artin_language", __file__, dict(params=dict(bound=X), verdicts=verdicts, artin_constant=ARTIN, checkpoints=checkpoints,
     digit_language=dict(primes_checked=int((FRP < 10 ** 6).sum()), direct_checked=direct_checked, worst_digit_deviation=worst_digit,
                         hit_count_rule="Hits = (p-1)/3 if p = 1 mod 3, and (p-1)/3 + 2/3 if p = 2 mod 3", hit_rule_holds=bool(hits_ok))), t0)
