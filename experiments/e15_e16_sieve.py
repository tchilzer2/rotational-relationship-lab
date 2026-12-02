"""E15 - non-uniform Hit histograms (B1 converse);  E16 - exact sieve for two-state pairs.
Usage: python experiments/e15_e16_sieve.py [BOUND=100000] [WORKERS=14]
"""
import math
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import factorize, primes_upto  # noqa
from lab.landscape import fast_hits  # noqa
from lab.record import save  # noqa


def divisors(f):
    ds = [1]
    for q, e in f.items():
        ds = [d * q ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def work(p):
    f = factorize(p - 1)
    if any(pow(10, (p - 1) // q, p) == 1 for q in f):
        return None  # not full reptend in base 10
    H = fast_hits(p)
    pos = np.nonzero(H)[0]
    n = (p - 1) // 2
    uniform = [l for l in factorize(n) if len(set(np.bincount(pos % l, minlength=l).tolist())) == 1]
    flagged = []
    for d in divisors(f):
        if d % 2 or d == 1:
            continue
        c = np.bincount(pos % d, minlength=d)
        if ((c == 1) | (c == 2)).any():
            flagged.append(d)
    return p, uniform, flagged


if __name__ == "__main__":
    t0 = time.time()
    X = int(sys.argv[1]) if len(sys.argv) > 1 else 100_000
    W = int(sys.argv[2]) if len(sys.argv) > 2 else 14
    ps = [p for p in primes_upto(X) if p >= 7]
    with ProcessPoolExecutor(W) as ex:
        out = [r for r in ex.map(work, ps, chunksize=16) if r]
    print("primes", len(out), round(time.time() - t0), "s", flush=True)
    uniform_cases = [(p, u) for p, u, _ in out if u]
    bucket = defaultdict(list)
    for p, _, fl in out:
        for d in fl:
            bucket[d].append(p)
    cand = []
    for d, L in bucket.items():
        for i, p in enumerate(L):
            for q in L[i + 1:]:
                if math.gcd(p - 1, q - 1) == d:
                    cand.append((p, q, d))
    total_pairs = len(out) * (len(out) - 1) // 2
    print("candidates", len(cand), "of", total_pairs, round(time.time() - t0), "s", flush=True)
    cache = {}

    def counts(p, g):
        if p not in cache:
            cache[p] = np.nonzero(fast_hits(p))[0]
        return np.bincount(cache[p] % g, minlength=g).astype(float)

    two_state, mins = [], []
    for p, q, g in cand:
        A, B = counts(p, g), counts(q, g)
        L = np.rint(np.fft.ifft(np.conj(np.fft.fft(A)) * np.fft.fft(B)).real).astype(np.int64)
        mins.append((int(L.min()), p, q, g))
        if (L == 2).any():
            two_state.append((p, q, g, int(np.argmax(L == 2))))
    pos_min = sorted(m for m in mins if m[0] > 0)[:15]
    s_max = {}
    for p, _, fl in out:
        if fl:
            s_max[p] = (p - 1) // min(fl)  # largest coset size with a class holding 1-2 Hits
    ratio = sorted(((s / (math.sqrt(p) * math.log(p)), p, s) for p, s in s_max.items()), reverse=True)[:10]
    verdicts = {"E15_histograms_non_uniform": "PASS" if not uniform_cases else "FAIL",
                "E16_no_two_state_pair": "PASS" if not two_state else "FAIL"}
    save(f"E15_E16_sieve_{X}", __file__, dict(params=dict(bound=X), verdicts=verdicts, full_reptend_primes=len(out),
         all_pairs=total_pairs, candidate_pairs=len(cand), two_state_pairs=two_state[:50],
         uniform_cases=uniform_cases[:50], smallest_positive_min_N=pos_min,
         candidates_with_min_N_0=sum(m[0] == 0 for m in mins),
         largest_coset_ratio_to_sqrt_p_log_p=ratio), t0)
    print("two-state", two_state[:5], "uniform", uniform_cases[:5], "\nsmallest positive min", pos_min[:6], "\nratio", ratio[:4])
