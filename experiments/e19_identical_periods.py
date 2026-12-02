"""E19 (Phase 3) - Planes with identical periods from different (p, b).  Usage: python experiments/e19_identical_periods.py"""
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import factorize, full_reptend, hit_indicator, is_prime_small, order  # noqa
from lab.record import save  # noqa

t0 = time.time()


def element_of_order(q, m):
    f = factorize(q - 1)
    for g in range(2, q):
        if all(pow(g, (q - 1) // r, q) != 1 for r in f):
            return pow(g, (q - 1) // m, q)


def landscape(H1, H2, g):
    A = np.bincount(np.nonzero(H1)[0] % g, minlength=g).astype(float)
    B = np.bincount(np.nonzero(H2)[0] % g, minlength=g).astype(float)
    return np.rint(np.fft.ifft(np.conj(np.fft.fft(A)) * np.fft.fft(B)).real)


ident, diff = [], []
FR = [p for p in range(101, 3000) if full_reptend(p)]
for p in FR:
    m = p - 1
    Hp = hit_indicator(p)
    qs = [q for q in range(p + m, 40 * p, m) if is_prime_small(q)][:3]
    for q in qs:
        c = element_of_order(q, m)
        assert order(c, q) == m
        L = landscape(Hp, hit_indicator(q, c), m)
        ident.append(dict(p=p, q=q, base_q=c, m=m, cv=float(L.std() / L.mean()), cv_sqrt_m=float(L.std() / L.mean() * math.sqrt(m))))
    partners = [q for q in range(p + m, 40 * p, m) if is_prime_small(q) and full_reptend(q)][:3]
    for q in partners:  # different periods, same g = m: base 10 on both, (p - 1) | (q - 1)
        L = landscape(Hp, hit_indicator(q), m)
        diff.append(dict(p=p, q=q, m=m, ratio=(q - 1) // m, cv=float(L.std() / L.mean())))
ratio = float(np.median([r["cv"] for r in ident]) / np.median([r["cv"] for r in diff]))
cvm = float(np.median([r["cv_sqrt_m"] for r in ident]))
verdicts = {"E19a_identical_periods_couple_more": "PASS" if ratio >= 1.5 else "FAIL",
            "E19b_cv_sqrt_m_near_sqrt8": "PASS" if abs(cvm / math.sqrt(8) - 1) < 0.05 else "FAIL"}
by_ratio = {}
for r in diff:
    by_ratio.setdefault(min(r["ratio"], 10), []).append(r["cv"] * math.sqrt(r["m"]))
save("E19_identical_periods", __file__, dict(verdicts=verdicts, identical_pairs=len(ident), different_pairs=len(diff),
     median_cv_ratio=ratio, median_cv_sqrt_m_identical=cvm, sqrt8=math.sqrt(8),
     different_period_cv_sqrt_m_by_period_ratio={str(k): float(np.median(v)) for k, v in sorted(by_ratio.items())},
     identical=ident[:300], different=diff[:300]), t0)
print(verdicts, ratio, cvm, {k: round(float(np.median(v)), 3) for k, v in sorted(by_ratio.items())})
