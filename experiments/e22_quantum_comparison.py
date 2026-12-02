"""E22 (Phase 3) - Quantum comparison on the class-histogram quantity delta(p) = Hits at even ticks - Hits at odd ticks.
Measured: enumeration and the character-sum class number (both linear in p), and the identity delta = -(3/p) h(-3p)
at larger p (extends the E18 held-out test). Computed: query counts for amplitude estimation and Monte Carlo.
Cited (not implemented): faster classical class-number algorithms.   Usage: python experiments/e22_quantum_comparison.py
"""
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, is_prime_small  # noqa
from lab.landscape import fast_hits  # noqa
from lab.record import save  # noqa

t0 = time.time()


def pick(near):
    p = near | 1
    while not (p % 4 == 1 and is_prime_small(p) and full_reptend(p)):
        p += 2
    return p


def h_minus_3p(p):
    a = np.arange(1, 3 * p, dtype=np.int64)
    L = -np.ones(p, np.int64); L[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; L[0] = 0
    chi = np.where(a % 3 == 0, 0, np.where(a % 3 == 1, 1, -1)) * L[a % p]
    s = int((chi * a).sum())
    return -s // (3 * p)


rows = []
for e in (3, 4, 5, 6, 7):
    p = pick(10 ** e)
    a0 = time.perf_counter(); pos = np.nonzero(fast_hits(p))[0]; delta = int((pos % 2 == 0).sum() - (pos % 2 == 1).sum()); te = time.perf_counter() - a0
    a0 = time.perf_counter(); h = h_minus_3p(p); th = time.perf_counter() - a0
    leg3 = 1 if p % 12 == 1 else -1
    a = int((pos % 2 == 0).sum()) / (p - 1)
    w = math.sqrt(a * (1 - a))
    target_exact = 1 / (2 * (p - 1))            # resolve the integer count exactly
    target_rel = 0.1 * abs(delta) / (2 * (p - 1))  # 10% of delta (delta/2 shifts the even-tick fraction)
    M_exact = math.pi * w / target_exact
    M_rel = math.pi * w / target_rel
    mc_rel = (1.96 * w / target_rel) ** 2
    nbits = p.bit_length()
    rows.append(dict(p=p, delta=delta, h_minus_3p=h, identity_holds=delta == -leg3 * h, enumerate_seconds=te,
                     class_number_sum_seconds=th, ae_queries_exact=M_exact, ae_queries_10pct=M_rel, mc_samples_10pct=mc_rel,
                     modexp_gates_per_query_order_n3=nbits ** 3))
    print(rows[-1], flush=True)
ps = np.array([r["p"] for r in rows], float)
slope_enum = float(np.polyfit(np.log(ps[1:]), np.log([r["enumerate_seconds"] for r in rows][1:]), 1)[0])
slope_cls = float(np.polyfit(np.log(ps[1:]), np.log([r["class_number_sum_seconds"] for r in rows][1:]), 1)[0])
slope_ae = float(np.polyfit(np.log(ps), np.log([r["ae_queries_10pct"] for r in rows]), 1)[0])
slope_mc = float(np.polyfit(np.log(ps), np.log([r["mc_samples_10pct"] for r in rows]), 1)[0])
cited = [
    dict(method="Shanks baby-step giant-step for h(D)", cost="about |D|^(1/4) group operations (|D|^(1/5) under GRH)", reference="D. Shanks, Class number, a theory of factorization, and genera, Proc. Symp. Pure Math. 20 (1971)"),
    dict(method="Hafner-McCurley subexponential class group algorithm", cost="exp(O(sqrt(log|D| log log|D|))) (rigorous version under GRH)", reference="J. L. Hafner, K. S. McCurley, J. Amer. Math. Soc. 2 (1989)"),
    dict(method="Quantum class group algorithms (number fields of fixed degree)", cost="polynomial in log|D|", reference="S. Hallgren, STOC 2005; J.-F. Biasse, F. Song, SODA 2016"),
]
verdict = "PASS" if slope_ae > 0.25 else "FAIL"  # cited Shanks exponent 1/4 is below the amplitude-estimation exponent
save("E22_quantum_comparison", __file__, dict(verdicts={"E22_no_generic_amplitude_estimation_advantage": verdict,
     "E22_identity_holds_at_larger_p": "PASS" if all(r["identity_holds"] for r in rows) else "FAIL"},
     rows=rows, measured_exponents=dict(enumeration=slope_enum, class_number_character_sum=slope_cls),
     computed_exponents=dict(amplitude_estimation_10pct=slope_ae, monte_carlo_10pct=slope_mc), cited_classical_and_quantum=cited,
     reading="Amplitude estimation beats Monte Carlo quadratically (exponent ~1/2 against ~1). It does not beat the classical "
             "algebraic route: delta(p) = -(3/p) h(-3p), and class numbers are computed classically far faster than sqrt(p). "
             "Exact recovery of delta by amplitude estimation needs ~p queries, no better than enumeration. The route to a "
             "genuine quantum advantage for this quantity is algebraic (quantum class group algorithms), not amplitude estimation."), t0)
print(slope_enum, slope_cls, slope_ae, slope_mc)
