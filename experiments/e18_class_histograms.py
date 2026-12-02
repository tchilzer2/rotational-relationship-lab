"""E18 (Phase 3) - Even/odd Hit difference as class numbers; the exact landscape of the 1024-bit planes.
Usage: python experiments/e18_class_histograms.py [BOUND=100000] [SPLIT=50000]
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, primes_upto  # noqa
from lab.landscape import fast_hits  # noqa
from lab.record import RESULTS, save  # noqa

t0 = time.time()
X = int(sys.argv[1]) if len(sys.argv) > 1 else 100_000
SPLIT = int(sys.argv[2]) if len(sys.argv) > 2 else 50_000


def legendre_table(p):
    t = -np.ones(p, np.int64)
    t[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1
    t[0] = 0
    return t


def class_number(D, chi):  # h(D) for fundamental D < -4: -(1/|D|) sum_{a<|D|} chi(a) a
    a = np.arange(1, abs(D), dtype=np.int64)
    s = int((chi(a) * a).sum())
    assert s % abs(D) == 0
    return -s // abs(D)


rows, zero_ok = [], True
for p in primes_upto(X):
    if p < 7 or not full_reptend(p):
        continue
    H = fast_hits(p)
    pos = np.nonzero(H)[0]
    delta = int((pos % 2 == 0).sum() - (pos % 2 == 1).sum())
    if p % 4 == 3:
        zero_ok &= delta == 0
        continue
    L = legendre_table(p)
    chi4 = lambda a: np.where(a % 2 == 0, 0, np.where(a % 4 == 1, 1, -1))
    chi3 = lambda a: np.where(a % 3 == 0, 0, np.where(a % 3 == 1, 1, -1))
    h4 = class_number(-4 * p, lambda a: chi4(a) * L[a % p])
    h3 = class_number(-3 * p, lambda a: chi3(a) * L[a % p])
    rows.append(dict(p=p, cls=p % 24, delta=delta, h4p=h4, h3p=h3))
print("rows", len(rows), "zero for p=3 mod 4:", zero_ok, round(time.time() - t0), "s", flush=True)

fits, test_ok, any_fit = {}, True, True
for c in sorted({r["cls"] for r in rows}):
    tr = [r for r in rows if r["cls"] == c and r["p"] < SPLIT]
    te = [r for r in rows if r["cls"] == c and r["p"] >= SPLIT]
    M = np.array([[r["h4p"], r["h3p"], 1] for r in tr], float)
    y = np.array([r["delta"] for r in tr], float)
    coef = np.linalg.lstsq(M, y, rcond=None)[0]
    q = [Fraction(float(x)).limit_denominator(12) for x in coef]
    exact_train = all(q[0] * r["h4p"] + q[1] * r["h3p"] + q[2] == r["delta"] for r in tr)
    held = [q[0] * r["h4p"] + q[1] * r["h3p"] + q[2] == r["delta"] for r in te]
    fits[c] = dict(train=len(tr), test=len(te), coef_h4p=str(q[0]), coef_h3p=str(q[1]), const=str(q[2]),
                   exact_on_train=exact_train, held_out_exact=int(sum(held)))
    any_fit &= exact_train
    test_ok &= exact_train and all(held)
    print(c, fits[c], flush=True)

# E18b: the twelve 1024-bit planes
P = [int(d["p"]) for d in json.loads((RESULTS / "E4_planes_1024_12.json").read_text())]
mod4 = [p % 4 for p in P]
h = [(p - 1 - (-p) % 3) // 3 + 1 for p in P]  # Hits = residues r in [1, p-1] with r = -p (mod 3)
flat = all(x == 3 for x in mod4)
dens4 = math.prod(Fraction(hh, p - 1) for hh, p in zip(h[:4], P[:4]))
e12 = json.loads((RESULTS / "E12_dials_1024.json").read_text())["density"]
inside = {k: v["wilson95"][0] <= float(dens4) <= v["wilson95"][1] for k, v in e12.items()}
verdicts = {"E18a_class_number_identity_held_out": "PASS" if any_fit and test_ok else "FAIL",
            "E18b_1024_landscape_depends_only_on_dials_mod_2": "PASS" if flat else "FAIL"}
save("E18_class_histograms", __file__, dict(params=dict(bound=X, split=SPLIT), verdicts=verdicts,
     p3mod4_delta_zero=zero_ok, primes_1mod4=len(rows), fits=fits,
     planes_1024=dict(all_p_3_mod_4=flat, hits_minus_third=[str(hh - Fraction(p - 1, 3)) for hh, p in zip(h, P)],
                      exact_density_4_planes=float(dens4), exact_density_4_planes_minus_1_over_81=float(dens4 - Fraction(1, 81)),
                      e12_intervals_contain_exact=inside,
                      exact_joint_count_all_dials_12_planes_digits=len(str(2 * math.prod(Fraction(hh, 2) for hh in h)))),
     rows=rows[:400]), t0)
