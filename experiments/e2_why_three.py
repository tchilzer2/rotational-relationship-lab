"""E2 - Why 3? Which Hit moduli give the half-turn symmetry, and how far Theorem 2 (no single-state roster) reaches.

Usage: python experiments/e2_why_three.py [TRIALS=20000]
"""
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, class_bits, hit_indicator, joint, order, primes_upto, v2  # noqa
from lab.record import save  # noqa

t0 = time.time()
TRIALS = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
PR = [p for p in primes_upto(400) if p > 3]

# ---------------------------------------------------------------- E2a: half-turn invariance by Hit modulus
inv = {}
for h in range(2, 13):
    n = ok = 0
    for p in PR:
        if p % h == 0 or p <= h:
            continue
        for b in range(2, 21):
            if b % p == 0:
                continue
            m = order(b, p)
            if m % 2:
                continue
            H = hit_indicator(p, b, h)
            n += 1
            ok += bool(np.array_equal(H, np.roll(H, m // 2)))
    inv[h] = dict(planes_tested=n, invariant=ok, share=ok / n if n else None)
e2a = all(v["share"] == 1.0 for h, v in inv.items() if h == 3) and all(v["share"] < 1.0 for h, v in inv.items() if h != 3)

# ---------------------------------------------------------------- E2b: Theorem 2 for any base / even order / dials / directions
rng = random.Random(7)
even_planes = [(p, b) for p in PR if p > 5 for b in range(2, 21) if b % p and order(b, p) % 2 == 0]
bad, tested, nonempty, flip_rule_ok, nonFR = [], 0, 0, True, 0
while tested < TRIALS:
    k = rng.randint(1, 4)
    chosen = rng.sample(even_planes, k)
    planes = [Plane(p, b, rng.choice([1, -1]), rng.randrange(order(b, p))) for p, b in chosen]
    T = math.lcm(*[pl.m for pl in planes])
    if T > 3_000_000:
        continue
    tested += 1
    nonFR += any(pl.m != pl.p - 1 for pl in planes)
    J, _ = joint(planes)
    if not J:
        continue
    nonempty += 1
    Js = set(J)
    if len(J) % 2 or any((t + T // 2) % T not in Js for t in J):
        bad.append([(pl.p, pl.b, pl.direction, pl.dial) for pl in planes])
        continue
    vT = v2(T)
    t = J[0]
    for pl in planes:  # class bit flips exactly on planes with v2(m) == v2(T)
        cb = class_bits(pl.p, pl.b, 3, pl.direction, pl.dial)
        flipped = cb[t % pl.m] != cb[(t + T // 2) % pl.m]
        flip_rule_ok &= bool(flipped == (v2(pl.m) == vT))

# ---------------------------------------------------------------- E2c: all-odd orders allow a single state
odd_planes = [(p, b) for p in PR if p > 5 for b in range(2, 21) if b % p and order(b, p) % 2 == 1 and order(b, p) > 1]
singles_odd = []
for p, b in odd_planes:
    if hit_indicator(p, b).sum() == 1:
        singles_odd.append((p, b, order(b, p)))
rng2 = random.Random(11)
multi_odd = []
for _ in range(20000):
    ch = rng2.sample(odd_planes, rng2.randint(2, 3))
    planes = [Plane(p, b, 1, rng2.randrange(order(b, p))) for p, b in ch]
    if math.lcm(*[pl.m for pl in planes]) > 2_000_000:
        continue
    if len(joint(planes)[0]) == 1:
        multi_odd.append([(pl.p, pl.b, pl.dial) for pl in planes])
        if len(multi_odd) >= 10:
            break

# ---------------------------------------------------------------- E2d: h != 3 with even orders, single states?
single_other_h = {}
for h in (2, 4, 5, 6, 7, 9):
    found = []
    for p in PR:
        if p <= 5 or p % h == 0:
            continue
        m = order(10, p)
        if m % 2:
            continue
        if hit_indicator(p, 10, h).sum() == 1:
            found.append(("single plane", p, 10))
        if len(found) >= 3:
            break
    if not found:  # pairs at random dials, base 10, even orders
        rr = random.Random(h)
        pool = [p for p in PR if p > 5 and p % h and order(10, p) % 2 == 0]
        for _ in range(20000):
            a, c = rr.sample(pool, 2)
            planes = [Plane(a), Plane(c, dial=rr.randrange(order(10, c)))]
            J, T = joint(planes, h)
            if len(J) == 1:
                found.append(("pair", a, c, planes[1].dial, J[0], T))
                break
    single_other_h[h] = found

verdicts = {
    "E2a_only_h3_half_turn_invariant": "PASS" if e2a else "FAIL",
    "E2b_theorem2_any_base_even_order_dials_directions": "PASS" if not bad else "FAIL",
    "E2b_class_flip_exactly_on_max_v2_planes": "PASS" if flip_rule_ok else "FAIL",
    "E2c_single_state_exists_all_odd_orders": "PASS" if (singles_odd or multi_odd) else "FAIL",
    "E2d_single_state_exists_for_other_h": {h: ("FOUND" if v else "NONE FOUND") for h, v in single_other_h.items()},
}
save("E2_why_three", __file__, dict(params=dict(trials=TRIALS, prime_bound=400, bases="2..20"), verdicts=verdicts,
                                    invariance_by_h=inv, theorem2=dict(rosters_tested=tested, nonempty=nonempty,
                                    rosters_with_non_full_reptend_plane=nonFR, counterexamples=bad[:20]),
                                    single_state_odd_single_planes=singles_odd[:30],
                                    single_state_odd_rosters=multi_odd, single_state_other_h=single_other_h), t0)
for h, v in inv.items():
    print(h, v)
print("theorem2 tested", tested, "nonempty", nonempty, "bad", len(bad), "nonFR", nonFR)
print("odd singles", singles_odd[:8], "multi", multi_odd[:3])
print(single_other_h)
