"""E13 (Phase 3) - Private-prime reduction: exact check against brute force / CRT, and speed on the 11-plane cores.
Usage: python experiments/e13_reduction.py [ROSTERS=2000]
"""
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, is_prime_small, joint, joint_count_bruteforce, order  # noqa
from lab.landscape import Roster  # noqa
from lab.record import RESULTS, save  # noqa

t0 = time.time()
R = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
rng = random.Random(20261203)
PR = [p for p in range(5, 260) if is_prime_small(p)]
ok, used_brute, used_crt, max_S, kinds = True, 0, 0, 1, {"mixed_base": 0, "reverse": 0, "non_full_reptend": 0}
bad = []
done = 0
while done < R:
    k = rng.randint(1, 5)
    ps = rng.sample(PR, k)
    planes = []
    for p in ps:
        b = rng.randrange(2, 30)
        if b % p == 0:
            b += 1
        d = rng.choice([1, -1])
        planes.append((p, b, d))
    ms = [order(b, p) for p, b, d in planes]
    T = math.lcm(*ms)
    dials = [rng.randrange(m) for m in ms]
    ro = Roster(planes)
    n_red = ro.N(dials)
    pl = [Plane(p, b, d, o) for (p, b, d), o in zip(planes, dials)]
    if T <= 3_000_000:
        n_ref = joint_count_bruteforce(pl); used_brute += 1
    else:
        n_ref = len(joint(pl)[0]); used_crt += 1
    if n_red != n_ref:
        ok = False; bad.append(dict(planes=planes, dials=dials, reduced=n_red, reference=n_ref))
    max_S = max(max_S, ro.S)
    kinds["mixed_base"] += len({b for _, b, _ in planes}) > 1
    kinds["reverse"] += any(d == -1 for _, _, d in planes)
    kinds["non_full_reptend"] += any(m != p - 1 for (p, _, _), m in zip(planes, ms))
    done += 1

# speed on the cores (published in E1)
cores = json.loads((RESULTS / "E1_dial_landscape.json").read_text())["cores"]
speed = {}
for name, c in cores.items():
    ro = Roster([(p, 10, 1) for p in c["primes"]])
    D = [[rng.randrange(m) for m in ro.m] for _ in range(5)]
    a = time.perf_counter(); red = [ro.N(d) for d in D]; tr = (time.perf_counter() - a) / 5
    a = time.perf_counter(); crt = [len(joint([Plane(p, 10, 1, o) for p, o in zip(c["primes"], d)])[0]) for d in D]; tc = (time.perf_counter() - a) / 5
    speed[name] = dict(S=ro.S, s=ro.s, T_digits=len(str(ro.T)), agree=red == crt, reduced_seconds=tr, crt_seconds=tc,
                       speedup=tc / tr, zero_dial_N=ro.N([0] * len(ro.m)))
    print(name, speed[name], flush=True)
    ok &= red == crt

verdicts = {"E13a_reduction_exact": "PASS" if ok else "FAIL",
            "E13b_speedup_at_least_100x": "PASS" if all(v["speedup"] >= 100 for v in speed.values()) else "FAIL"}
save("E13_reduction", __file__, dict(params=dict(rosters=R, seed=20261203), verdicts=verdicts, checked=done,
     brute_force=used_brute, crt=used_crt, max_S=max_S, roster_kinds=kinds, mismatches=bad[:20], cores=speed), t0)
