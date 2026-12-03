"""E28 supplement - inner nodes of the core clock that do not use plane 7 (which is two-state on its own).

Exhaustive over sub-rosters of 2..K_MAX planes with p < P_BOUND (plane 7 excluded), at the core clock's dials.
Usage: python experiments/e28b_inner_without_7.py [K_MAX=5] [P_BOUND=2000]
"""
import itertools
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, merge, plane_phases  # noqa
from lab.nodes import certificate_clocks, certificate_nodes  # noqa
from lab.record import save  # noqa

t0 = time.time()
K_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 5
PB = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
cn = certificate_nodes()
clock = certificate_clocks()[0]
planes, owner = [], []
for j, (name, o) in enumerate(zip(clock["nodes"], clock["offsets"])):
    for p in cn[name][0].primes:
        planes.append(Plane(p, 10, 1, o))
        owner.append(j)
PH = [plane_phases(pl) for pl in planes]
M = [pl.m for pl in planes]


def ticks_of(idx, cap=200000):
    states, period = [0], 1
    for i in sorted(idx, key=lambda i: (owner[i], i)):
        g = math.gcd(period, M[i])
        buckets = {}
        for x in PH[i]:
            buckets.setdefault(int(x) % g, []).append(int(x))
        states = [merge(a, period, x, M[i]) for a in states for x in buckets.get(a % g, [])]
        period = math.lcm(period, M[i])
        if len(states) > cap:
            return None, period
        if not states:
            return [], period
    return sorted(states), period


small = [i for i in range(len(planes)) if planes[i].p < PB and planes[i].p != 7]
by_size = {}
for k in range(2, K_MAX + 1):
    found = []
    for idx in itertools.combinations(small, k):
        tk, T = ticks_of(list(idx))
        if tk is not None and len(tk) == 2:
            found.append(dict(planes=[(planes[i].p, clock["nodes"][owner[i]]) for i in idx],
                              nodes_used=len({owner[i] for i in idx}), T=T, ticks=tk))
    by_size[k] = dict(count=len(found), mixed=sum(f["nodes_used"] >= 2 for f in found), rosters=found)
    print(k, by_size[k]["count"], by_size[k]["mixed"], flush=True)

smallest = min((k for k in by_size if by_size[k]["count"]), default=None)
save("E28b_inner_without_7", __file__, dict(
    parameters=dict(k_max=K_MAX, p_bound=PB), candidate_planes=[(planes[i].p, clock["nodes"][owner[i]]) for i in small],
    by_size=by_size, smallest_size=smallest,
    verdicts={"exploratory": "no prediction (supplement to E28b)"}), t0)
