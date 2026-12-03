"""E28 - Staggers and nodes within nodes.  E29 - Node discovery ledger.

The 33 planes of the recorded core clock (7core, 17core, 23core at offsets 0, 52040, 1835) are added one "hand" at a
time: in rotation (A1, B1, C1, A2, ...), in block order (all of A, then B, then C) and in random orders. Then the clock
is searched for inner nodes: two-state sub-rosters that mix planes from different nodes. The nesting law is checked on
every inner/outer pair found.
Usage: python experiments/e28_e29_staggers.py [RANDOM_ORDERS=100] [GREEDY_ORDERS=200] [EXH_MAX=5] [EXH_P=2000]
"""
import itertools
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, merge, plane_phases, v2  # noqa
from lab.discovery import Ledger  # noqa
from lab.nodes import Node, certificate_clocks, certificate_nodes  # noqa
from lab.record import RESULTS, save  # noqa

t0 = time.time()
RO = int(sys.argv[1]) if len(sys.argv) > 1 else 100
GO = int(sys.argv[2]) if len(sys.argv) > 2 else 200
EXH_MAX = int(sys.argv[3]) if len(sys.argv) > 3 else 5
EXH_P = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
CAP = 2_000_000
rng = random.Random(28)

cn = certificate_nodes()
clock = certificate_clocks()[0]
nodes = [cn[n][0] for n in clock["nodes"]]
planes, owner = [], []  # the 33 planes with the clock's dials
for j, (nd, o) in enumerate(zip(nodes, clock["offsets"])):
    for p in nd.primes:
        planes.append(Plane(p, 10, 1, o))
        owner.append(j)
n_pl = len(planes)
PH = [np.nonzero(np.isin(np.arange(pl.m), plane_phases(pl)))[0] for pl in planes]
PH = [plane_phases(pl) for pl in planes]
M = [pl.m for pl in planes]


def merge_states(states, period, ph, n):
    g = math.gcd(period, n)
    buckets = {}
    for x in ph:
        buckets.setdefault(int(x) % g, []).append(int(x))
    new = [merge(a, period, x, n) for a in states for x in buckets.get(a % g, [])]
    return new, math.lcm(period, n)


def ticks_of(idx, cap=CAP):
    """Exact admissible ticks of the sub-roster idx (planes merged node by node); None if a step exceeds cap."""
    order = sorted(idx, key=lambda i: (owner[i], i))
    states, period = [0], 1
    for i in order:
        states, period = merge_states(states, period, PH[i], M[i])
        if len(states) > cap:
            return None, period
        if not states:
            return [], period
    return sorted(states), period


def flip_set(idx, T):
    e = v2(T)
    return [i for i in idx if v2(M[i]) == e]


def class_word(idx, t):
    return "".join("1" if (planes[i].p + planes[i].remainder(t)) % 6 == 0 else "0" for i in idx)


def theorem2_ok(idx, ticks, T):
    if not ticks:
        return True
    S = set(ticks)
    fl = set(flip_set(idx, T))
    if len(ticks) % 2:
        return False
    for t in ticks[:200]:
        u = (t + T // 2) % T
        if u not in S:
            return False
        w1, w2 = class_word(idx, t), class_word(idx, u)
        if {idx[i] for i in range(len(idx)) if w1[i] != w2[i]} != fl:
            return False
    return True


# ---------------------------------------------------------------- E28a: staggers
def stagger(order, name):
    rows, states, period, ok_t2, alive = [], [0], 1, True, True
    for h, i in enumerate(order, 1):
        if alive:
            states, period = merge_states(states, period, PH[i], M[i])
            if len(states) > CAP:
                alive = False
        idx = sorted(order[:h])
        if alive:
            N = len(states)
            t2 = theorem2_ok(idx, sorted(states), period) if 0 < N <= 20000 else None
            if t2 is False:
                ok_t2 = False
        else:
            tk, period = ticks_of(idx)
            N = None if tk is None else len(tk)
            t2 = theorem2_ok(idx, tk, period) if tk and len(tk) <= 20000 else None
            if t2 is False:
                ok_t2 = False
        rows.append(dict(hand=h, plane=planes[i].p, node=owner[i], N=N, T=period,
                         two_state=N == 2, theorem2=t2))
    final = rows[-1]
    first_two = next((r["hand"] for r in rows if r["N"] == 2), None)
    return dict(name=name, order=[(planes[i].p, owner[i]) for i in order], rows=rows, theorem2_ok=ok_t2,
                final_N=final["N"], first_two_state_hand=first_two, last_hand_not_two=max([r["hand"] for r in rows if r["N"] != 2], default=0))


rot = [j * 11 + k for k in range(11) for j in range(3)]
blk = list(range(n_pl))
stag = [stagger(rot, "rotation"), stagger(blk, "block")]
for r in range(RO):
    o = list(range(n_pl))
    rng.shuffle(o)
    stag.append(stagger(o, f"random_{r}"))
final_ticks, _ = ticks_of(list(range(n_pl)))
E28a = all(s["theorem2_ok"] and s["final_N"] == 2 for s in stag) and final_ticks == clock["ticks"]

# ---------------------------------------------------------------- E28b: inner nodes
two_state = {}  # frozenset(idx) -> (ticks, T)
def record_if_two(idx):
    tk, T = ticks_of(list(idx))
    if tk is not None and len(tk) == 2:
        two_state[frozenset(idx)] = (tk, T)
    return tk, T

# exhaustive over small planes
small = [i for i in range(n_pl) if planes[i].p < EXH_P]
exh_counts = {}
exh_rows = []  # for the ledger: (idx, N)
for k in range(2, EXH_MAX + 1):
    c2 = 0
    for idx in itertools.combinations(small, k):
        tk, T = ticks_of(list(idx), cap=200000)
        if tk is None:
            continue
        exh_rows.append((idx, len(tk), T))
        if len(tk) == 2:
            two_state[frozenset(idx)] = (tk, T)
            c2 += 1
    exh_counts[k] = c2

# greedy removal from the full clock
greedy = []
full = list(range(n_pl))
for r in range(GO):
    cur = list(full)
    o = list(full)
    rng.shuffle(o)
    for i in o:
        trial = [x for x in cur if x != i]
        tk, T = ticks_of(trial)
        if tk is not None and len(tk) == 2:
            cur = trial
    tk, T = ticks_of(cur)
    two_state[frozenset(cur)] = (tk, T)
    greedy.append(tuple(sorted(cur)))
greedy_unique = sorted(set(greedy), key=len)

def describe(idx):
    idx = sorted(idx)
    tk, T = two_state[frozenset(idx)]
    comp = [sum(1 for i in idx if owner[i] == j) for j in range(3)]
    return dict(planes=[(planes[i].p, clock["nodes"][owner[i]]) for i in idx], size=len(idx), per_node=comp,
                nodes_used=sum(1 for c in comp if c), T=T, ticks=tk, v2T=v2(T))

mixed = [s for s in two_state if len({owner[i] for i in s}) >= 2 and len(s) < 11]
E28b = len(mixed) > 0

# ---------------------------------------------------------------- E28c: nesting law on every inner/outer pair
sets = sorted(two_state, key=len)
nest_rows, E28c = [], True
pairs_checked = 0
for a, b in itertools.combinations(sets, 2):
    if len(a) < len(b) and a < b:
        (ti, Ti), (to, To) = two_state[a], two_state[b]
        if To % Ti:
            continue
        red = {t % Ti for t in to}
        both = red == set(ti)
        pred_both = v2(To) == v2(Ti)
        pairs_checked += 1
        ok = (both == pred_both) and red <= set(ti)
        E28c &= ok
        if len(nest_rows) < 400:
            nest_rows.append(dict(inner=len(a), outer=len(b), v2_inner=v2(Ti), v2_outer=v2(To), lands_on_both=both, ok=ok))
# longest nesting chain among the two-state rosters found
depth = {}
for s in sets:
    depth[s] = 1 + max([depth[t] for t in depth if t < s], default=0)
longest = max(depth.values())

# ---------------------------------------------------------------- E29: discovery ledger on the exhaustive rosters
led = Ledger(RESULTS / "E29_ledger.jsonl")
pairN = {}
for i, j in itertools.combinations(small, 2):
    tk, T = ticks_of([i, j], cap=200000)
    pairN[(i, j)] = None if tk is None else len(tk)
tripN = {}
for idx, N, T in exh_rows:
    if len(idx) == 3:
        tripN[idx] = N
data = [(idx, N, T) for idx, N, T in exh_rows if len(idx) >= 3]
rng.shuffle(data)
half = len(data) // 2
train, test = data[:half], data[half:]


def evaluate(name, statement, pred, rows_tr, rows_te):
    tr = [pred(*r) for r in rows_tr]
    te = [pred(*r) for r in rows_te]
    tr = [x for x in tr if x is not None]
    te = [x for x in te if x is not None]
    if not tr:
        status = "inconclusive"
    elif all(tr) and te and all(te):
        status = "positive"
    elif all(tr):
        status = "inconclusive"
    else:
        status = "negative"
    return led.add(id=name, statement=statement, status=status, train_true=sum(tr), train=len(tr),
                   held_out_true=sum(te), held_out=len(te))


def pair_obstruction(idx, N, T):
    pz = any(pairN.get(tuple(sorted(c))) == 0 for c in itertools.combinations(idx, 2))
    return (N == 0) == pz


def triple_obstruction(idx, N, T):
    if len(idx) < 4:
        return None
    tz = any(tripN.get(tuple(sorted(c))) == 0 for c in itertools.combinations(idx, 3))
    pz = any(pairN.get(tuple(sorted(c))) == 0 for c in itertools.combinations(idx, 2))
    return (N == 0) == (tz or pz)


def even_N(idx, N, T):
    return N % 2 == 0


def flip_odd_two(idx, N, T):
    if N != 2:
        return None
    return len(flip_set(list(idx), T)) % 2 == 1


def two_state_has_shared_node(idx, N, T):
    if N != 2:
        return None
    own = [owner[i] for i in idx]
    return len(set(own)) < len(own)


H = [
    ("H1", "N is even (Theorem 2)", even_N),
    ("H2", "N = 0 exactly when some pair of the roster has no joint Hit", pair_obstruction),
    ("H3", "N = 0 exactly when some pair or triple of the roster has no joint Hit", triple_obstruction),
    ("H4", "a two-state roster has an odd number of planes in its flip set", flip_odd_two),
    ("H5", "a two-state roster contains two planes from the same node", two_state_has_shared_node),
]
ledger_out = [evaluate(n, s, f, train, test) for n, s, f in H]
led.write()

verdicts = {
    "E28a_staggers_theorem2_and_final": "PASS" if E28a else "FAIL",
    "E28b_inner_nodes_exist": "PASS" if E28b else "FAIL",
    "E28c_nesting_law": "PASS" if E28c else "FAIL",
}
firsts = [s["first_two_state_hand"] for s in stag[2:]]
save("E28_E29_staggers", __file__, dict(
    parameters=dict(random_orders=RO, greedy_orders=GO, exhaustive_max=EXH_MAX, exhaustive_p_bound=EXH_P, cap=CAP),
    clock=dict(nodes=clock["nodes"], offsets=clock["offsets"], planes=n_pl, ticks=final_ticks),
    staggers=dict(rotation=stag[0], block=stag[1],
                  random_summary=dict(first_two_state_hand=firsts, last_non_two_hand=[s["last_hand_not_two"] for s in stag[2:]],
                                      all_theorem2_ok=all(s["theorem2_ok"] for s in stag[2:]))),
    inner_nodes=dict(exhaustive_two_state_counts=exh_counts, exhaustive_small_planes=[(planes[i].p, owner[i]) for i in small],
                     mixed_count=len(mixed), smallest_mixed=[describe(s) for s in sorted(mixed, key=len)[:25]],
                     greedy_minimal=[describe(s) for s in greedy_unique[:25]],
                     greedy_sizes=sorted(len(s) for s in greedy_unique)),
    nesting=dict(pairs_checked=pairs_checked, longest_chain=longest, sample=nest_rows,
                 lands_on_both=sum(r["lands_on_both"] for r in nest_rows), collapses=sum(not r["lands_on_both"] for r in nest_rows)),
    ledger=ledger_out, verdicts=verdicts), t0)
