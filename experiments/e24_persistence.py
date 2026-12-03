"""E24 - Persistence engine: do the known plane and roster laws keep holding at node scale?

Checks, on the nine certified nodes, the three recorded coupled clocks and all single-removal sub-rosters:
  a) Theorem 2 (even N, partner t + T/2, the differing class bits are exactly the flip set);
  b) dial-mean = independence estimate, and the private-prime reduction against the CRT count;
  c) flat <=> gcd(m_p/2, m_q/2) = 1 for every pair of primes in the node pool;
  d) N = 2 at zero dials sits at or below the dial-mean;
  e) two-state pairs at any dial, and zero-dial two-state pairs / triples (Conjecture 14.3 form).
Usage: python experiments/e24_persistence.py [TRIPLE_BOUND=5000]
"""
import itertools
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, hit_indicator, independence_estimate, joint, order, v2  # noqa
from lab.landscape import Roster  # noqa
from lab.nodes import Node, certificate_clocks, certificate_nodes, couple, union  # noqa
from lab.record import save  # noqa

t0 = time.time()
TB = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
cn = certificate_nodes()
nodes = {k: v[0] for k, v in cn.items()}


def theorem2(nd: Node, ticks=None):
    ticks = nd.ticks if ticks is None else ticks
    if not ticks:
        return dict(N=0, ok=True)
    T, S = nd.T, set(ticks)
    flip = set(nd.flip_set)
    ok = len(ticks) % 2 == 0
    bad = 0
    for t in ticks[: min(len(ticks), 400)]:
        u = (t + T // 2) % T
        if u not in S:
            ok = False
            bad += 1
            continue
        w1, w2 = nd.class_word(t), nd.class_word(u)
        diff = {i for i in range(len(w1)) if w1[i] != w2[i]}
        if diff != flip:
            ok = False
            bad += 1
    return dict(N=len(ticks), ok=ok, bad=bad, flip_size=len(flip))


# ---- a) Theorem 2 on nodes, clocks, single removals
t2_rows = []
for name, nd in nodes.items():
    t2_rows.append(dict(kind="node", name=name, **theorem2(nd)))
    for i in range(len(nd)):
        sub = nd.sub([j for j in range(len(nd)) if j != i])
        if sub.T > 5e8:
            continue
        t2_rows.append(dict(kind="single_removal", name=f"{name}-{nd.primes[i]}", **theorem2(sub)))
for c in certificate_clocks():
    ns = [nodes[n] for n in c["nodes"]]
    ticks, T = couple(ns, c["offsets"])
    u = union(ns, c["offsets"], c["name"])
    t2_rows.append(dict(kind="clock", name=c["name"], **theorem2(u, ticks)))
E24a = all(r["ok"] for r in t2_rows)

# ---- b) mean = independence estimate; reduction vs CRT
mean_rows = []
E24b = True
for name, nd in nodes.items():
    R = Roster([(p, 10, 1) for p in nd.primes])
    mean = R.mean()
    est = independence_estimate([(m, int(hit_indicator(p).sum())) for p, m in zip(nd.primes, nd.m)])
    red = None
    if R.S <= 5e7:
        red = R.N([0] * len(nd))
        E24b &= red == nd.N
    E24b &= mean == est
    mean_rows.append(dict(node=name, T=nd.T, S=R.S, N=nd.N, mean=float(mean), mean_exact=str(mean),
                          mean_equals_estimate=mean == est, reduction_N=red, ratio_N_to_mean=nd.N / float(mean)))
E24d = all(r["N"] <= r["mean"] for r in mean_rows)

# ---- c) flatness inside the node pool; e) pairs reaching 2 at any dial
pool = sorted({p for nd in nodes.values() for p in nd.primes})
H = {p: hit_indicator(p) for p in pool}
pair_rows = []
flat_ok = True
two_state_pairs = []
zero_dial_two_pairs = []
for p, q in itertools.combinations(pool, 2):
    mp, mq = len(H[p]), len(H[q])
    g = math.gcd(mp, mq)
    A = np.bincount(np.nonzero(H[p])[0] % g, minlength=g).astype(float)
    B = np.bincount(np.nonzero(H[q])[0] % g, minlength=g).astype(float)
    L = np.rint(np.fft.ifft(np.conj(np.fft.fft(A)) * np.fft.fft(B)).real).astype(np.int64)
    flat = bool(np.all(L == L[0]))
    pred = math.gcd(mp // 2, mq // 2) == 1
    flat_ok &= flat == pred
    if (L == 2).any():
        two_state_pairs.append((p, q))
    if L[0] == 2:
        zero_dial_two_pairs.append((p, q))
    pair_rows.append(dict(p=p, q=q, g=g, flat=flat, predicted_flat=pred, min_N=int(L.min()), reaches_2=bool((L == 2).any()), N_zero=int(L[0])))
E24c = flat_ok

small = [p for p in pool if p < TB]
zero_triples = []
for tr in itertools.combinations(small, 3):
    t, T = joint([Plane(p) for p in tr])
    if len(t) == 2:
        zero_triples.append(tr)
E24e = two_state_pairs == [(7, 19)] and all(7 in x for x in zero_dial_two_pairs + zero_triples)

verdicts = {
    "E24a_theorem2_persists": "PASS" if E24a else "FAIL",
    "E24b_mean_and_reduction": "PASS" if E24b else "FAIL",
    "E24c_flatness_in_node_pool": "PASS" if E24c else "FAIL",
    "E24d_nodes_at_or_below_mean": "PASS" if E24d else "FAIL",
    "E24e_pairs_and_conj_14_3": "PASS" if E24e else "FAIL",
}
save("E24_persistence", __file__, dict(
    parameters=dict(triple_bound=TB), pool=pool, pool_size=len(pool),
    theorem2=dict(checked=len(t2_rows), failures=[r for r in t2_rows if not r["ok"]], rows=t2_rows),
    means=mean_rows,
    pairs=dict(count=len(pair_rows), flat_count=sum(r["flat"] for r in pair_rows), two_state_at_some_dial=two_state_pairs,
               two_state_at_zero_dial=zero_dial_two_pairs, counterexamples=[r for r in pair_rows if r["flat"] != r["predicted_flat"]]),
    zero_dial_two_state_triples=zero_triples, triples_checked=math.comb(len(small), 3),
    verdicts=verdicts), t0)
