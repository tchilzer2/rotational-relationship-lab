"""E26 - Noise through nodes (the recovered direction: noise through in-step planes pulls out deep properties of
the primes).

a) node-to-node digit-noise probe = weighted sum of plane-pair probes (exact, every lag or a large sample of lags);
b) plane pairs with different v2 contribute zero;
c) a node's even/odd partial-Hit imbalance = sum over its p = 1 (mod 4) planes of (T/m) * (-(3/p)) h(-3p);
d) exact distribution of K (planes Hitting per tick) against independent planes (exploratory).
Usage: python experiments/e26_node_noise.py [MAX_T=40000000] [LAG_SAMPLE=200]
"""
import itertools
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import digits, hit_indicator, v2  # noqa
from lab.nodes import certificate_nodes  # noqa
from lab.record import save  # noqa

t0 = time.time()
MAX_T = int(sys.argv[1]) if len(sys.argv) > 1 else 40_000_000
LS = int(sys.argv[2]) if len(sys.argv) > 2 else 200
rng = random.Random(26)
nodes = {k: v[0] for k, v in certificate_nodes().items()}


def dsig(p):
    return 2 * digits(p).astype(np.int64) - 9


def node_signal(nd, f):
    X = np.zeros(nd.T, np.int64)
    for p, m in zip(nd.primes, nd.m):
        X += np.tile(f(p), nd.T // m)
    return X


def fold(x, g):
    return x.reshape(-1, g).sum(0)


def dot_lag(A, B, k):
    """sum_c A_c B_{c+k} exactly (Python ints when int64 could overflow)."""
    Bk = np.roll(B, -k)
    if np.abs(A).max() * np.abs(B).max() * len(A) < 9e18:
        return int(np.dot(A, Bk))
    return sum(int(a) * int(b) for a, b in zip(A, Bk))


# ---------------------------------------------------------------- a, b: decomposition and silence of pair terms
probe_nodes = ["7core_7", "17core_7", "23shared_7", "7core", "17core", "23core"]
DS = {p: dsig(p) for nm in probe_nodes for p in nodes[nm].primes}
sig = {nm: node_signal(nodes[nm], lambda p: DS[p]) for nm in probe_nodes}
pair_cache = {}


def plane_pair(p, q):
    if (p, q) not in pair_cache:
        mp, mq = len(DS[p]), len(DS[q])
        g = math.gcd(mp, mq)
        pair_cache[(p, q)] = (fold(DS[p], g), fold(DS[q], g), g)
    return pair_cache[(p, q)]


E26a, E26b = True, True
dec_rows = []
for A, B in itertools.combinations_with_replacement(probe_nodes, 2):
    na, nb = nodes[A], nodes[B]
    g = math.gcd(na.T, nb.T)
    L = math.lcm(na.T, nb.T)
    FA, FB = fold(sig[A], g), fold(sig[B], g)
    lags = list(range(g)) if g <= 6048 else sorted({0, g // 2, *[rng.randrange(g) for _ in range(LS)]})
    mism, nonzero_lags, contrib_equal, contrib_unequal_nonzero = 0, 0, 0, 0
    for k in lags:
        c_node = dot_lag(FA, FB, k)
        total = 0
        for p, mp in zip(na.primes, na.m):
            for q, mq in zip(nb.primes, nb.m):
                fa, fb, gij = plane_pair(p, q)
                cij = dot_lag(fa, fb, k % gij)
                if cij and v2(mp) != v2(mq):
                    contrib_unequal_nonzero += 1
                total += (L // math.lcm(mp, mq)) * cij
        mism += c_node != total
        nonzero_lags += c_node != 0
    E26a &= mism == 0
    E26b &= contrib_unequal_nonzero == 0
    dec_rows.append(dict(A=A, B=B, g=g, lags_checked=len(lags), mismatches=mism, nonzero_lags=nonzero_lags,
                         unequal_v2_nonzero_terms=contrib_unequal_nonzero, C0=dot_lag(FA, FB, 0)))


# ---------------------------------------------------------------- c: class-number readout
def legendre_table(p):
    t = -np.ones(p, np.int64)
    t[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1
    t[0] = 0
    return t


def h_minus_3p(p):
    """h(-3p) for p = 1 (mod 4) (fundamental discriminant -3p): -(1/3p) sum_{a<3p} chi(a) a."""
    D = 3 * p
    a = np.arange(1, D, dtype=np.int64)
    L = legendre_table(p)
    chi = np.where(a % 3 == 0, 0, np.where(a % 3 == 1, 1, -1)) * L[a % p]
    s = int((chi * a).sum())
    assert s % D == 0
    return -s // D


pool = sorted({p for nd in nodes.values() for p in nd.primes})
E18_rows, E18_ok = [], True
hval, delta = {}, {}
for p in pool:
    pos = np.nonzero(hit_indicator(p))[0]
    delta[p] = int((pos % 2 == 0).sum() - (pos % 2 == 1).sum())
    if p % 4 == 3:
        ok = delta[p] == 0
        E18_rows.append(dict(p=p, delta=delta[p], predicted=0, ok=ok))
    else:
        hval[p] = h_minus_3p(p)
        leg3 = 1 if pow(3, (p - 1) // 2, p) == 1 else -1
        ok = delta[p] == -leg3 * hval[p]
        E18_rows.append(dict(p=p, delta=delta[p], h_minus_3p=hval[p], legendre_3_p=leg3, predicted=-leg3 * hval[p], ok=ok))
    E18_ok &= ok

read_rows, read_ok = [], True
K_rows = []
for nm, nd in nodes.items():
    if nd.T > MAX_T:
        read_rows.append(dict(node=nm, T=nd.T, skipped="T above MAX_T"))
        continue
    K = np.zeros(nd.T, np.int8)
    for p, m in zip(nd.primes, nd.m):
        K += np.tile(hit_indicator(p).astype(np.int8), nd.T // m)
    imb = int(K[0::2].sum(dtype=np.int64) - K[1::2].sum(dtype=np.int64))
    terms = []
    pred = 0
    for p, m in zip(nd.primes, nd.m):
        if p % 4 == 1:
            leg3 = 1 if pow(3, (p - 1) // 2, p) == 1 else -1
            term = (nd.T // m) * (-leg3) * hval[p]
            terms.append(dict(p=p, weight=nd.T // m, h_minus_3p=hval[p], legendre_3_p=leg3, term=term))
            pred += term
    read_ok &= imb == pred
    read_rows.append(dict(node=nm, T=nd.T, imbalance=imb, predicted=pred, terms=terms))
    # d: exact K distribution vs independent planes (Poisson-binomial with q_i = h_i / m_i)
    hist = np.bincount(K, minlength=len(nd) + 1).astype(np.int64)
    qs = [hit_indicator(p).mean() for p in nd.primes]
    dist = np.array([1.0])
    for q in qs:
        dist = np.convolve(dist, [1 - q, q])
    expected = nd.T * dist
    K_rows.append(dict(node=nm, T=nd.T, planes=len(nd), observed=hist.tolist(), expected=expected.tolist(),
                       ratio=[(int(o) / e if e > 0 else None) for o, e in zip(hist, expected)]))

verdicts = {
    "E26a_decomposition": "PASS" if E26a else "FAIL",
    "E26b_unequal_v2_terms_zero": "PASS" if E26b else "FAIL",
    "E26c_class_number_readout": "PASS" if (read_ok and E18_ok) else "FAIL",
}
save("E26_node_noise", __file__, dict(
    parameters=dict(max_T=MAX_T, lag_sample=LS), decomposition=dec_rows, e18_on_node_pool=E18_rows,
    e18_on_node_pool_all_ok=E18_ok, class_number_readout=read_rows, readout_all_ok=read_ok, K_distribution=K_rows,
    verdicts=verdicts), t0)
