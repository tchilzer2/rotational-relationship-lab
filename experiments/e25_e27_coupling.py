"""E25 - Nodes as planes (superplanes) and the coupling law.
E27 - Coupled nodes: nodes of nodes, and nodes of nodes of nodes.

A two-state node is read as one clock (a superplane) of period T with "Hits" at its two admissible ticks. The coupling
law (derived in PREDICTIONS_PHASE4.md before the run): two two-state nodes coupled at any relative offset k (mod g)
give 0 or 2 states, and exactly two k give 2 (k = b - a and b - a + g/2).
Usage: python experiments/e25_e27_coupling.py
"""
import itertools
import math
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import joint, v2  # noqa
from lab.nodes import (certificate_clocks, certificate_nodes, couple, couple_sets, sparse_probe,  # noqa
                       superpair_landscape, union)
from lab.record import save  # noqa

t0 = time.time()
rng = random.Random(4)
cn = certificate_nodes()
nodes = {k: v[0] for k, v in cn.items()}
names = list(nodes)

# ---------------------------------------------------------------- E25a, E25c: coupling law on all ordered pairs
law_rows, E25a, E25c = [], True, True
for A, B in itertools.product(names, repeat=2):
    na, nb = nodes[A], nodes[B]
    land, g = superpair_landscape(na.ticks, na.T, nb.ticks, nb.T)
    a, b = na.ticks[0], nb.ticks[0]
    predicted = {(b - a) % g, (b - a + g // 2) % g}
    ok = set(land) == predicted and all(v == 2 for v in land.values())
    # actual coupling at the two working offsets and at 3 random others (exact CRT on the nodes)
    for k in sorted(predicted) + [rng.randrange(g) for _ in range(3)]:
        n_act = len(couple([na, nb], [0, k])[0])
        ok &= n_act == land.get(k, 0)
    flat = len(land) == g and len(set(land.values())) == 1
    E25c &= flat == (math.gcd(na.T // 2, nb.T // 2) == 1)
    E25a &= ok
    law_rows.append(dict(A=A, B=B, TA=na.T, TB=nb.T, g=g, v2A=v2(na.T), v2B=v2(nb.T), working_offsets=sorted(land),
                         values=sorted(set(land.values())), ok=ok, flat=flat))

# ---------------------------------------------------------------- E25b: brute force on the union roster (7-plane nodes)
seven = ["7core_7", "17core_7", "23shared_7"]
E25b, bf_checked = True, 0
for A, B in itertools.combinations(seven, 2):
    na, nb = nodes[A], nodes[B]
    land, g = superpair_landscape(na.ticks, na.T, nb.ticks, nb.T)
    for k in range(g):
        u = union([na, nb], [0, k])
        n_union = len(joint(u.planes)[0])
        bf_checked += 1
        if n_union != land.get(k, 0):
            E25b = False

# ---------------------------------------------------------------- E25d: lifted silence
sil_rows, E25d = [], True
for A, B in itertools.product(names, repeat=2):
    na, nb = nodes[A], nodes[B]
    sa = {na.ticks[0]: 1, na.ticks[1]: -1}
    sb = {nb.ticks[0]: 1, nb.ticks[1]: -1}
    ib = {nb.ticks[0]: 1, nb.ticks[1]: 1}
    ss = sparse_probe(sa, na.T, sb, nb.T)
    si = sparse_probe(sa, na.T, ib, nb.T)
    if v2(na.T) != v2(nb.T):
        E25d &= not ss
    if v2(na.T) >= v2(nb.T):
        E25d &= not si
    sil_rows.append(dict(A=A, B=B, v2A=v2(na.T), v2B=v2(nb.T), sign_sign_silent=not ss, sign_indicator_silent=not si))

# ---------------------------------------------------------------- E27a/b/c: coupled triples, exhaustively over residues
def triple_family(nm, recorded_offsets):
    nA, nB, nC = (nodes[x] for x in nm)
    g1 = math.gcd(nA.T, nB.T)
    working_o2, nonzero_other = [], 0
    for o2 in range(g1):  # every relative offset class of B
        n = len(couple([nA, nB], [0, o2])[0])
        if n == 2:
            working_o2.append(o2)
        elif n != 0:
            nonzero_other += 1
    L = math.lcm(nA.T, nB.T)
    g2 = math.gcd(L, nC.T)
    clocks, values_ok = [], nonzero_other == 0
    flip_ok = True
    for o2 in working_o2:
        tAB, _ = couple([nA, nB], [0, o2])
        land, g = superpair_landscape(tAB, L, nC.ticks, nC.T)
        assert g == g2
        values_ok &= len(land) == 2 and all(v == 2 for v in land.values())
        for o3 in sorted(land):
            ticks, T = couple([nA, nB, nC], [0, o2, o3])
            values_ok &= len(ticks) == 2
            u = union([nA, nB, nC], [0, o2, o3])
            w1, w2 = u.class_word(ticks[0]), u.class_word(ticks[1])
            diff = [i for i in range(len(w1)) if w1[i] != w2[i]]
            sizes = [len(nA), len(nB), len(nC)]
            node_of = [j for j, s in enumerate(sizes) for _ in range(s)]
            changed_nodes = sorted({node_of[i] for i in diff})
            vmax = max(v2(x.T) for x in (nA, nB, nC))
            pred_nodes = [j for j, x in enumerate((nA, nB, nC)) if v2(x.T) == vmax]
            flip_ok &= changed_nodes == pred_nodes and set(diff) == set(u.flip_set)
            clocks.append(dict(o2=o2, o3=o3, T=T, ticks=ticks, changed_nodes=changed_nodes, predicted_nodes=pred_nodes,
                               changed_planes=len(diff)))
        # a few random o3 that should give 0
        for _ in range(5):
            o3 = rng.randrange(g2)
            if o3 not in land:
                values_ok &= len(couple([nA, nB, nC], [0, o2, o3])[0]) == 0
    share = len(working_o2) / g1 * (2 / g2)
    pred_share = (2 / g1) * (2 / g2)
    # E27c: the recorded offsets (certificate convention: node i at offset o_i)
    r2, r3 = recorded_offsets[1] - recorded_offsets[0], recorded_offsets[2] - recorded_offsets[0]
    rec_ok = (r2 % g1) in working_o2
    if rec_ok:
        tAB, _ = couple([nA, nB], [0, r2 % g1 if False else r2])
        land, _ = superpair_landscape(tAB, L, nC.ticks, nC.T)
        rec_ok = (r3 % g2) in land
    return dict(nodes=nm, g1=g1, g2=g2, working_o2=working_o2, share=share, predicted_share=pred_share,
                values_ok=values_ok and len(working_o2) == 2, flip_ok=flip_ok, recorded_offsets=recorded_offsets,
                recorded_in_working_set=rec_ok, clocks=clocks)


fam = []
for c in certificate_clocks()[:2]:
    fam.append(triple_family(c["nodes"], c["offsets"]))
fam.append(triple_family(["7core_7", "17core_7", "23shared_7"], certificate_clocks()[2]["offsets"]))
E27a = all(f["values_ok"] and abs(f["share"] - f["predicted_share"]) < 1e-15 for f in fam)
E27b = all(f["flip_ok"] for f in fam)
E27c = all(f["recorded_in_working_set"] for f in fam)

# ---------------------------------------------------------------- E27d: clocks of clocks
cl = certificate_clocks()
cn_nodes = {c["name"]: c for c in cl}
level3, E27d = [], True
for X, Y in itertools.combinations_with_replacement(list(cn_nodes), 2):
    cx, cy = cn_nodes[X], cn_nodes[Y]
    land, g = superpair_landscape(cx["ticks"], cx["period"], cy["ticks"], cy["period"])
    ok = len(land) == 2 and all(v == 2 for v in land.values())
    for k in sorted(land):
        t, T = couple_sets([cx["ticks"], cy["ticks"]], [cx["period"], cy["period"]], [0, k])
        ok &= len(t) == 2 and (t[1] - t[0]) == T // 2
    for _ in range(5):
        k = rng.randrange(g)
        if k not in land:
            ok &= len(couple_sets([cx["ticks"], cy["ticks"]], [cx["period"], cy["period"]], [0, k])[0]) == 0
    E27d &= ok
    level3.append(dict(X=X, Y=Y, g=g, working=sorted(land), period=math.lcm(cx["period"], cy["period"]), ok=ok))
# all three recorded clocks together, at a working offset vector
c0, c1, c2 = (cn_nodes[x] for x in cn_nodes)
land, g = superpair_landscape(c0["ticks"], c0["period"], c1["ticks"], c1["period"])
k1 = sorted(land)[0]
t01, T01 = couple_sets([c0["ticks"], c1["ticks"]], [c0["period"], c1["period"]], [0, k1])
land2, g2 = superpair_landscape(t01, T01, c2["ticks"], c2["period"])
k2 = sorted(land2)[0]
t012, T012 = couple_sets([c0["ticks"], c1["ticks"], c2["ticks"]], [c0["period"], c1["period"], c2["period"]], [0, k1, k2])
E27d &= len(t012) == 2 and t012[1] - t012[0] == T012 // 2
level3_triple = dict(offsets=[0, k1, k2], period=T012, ticks=t012, planes=sum(len(nodes[n]) for c in cl for n in c["nodes"]))

# ---------------------------------------------------------------- E27e: exploratory
always = [r for r in law_rows if r["g"] == 2 and r["A"] != r["B"]]
verdicts = {
    "E25a_coupling_law": "PASS" if E25a else "FAIL",
    "E25b_union_bruteforce": "PASS" if E25b else "FAIL",
    "E25c_lifted_flatness": "PASS" if E25c else "FAIL",
    "E25d_lifted_silence": "PASS" if E25d else "FAIL",
    "E27a_triples_share": "PASS" if E27a else "FAIL",
    "E27b_node_flip_law": "PASS" if E27b else "FAIL",
    "E27c_recorded_offsets": "PASS" if E27c else "FAIL",
    "E27d_clocks_of_clocks": "PASS" if E27d else "FAIL",
}
save("E25_E27_coupling", __file__, dict(
    coupling_law=law_rows, union_bruteforce_checked=bf_checked, lifted_silence=sil_rows, triple_families=fam,
    clocks_of_clocks=level3, clocks_of_clocks_triple=level3_triple, always_compatible_pairs=always,
    verdicts=verdicts), t0)
