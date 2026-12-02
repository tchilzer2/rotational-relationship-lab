"""E23 (Phase 3) - Discovery engine v0: one blind round.  Usage: python experiments/e23_discovery.py [BOUND=100000]"""
import itertools
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import full_reptend, primes_upto, v2  # noqa
from lab.discovery import Ledger, find_relations  # noqa
from lab.landscape import fast_remainders  # noqa
from lab.record import RESULTS, save  # noqa


def h_of(D, chi):
    a = np.arange(1, abs(D), dtype=np.int64)
    s = int((chi(a) * a).sum())
    return -s // abs(D)


def plane_row(p):
    r = fast_remainders(p)
    t = np.arange(p - 1)
    sign = 1 - 2 * (t % 2)
    hit = (p + r) % 3 == 0
    cls = (p + r) % 6 == 0
    dig = (10 * r) // p
    L = -np.ones(p, np.int64); L[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; L[0] = 0
    chi4 = lambda a: np.where(a % 2 == 0, 0, np.where(a % 4 == 1, 1, -1))
    chi3 = lambda a: np.where(a % 3 == 0, 0, np.where(a % 3 == 1, 1, -1))
    chi8 = lambda a: np.where(a % 2 == 0, 0, np.where((a % 8 == 1) | (a % 8 == 3), 1, -1))  # Kronecker (-8/a)
    if p % 4 == 3:
        hq = h_of(-p, lambda a: L[a % p]); h3 = h_of(-12 * p, lambda a: chi4(a) * chi3(a) * L[a % p] * 0 + chi4(a) * np.where(a % 3 == 0, 0, np.where(a % 3 == 1, 1, -1)) * L[a % p])
    else:
        hq = h_of(-4 * p, lambda a: chi4(a) * L[a % p]); h3 = h_of(-3 * p, lambda a: chi3(a) * L[a % p])
    h8 = h_of(-8 * p, lambda a: chi8(a) * L[a % p])
    return dict(p=p,
                # quantities (measured on the plane)
                delta2=int((sign * hit).sum()), alt_digit=int((sign * (2 * dig - 9)).sum()), alt_rem=int((sign * r).sum()),
                class_balance=int((hit * (2 * cls - 1)).sum()), hits_offset=int(3 * hit.sum() - (p - 1)),
                # invariant library
                hq=hq, h3=h3, h8=h8, one=1, pv=p)


if __name__ == "__main__":
    t0 = time.time()
    X = int(sys.argv[1]) if len(sys.argv) > 1 else 100_000
    ps = [p for p in primes_upto(X) if p > 7 and full_reptend(p)]
    with ProcessPoolExecutor(14) as ex:
        rows = list(ex.map(plane_row, ps, chunksize=8))
    print("rows", len(rows), round(time.time() - t0), "s", flush=True)
    led = Ledger(RESULTS / "E23_ledger.jsonl")
    feats = ["hq", "h3", "h8", "one", "pv"]
    for q in ["delta2", "alt_digit", "alt_rem", "class_balance", "hits_offset"]:
        for e in find_relations(rows, q, feats, split=X // 2):
            led.add(kind="relation", quantity=q, library=feats, range=f"train p < {X // 2}, held out {X // 2} <= p < {X}", **e)
    # round 2: for every negative, enlarge the library with products of invariants and try again
    negs = {(e["quantity"]) for e in led.entries if e["kind"] == "relation" and e["status"] == "negative"}
    prod_names = []
    for a_, b_ in itertools.combinations_with_replacement(["pv", "hq", "h3", "h8"], 2):
        nm = f"{a_}*{b_}"; prod_names.append(nm)
        for r in rows:
            r[nm] = r[a_] * r[b_]
    for q in sorted(negs):
        for e in find_relations(rows, q, feats + prod_names, split=X // 2):
            led.add(kind="relation", round=2, quantity=q, library=feats + prod_names, range=f"train p < {X // 2}, held out {X // 2} <= p < {X}", **e)
    # roster predicates (exhaustive on a range)
    from lab.core import pair_landscape, digits
    FR = [p for p in range(7, 2000) if full_reptend(p)]
    flat = {(a, b): (lambda L: bool(L.min() == L.max()))(pair_landscape(a, b)) for a, b in itertools.combinations(FR, 2)}
    preds = {
        "pair flat <=> gcd(m_p/2, m_q/2) = 1": lambda a, b: flat[a, b] == (math.gcd((a - 1) // 2, (b - 1) // 2) == 1),
        "pair flat <=> gcd(m_p, m_q) = 2": lambda a, b: flat[a, b] == (math.gcd(a - 1, b - 1) == 2),
        "pair flat <=> v2(m_p) != v2(m_q)": lambda a, b: flat[a, b] == (v2(a - 1) != v2(b - 1)),
    }
    for name, f in preds.items():
        bad = [(a, b) for a, b in itertools.combinations(FR, 2) if not f(a, b)]
        led.add(kind="roster predicate", statement=name, range="full-reptend pairs below 2,000", checked=len(flat),
                status="positive" if not bad else "negative", counterexamples=bad[:5])
    led.write()
    rel = [e for e in led.entries if e["kind"] == "relation"]
    for e in rel:
        e.setdefault("round", 1)
    e18 = [e for e in rel if e["quantity"] == "delta2" and e["status"] == "positive"]
    refind = len(e18) == len([e for e in rel if e["quantity"] == "delta2"]) and all(
        e["relation"].endswith("*h3") or e["relation"].endswith("= 0") or "h3" in e["relation"] for e in e18)
    no_false = all(e["status"] != "positive" or e.get("held_out_exact", 0) == e.get("test", 0) for e in rel)
    verdicts = {"E23a_refinds_E18_and_held_out_clean": "PASS" if refind and no_false else "FAIL"}
    summary = {}
    for e in rel:
        key = f'{e["quantity"]} (round {e["round"]})'
        summary.setdefault(key, {}).setdefault(e["status"], 0)
        summary[key][e["status"]] += 1
    save("E23_discovery", __file__, dict(params=dict(bound=X), verdicts=verdicts, planes=len(rows), relation_summary=summary,
         positives=[e for e in rel if e["status"] == "positive"], roster_predicates=[e for e in led.entries if e["kind"] == "roster predicate"],
         ledger="results/E23_ledger.jsonl"), t0)
    for e in rel:
        if e["status"] == "positive":
            print(e["round"], e["quantity"], e["group"], e["relation"], e["train"], e["test"])
    print(summary)
    print([(e["statement"], e["status"], e["counterexamples"][:2]) for e in led.entries if e["kind"] == "roster predicate"])
