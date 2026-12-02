"""E17 (Phase 3) - Exact core statistics, local obstructions, two-state triples below 1,000 and 4-plane extensions.
Usage: python experiments/e17_cores_triples.py [SAMPLES=100000] [TRIPLE_BOUND=1000] [WORKERS=14]
"""
import itertools
import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, factorize, full_reptend, hit_indicator, joint  # noqa
from lab.landscape import Roster, class_counts, shared_parts  # noqa
from lab.record import RESULTS, save  # noqa

CORES = {k: v["primes"] for k, v in json.loads((RESULTS / "E1_dial_landscape.json").read_text())["cores"].items()}


def exact_moments(ps):
    H = [hit_indicator(p).astype(np.int64) for p in ps]
    m = [len(x) for x in H]
    T = math.lcm(*m)
    R = [np.array([int(np.dot(x, np.roll(x, -d))) for d in range(len(x))], dtype=float) / len(x) for x in H]
    second = 0.0
    step = 2_000_000
    for a in range(0, T, step):
        d = np.arange(a, min(T, a + step))
        prod = np.ones(len(d))
        for r, mm in zip(R, m):
            prod *= r[d % mm]
        second += prod.sum()
    second *= T
    mean = Fraction(T) * math.prod(Fraction(int(x.sum()), len(x)) for x in H)
    var = second - float(mean) ** 2
    return T, float(mean), var


def local_obstructed(ps, dials):
    """True if some prime l alone shows that no tick can be a joint Hit."""
    ms = [p - 1 for p in ps]
    for l in {q for mm in ms for q in factorize(mm)}:
        es = [factorize(mm).get(l, 0) for mm in ms]
        e = max(es)
        if e == 0 or sum(x > 0 for x in es) < 2:
            continue
        ok = np.ones(l ** e, bool)
        y = np.arange(l ** e)
        for p, o, ei in zip(ps, dials, es):
            if ei == 0:
                continue
            H = hit_indicator(p)
            proj = np.zeros(l ** ei, bool)
            proj[(np.nonzero(H)[0] - o) % (l ** ei)] = True  # t with H(t + o): t = u - o
            ok &= proj[y % (l ** ei)]
        if not ok.any():
            return True
    return False


def sample_chunk(args):
    name, seed, n = args
    ps = CORES[name]
    r = random.Random(seed)
    out = []
    for _ in range(n):
        d = [r.randrange(p - 1) for p in ps]
        N = len(joint([Plane(p, dial=o) for p, o in zip(ps, d)])[0])
        out.append((N, local_obstructed(ps, d) if N == 0 else False))
    return out


def triple_two_state(ps):
    ro = Roster([(p, 10, 1) for p in ps])
    for A in ro.A:
        if not ((A == 1) | (A == 2)).any():
            return None  # exact: N = 2 needs a class with 1 or 2 Hits in every plane
    s2, s3, S = ro.s[1], ro.s[2], ro.S
    y = np.arange(S)
    A1 = ro.A[0][y % ro.s[0]].astype(float)
    F3 = np.fft.fft(np.bincount(np.arange(S) % s3, weights=np.ones(S), minlength=s3) * 0)  # placeholder (unused)
    B3 = ro.A[2].astype(float)
    for o2 in range(s2):
        P = A1 * ro.A[1][(y + o2) % s2]
        C = np.bincount(y % s3, weights=P, minlength=s3)
        N = np.rint(np.fft.ifft(np.conj(np.fft.fft(C)) * np.fft.fft(B3)).real)
        hit = np.nonzero(N == 2)[0]
        if len(hit):
            return [0, o2, int(hit[0])]
    return False


if __name__ == "__main__":
    t0 = time.time()
    NS = int(sys.argv[1]) if len(sys.argv) > 1 else 100_000
    TB = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    W = int(sys.argv[3]) if len(sys.argv) > 3 else 14
    cores = {}
    with ProcessPoolExecutor(W) as ex:
        for name, ps in CORES.items():
            T, mean, var = exact_moments(ps)
            n = NS if name != "23core" else NS // 5
            res = [x for chunk in ex.map(sample_chunk, [(name, j, n // W) for j in range(W)]) for x in chunk]
            Ns = np.array([r[0] for r in res])
            zeros = Ns == 0
            cores[name] = dict(T=T, exact_mean=mean, exact_sd=math.sqrt(var), exact_cv=math.sqrt(var) / mean,
                               samples=len(Ns), sample_mean=float(Ns.mean()), share_zero=float(zeros.mean()),
                               share_zero_locally_obstructed=float(np.mean([r[1] for r in res if r[0] == 0])) if zeros.any() else None,
                               zero_dial_percentile_at_or_below=float((Ns <= 2).mean()), median=float(np.median(Ns)))
            print(name, cores[name], round(time.time() - t0), flush=True)
        FR = [p for p in range(11, TB) if full_reptend(p)]
        trip = list(itertools.combinations(FR, 3))
        res = list(ex.map(triple_two_state, trip, chunksize=64))
    two = [(t, r) for t, r in zip(trip, res) if r]
    pruned = sum(r is None for r in res)
    print("triples", len(trip), "pruned", pruned, "two-state", len(two), round(time.time() - t0), flush=True)
    # 4-plane extensions of the two-state triples below 300 (exact: count Hits of the 4th plane at the 2 joint ticks)
    ext = []
    small = [(t, r) for t, r in two if max(t) < 300]
    FR4 = [p for p in range(7, 1000) if full_reptend(p)]
    for ps, dials in small:
        J, T = joint([Plane(p, dial=o) for p, o in zip(ps, dials)])
        assert len(J) == 2
        good = []
        for q in FR4:
            if q in ps:
                continue
            Hq = hit_indicator(q)
            L = math.lcm(T, q - 1)
            lifts = np.array([t + j * T for t in J for j in range(L // T)])
            cnt = [int(Hq[(lifts + o) % (q - 1)].sum()) for o in range(q - 1)]
            if 2 in cnt:
                good.append(q)
        ext.append(dict(triple=ps, dials=dials, fourth_planes_keeping_two_states=good[:30], count=len(good), tried=len(FR4) - 3))
    cv_pred = cores["7core"]["exact_cv"] > 1 and cores["17core"]["exact_cv"] > 1 and cores["23core"]["exact_cv"] < 1
    mean_ok = True
    for name, ps in CORES.items():
        est = math.lcm(*[p - 1 for p in ps]) * math.prod(int(hit_indicator(p).sum()) / (p - 1) for p in ps)
        mean_ok &= abs(est - cores[name]["exact_mean"]) < 1e-6 * est
    verdicts = {"E17a_exact_mean_and_cv_pattern": "PASS" if cv_pred and mean_ok else "FAIL"}
    save("E17_cores_triples", __file__, dict(params=dict(samples=NS, triple_bound=TB), verdicts=verdicts, cores=cores,
         triples=dict(bound=TB, count=len(trip), pruned_exactly=pruned, two_state=len(two), examples=[dict(triple=t, dials=r) for t, r in two[:60]]),
         extensions=ext), t0)
    print(ext)
