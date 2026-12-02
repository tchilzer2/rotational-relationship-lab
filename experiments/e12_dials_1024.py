"""E12 (Phase 2, experiment A) - Arbitrary dials on the certified 1024-bit planes of E4.
Usage: python experiments/e12_dials_1024.py [SAMPLES=200000]
"""
import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.record import RESULTS, save  # noqa

P = [int(d["p"]) for d in json.loads((RESULTS / "E4_planes_1024_12.json").read_text())]


def state(p, e):
    """0 no Hit; 1 Hit with class bit 0; 2 Hit with class bit 1."""
    s = p + pow(10, e, p)
    return 0 if s % 3 else (2 if s % 2 == 0 else 1)


def solve(ps, dials, accept, rng):
    """Find t with accept[i](state of plane i at t + dial i) for all i."""
    t, mod, evals = 0, 1, 0
    for p, o, ok in zip(ps, dials, accept):
        m = p - 1
        g = math.gcd(mod, m)
        while True:
            a = t % g + g * rng.randrange(m // g)
            evals += 1
            if ok(state(p, a + o)):
                break
        k = ((a - t) // g * pow(mod // g, -1, m // g)) % (m // g)
        t, mod = t + mod * k, mod // g * m
    return t, mod, evals


def density_chunk(args):
    seed, n, dials = args
    r = random.Random(seed)
    ps = P[:4]
    T = math.lcm(*[p - 1 for p in ps])
    hits = 0
    for _ in range(n):
        x = r.randrange(T)
        hits += all((p + pow(10, (x + d) % (p - 1), p)) % 3 == 0 for p, d in zip(ps, dials))
    return hits


def wilson(s, n, z=1.959963984540054):
    ph = s / n
    den = 1 + z * z / n
    c, w = (ph + z * z / (2 * n)) / den, z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return [c - w, c + w]


if __name__ == "__main__":
    t0 = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 200_000
    rng = random.Random(20261202)
    a1 = a2 = True
    ev1, rows = 0, []
    for i in range(20):
        dials = [rng.randrange(p - 1) for p in P]
        t, T, ev = solve(P, dials, [lambda s: s > 0] * len(P), rng)
        ok = all(state(p, t + o) > 0 for p, o in zip(P, dials))
        a1 &= ok
        ev1 += ev
        rows.append(dict(kind="all Hit", evaluations=ev, verified=ok, T_digits=len(str(T))))
    per_plane = ev1 / (20 * len(P))
    ev2 = 0
    for i in range(20):
        dials = [rng.randrange(p - 1) for p in P]
        want = [rng.randrange(3) for _ in P]
        t, T, ev = solve(P, dials, [(lambda s, w=w: s == w) for w in want], rng)
        ok = all(state(p, t + o) == w for p, o, w in zip(P, dials, want))
        a2 &= ok
        ev2 += ev
        rows.append(dict(kind="pattern", pattern=want, evaluations=ev, verified=ok))
    dens = {}
    W = 14
    with ProcessPoolExecutor(W) as ex:
        for name, dials in (("zero dials", [0] * 4), ("random dials", [rng.randrange(p - 1) for p in P[:4]])):
            n = N // W
            s = sum(ex.map(density_chunk, [(hash((name, j)) if False else 1000 * len(name) + j, n, dials) for j in range(W)]))
            dens[name] = dict(samples=n * W, hits=s, estimate=s / (n * W), wilson95=wilson(s, n * W))
            print(name, dens[name], round(time.time() - t0), flush=True)
    a3 = all(d["wilson95"][0] <= 1 / 81 <= d["wilson95"][1] for d in dens.values())
    verdicts = {"A1_random_dial_lock": "PASS" if a1 and 2.4 <= per_plane <= 3.6 else "FAIL",
                "A2_any_pattern": "PASS" if a2 else "FAIL", "A3_density_one_over_81": "PASS" if a3 else "FAIL"}
    save("E12_dials_1024", __file__, dict(params=dict(samples=N, seed=20261202), verdicts=verdicts, evaluations_per_plane_all_hit=per_plane,
         evaluations_pattern_total=ev2, rows=rows, density=dens), t0)
    print("per plane", per_plane, "pattern evals", ev2)
