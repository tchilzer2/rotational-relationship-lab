"""E4 - Astronomical periods: direct addressing, solving the synchronized lock by CRT, and Monte Carlo density
estimates with honest error bars (the classical baseline that quantum amplitude estimation would have to beat).

Planes are full-reptend primes p with p - 1 = 2 * q1 * ... * qj, all factors known, so the order of 10 is
certified exactly (the primes p themselves pass the BPSW probable-prime test of sympy, plus 20 Miller-Rabin rounds).
Usage: python experiments/e4_astronomical.py [BITS=1024] [PLANES=12]
"""
import math
import random
import sys
import time
from pathlib import Path

import numpy as np
from sympy import isprime, randprime

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, full_reptend, hit_indicator, joint  # noqa
from lab.record import save  # noqa

t0 = time.time()
BITS = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
K = int(sys.argv[2]) if len(sys.argv) > 2 else 12
rng = random.Random(20261201)
random.seed(20261201)  # sympy.randprime draws from the global generator


def mr(n, rounds=20):
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for _ in range(rounds):
        a = rng.randrange(2, n - 1); x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def make_plane(bits):
    """p = 2 * Q + 1 with Q a product of known random primes of ~64 bits; 10 must have order p - 1."""
    while True:
        fac = [2]
        while math.prod(fac).bit_length() < bits - 64:
            fac.append(randprime(2 ** 63, 2 ** 64))
        top = bits - math.prod(fac).bit_length()
        if top < 8:
            continue
        lo = 2 ** (top - 1)
        for _ in range(4000):
            f = randprime(lo, 2 * lo)
            p = math.prod(fac) * f + 1
            if isprime(p) and mr(p):
                ps = sorted(set(fac + [f]))
                if all(pow(10, (p - 1) // q, p) != 1 for q in ps):
                    return p, ps


import json  # noqa: E402
cache = Path(__file__).resolve().parents[1] / "results" / f"E4_planes_{BITS}_{K}.json"
if cache.exists():  # the planes are part of the record; regenerate by deleting this file
    planes = [dict(p=int(d["p"]), factors_of_p_minus_1=[int(x) for x in d["factors_of_p_minus_1"]]) for d in json.loads(cache.read_text())]
    for d in planes:  # re-certify: primality and order of 10 = p - 1
        assert isprime(d["p"]) and math.prod(d["factors_of_p_minus_1"]) and all(pow(10, (d["p"] - 1) // q, d["p"]) != 1 for q in d["factors_of_p_minus_1"])
        n = d["p"] - 1
        for q in d["factors_of_p_minus_1"]:
            assert isprime(q)
            while n % q == 0:
                n //= q
        assert n == 1
else:
    planes = []
    for _ in range(K):
        p, fac = make_plane(BITS)
        planes.append(dict(p=p, factors_of_p_minus_1=fac))
        print("plane", len(planes), "found", round(time.time() - t0, 1), "s", flush=True)
    cache.write_text(json.dumps([dict(p=str(d["p"]), factors_of_p_minus_1=[str(x) for x in d["factors_of_p_minus_1"]]) for d in planes]))
P = [d["p"] for d in planes]

# ---------------------------------------------------------------- E4a: direct addressing cost vs position
addr = []
p0 = P[0]
for e in [3, 6, 9, 12, 50, 100, 200, 300]:
    n = 10 ** e if e < 300 else (p0 - 2)
    reps = 200
    a = time.perf_counter()
    for i in range(reps):
        r = pow(10, n + i, p0)
    dt = (time.perf_counter() - a) / reps
    addr.append(dict(position=f"10^{e}" if e < 300 else "p-2", seconds=dt, digit=(10 * pow(10, n, p0)) // p0))
enum = []
for n in [10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6]:
    a = time.perf_counter(); r = 1
    for _ in range(n):
        r = r * 10 % p0
    enum.append(dict(steps=n, seconds=time.perf_counter() - a, agrees=(r == pow(10, n, p0))))

# ---------------------------------------------------------------- E4b: synchronized lock by CRT vs blind search


def hit(p, t):
    return (p + pow(10, t, p)) % 3 == 0


def crt_lock(ps):
    """Zero dials: find t with every plane a Hit. Each new plane's Hit phase is drawn from the residue class that is
    compatible with the solution so far (mod gcd), then merged by the generalized CRT."""
    t, mod, evals = 0, 1, 0
    for p in ps:
        m = p - 1
        g = math.gcd(mod, m)
        while True:
            a = t % g + g * rng.randrange(m // g)
            evals += 1
            if hit(p, a):
                break
        k = ((a - t) // g * pow(mod // g, -1, m // g)) % (m // g)
        t, mod = t + mod * k, mod // g * m
    return t % mod, mod, evals


lock = []
for k in range(1, K + 1):
    ps = P[:k]
    a = time.perf_counter(); t, T, ev = crt_lock(ps); dt = time.perf_counter() - a
    ok = all(hit(p, t) for p in ps)
    row = dict(planes=k, T_digits=len(str(T)), max_pairwise_gcd=max([math.gcd(a - 1, b - 1) for i, a in enumerate(ps) for b in ps[i + 1:]] or [0]), crt_seconds=dt, crt_plane_evaluations=ev, verified=ok)
    if k <= 8:  # blind search: draw t at random until all planes Hit
        a = time.perf_counter(); tries = 0
        while True:
            tries += 1
            tt = rng.randrange(T)
            if all(hit(p, tt) for p in ps):
                break
        row.update(blind_tries=tries, blind_seconds=time.perf_counter() - a)
    lock.append(row)
    print(row, flush=True)

# ---------------------------------------------------------------- E4c: Monte Carlo density with 95% intervals
FR = [p for p in range(7, 400) if full_reptend(p)]
cover, trials = 0, 1000
z = 1.959963984540054
for i in range(trials):
    ps = rng.sample(FR, rng.randint(2, 3))
    J, T = joint([Plane(p) for p in ps])
    true = len(J) / T
    n = 2000
    s = sum(all((p + pow(10, x, p)) % 3 == 0 for p in ps) for x in (rng.randrange(T) for _ in range(n)))
    ph = s / n  # Wilson interval
    den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    w = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    cover += (c - w) <= true <= (c + w)
coverage = cover / trials

astro_density = []
for k in (1, 2, 3, 4):
    ps = P[:k]
    T = math.lcm(*[p - 1 for p in ps])
    n = 20000
    s = sum(all(hit(p, x % (p - 1)) for p in ps) for x in (rng.randrange(T) for _ in range(n)))
    ph = s / n
    se = math.sqrt(ph * (1 - ph) / n)
    astro_density.append(dict(planes=k, samples=n, estimate=ph, ci95=[ph - z * se, ph + z * se],
                              equidistribution_prediction=3.0 ** -k))

# Linear cost would make 10^12 a million times slower than 10^6; log cost makes it about twice as slow.
# (Criterion corrected on 2026-12-01 after a first run: the earlier check asked for near-constant time,
#  which is not what PREDICTIONS.md states. Both versions are recorded in RESULTS.md.)
t6, t12 = addr[1]["seconds"], addr[3]["seconds"]
verdicts = {"E4a_addressing_cost_grows_with_log_n": "PASS" if t12 / t6 < 10 else "FAIL",
            "E4b_crt_lock_solutions_verified": "PASS" if all(r["verified"] for r in lock) else "FAIL",
            "E4c_wilson_coverage_92_98": "PASS" if 0.92 <= coverage <= 0.98 else "FAIL"}
save("E4_astronomical", __file__, dict(params=dict(bits=BITS, planes=K), verdicts=verdicts,
     planes=[dict(p=str(d["p"]), digits=len(str(d["p"])), factors_of_p_minus_1=[str(x) for x in d["factors_of_p_minus_1"]]) for d in planes],
     addressing=addr, enumeration=enum, lock=lock, monte_carlo_coverage=dict(trials=trials, samples_each=2000, coverage=coverage),
     astronomical_density=astro_density), t0)
for r in lock:
    print(r)
print(addr, enum, coverage, astro_density, sep="\n")
