"""Self-checks: every fast method agrees with brute force. Run: python tests/test_core.py (or pytest)."""
import itertools
import math
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import (Plane, digits, full_reptend, hit_indicator, joint, joint_count_bruteforce,  # noqa: E402
                      order, pair_landscape, pair_landscape_fft, triple_landscape)


def test_known_values():
    assert list(np.nonzero(hit_indicator(7))[0]) == [2, 5]          # J({7}) = {2, 5}
    assert "".join(map(str, digits(7))) == "142857"
    assert joint([Plane(p) for p in (17, 19, 97, 193)]) == ([204, 492], 576)  # earlier-research node
    assert order(10, 31) == 15 and full_reptend(23) and not full_reptend(31)


def test_crt_equals_bruteforce():
    rng = random.Random(1)
    fr = [p for p in range(7, 120) if full_reptend(p)]
    for _ in range(60):
        ps = rng.sample(fr, rng.randint(1, 3))
        planes = [Plane(p, 10, rng.choice([1, -1]), rng.randrange(p - 1)) for p in ps]
        assert len(joint(planes)[0]) == joint_count_bruteforce(planes)


def test_pair_landscape():
    for p, q in [(7, 19), (17, 97), (23, 29), (19, 61)]:
        L = pair_landscape(p, q)
        assert np.array_equal(L, pair_landscape_fft(p, q))
        g = len(L)
        for k in range(g):
            assert L[k] == joint_count_bruteforce([Plane(p), Plane(q, dial=k)])


def test_triple_landscape():
    ps = (7, 19, 23)
    L = triple_landscape(ps)
    m3 = 22
    gp = math.gcd(math.lcm(6, 18), m3)
    for o2, o3 in itertools.product(range(18), range(gp)):
        assert L[o2, o3] == joint_count_bruteforce([Plane(7), Plane(19, dial=o2), Plane(23, dial=o3)])


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
