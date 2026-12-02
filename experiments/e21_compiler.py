"""E21 (Phase 3) - Relationship compiler: complete OpenQASM amplitude-estimation programs, verified by executing the
emitted QASM text gate by gate.  Usage: python experiments/e21_compiler.py
"""
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import hit_indicator  # noqa
from lab.qcompile import canonical_distribution, compile_amplitude_estimation, simulate_qasm  # noqa
from lab.record import RESULTS, save  # noqa

t0 = time.time()
H17, H257 = hit_indicator(17), hit_indicator(257)
cases = [
    ("p17_hit", "plane 17, base 10: tick t is a Hit (3 | 17 + 10^t mod 17)", 4, 6, np.nonzero(H17)[0]),
    ("p17_hit_even", "plane 17: Hit on an even tick", 4, 6, [t for t in np.nonzero(H17)[0] if t % 2 == 0]),
    ("p257_hit", "plane 257, base 10: tick t is a Hit", 8, 4, np.nonzero(H257)[0]),
    ("p257_hit_even", "plane 257: Hit on an even tick (the class-histogram quantity of E18)", 8, 4,
     [t for t in np.nonzero(H257)[0] if t % 2 == 0]),
    ("roster_17_257_dial_5", "roster (17, 257), dials (0, 5): both planes Hit at tick t (joint period 256)", 8, 4,
     [t for t in range(256) if H17[t % 16] and H257[(t + 5) % 256]]),
]
rows, worst, bound_ok = [], 0.0, True
for name, desc, n, m, marked in cases:
    marked = [int(x) for x in marked]
    a = len(marked) / 2 ** n
    text = compile_amplitude_estimation(marked, n, m, f"Rotational Relationship Lab, compiled relationship: {desc}\n"
                                        f"amplitude estimation of the fraction a = {len(marked)}/{2 ** n}; outcome y estimates a = sin^2(pi y / {2 ** m})")
    (RESULTS / f"qrre_{name}.qasm").write_text(text)
    a0 = time.perf_counter(); dist, gates = simulate_qasm(text); sim_s = time.perf_counter() - a0
    M = 2 ** m
    err = float(np.abs(dist - canonical_distribution(a, M)).max())
    y = int(np.argmax(dist))
    est = math.sin(math.pi * y / M) ** 2
    ok = abs(est - a) <= math.pi / M + math.pi ** 2 / M ** 2
    worst, bound_ok = max(worst, err), bound_ok and ok
    rows.append(dict(case=name, description=desc, data_qubits=n, eval_qubits=m, total_qubits=n + m + n - 1, marked=len(marked),
                     a_exact=a, gates=gates, qasm_lines=text.count("\n"), max_abs_error_vs_canonical=err, most_likely_y=y,
                     estimate=est, abs_error=abs(est - a), bound=math.pi / M + math.pi ** 2 / M ** 2, simulate_seconds=sim_s,
                     oracle_calls=M - 1))
    print(rows[-1], flush=True)
verdicts = {"E21a_compiled_programs_match_canonical": "PASS" if worst < 1e-9 else "FAIL",
            "E21b_estimates_within_textbook_bound": "PASS" if bound_ok else "FAIL"}
save("E21_compiler", __file__, dict(verdicts=verdicts, cases=rows, worst_error=worst), t0)
