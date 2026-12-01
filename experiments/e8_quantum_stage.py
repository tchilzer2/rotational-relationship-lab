"""E8 - Quantum stage (simulation only; no hardware, no speedup claimed).

(a) A gate-level statevector simulation of the QFT circuit (Hadamard + controlled-phase + swaps, applied gate by
    gate) on the normalized joint-Hit indicator of a roster. It is compared with the classical DFT.
(b) Canonical quantum amplitude estimation (Brassard-Hoyer-Mosca-Tapp) for the joint-Hit density a = N/T, using
    its exact output distribution. Error vs Grover-oracle calls is compared with Monte Carlo error vs samples.
(c) The QFT circuit is written out as OpenQASM 2.0 (results/qft_roster.qasm) for a later hardware stage.
Usage: python experiments/e8_quantum_stage.py
"""
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lab.core import Plane, joint  # noqa
from lab.record import RESULTS, save  # noqa

t0 = time.time()


def apply_1q(state, n, q, U):
    s = state.reshape([2] * n)
    s = np.moveaxis(s, n - 1 - q, 0)
    s = np.tensordot(U, s, axes=([1], [0]))
    return np.moveaxis(s, 0, n - 1 - q).reshape(-1)


def apply_cphase(state, n, c, t, phi):
    idx = np.arange(len(state))
    mask = ((idx >> c) & 1) & ((idx >> t) & 1)
    return state * np.where(mask == 1, np.exp(1j * phi), 1)


def apply_swap(state, n, a, b):
    idx = np.arange(len(state))
    ba, bb = (idx >> a) & 1, (idx >> b) & 1
    j = idx ^ ((ba ^ bb) << a) ^ ((ba ^ bb) << b)
    return state[j]


def qft_gates(n):
    gates = []
    for j in reversed(range(n)):
        gates.append(("h", j))
        for k in reversed(range(j)):
            gates.append(("cp", k, j, math.pi / 2 ** (j - k)))
    for i in range(n // 2):
        gates.append(("swap", i, n - 1 - i))
    return gates


def run(state, n, gates):
    H = np.array([[1, 1], [1, -1]]) / math.sqrt(2)
    for g in gates:
        if g[0] == "h":
            state = apply_1q(state, n, g[1], H)
        elif g[0] == "cp":
            state = apply_cphase(state, n, g[1], g[2], g[3])
        else:
            state = apply_swap(state, n, g[1], g[2])
    return state


# ---------------------------------------------------------------- (a) QFT on the Hit indicator of (7, 19, 23)
roster = [7, 19, 23]
J, T = joint([Plane(p) for p in roster])
n = 10  # 1024 >= T = 198: the register holds ticks 0..1023 (several joint periods, truncated like Shor's register)
x = np.zeros(2 ** n, complex)
for t in range(2 ** n):
    if t % T in set(J):
        x[t] = 1
x /= np.linalg.norm(x)
gates = qft_gates(n)
y = run(x.copy(), n, gates)
classical = np.fft.ifft(x) * math.sqrt(2 ** n)  # QFT convention e^{+2 pi i jk / N}/sqrt(N)
qft_err = float(np.max(np.abs(np.abs(y) ** 2 - np.abs(classical) ** 2)))
probs = np.abs(y) ** 2
peaks = [int(i) for i in np.argsort(-probs)[:8]]

# ---------------------------------------------------------------- (b) amplitude estimation vs Monte Carlo
a_true = len(J) / T


def qae_distribution(a, M):
    """Exact output distribution of canonical QAE with M = 2^m evaluation states."""
    theta = math.asin(math.sqrt(a)) / math.pi
    y = np.arange(M)
    d = y / M - theta
    with np.errstate(divide="ignore", invalid="ignore"):
        p1 = np.where(np.abs(np.sin(math.pi * d)) < 1e-15, 1.0, (np.sin(M * math.pi * d) / (M * np.sin(math.pi * d))) ** 2)
        d2 = y / M + theta
        p2 = np.where(np.abs(np.sin(math.pi * d2)) < 1e-15, 1.0, (np.sin(M * math.pi * d2) / (M * np.sin(math.pi * d2))) ** 2)
    p = (p1 + p2) / 2
    return p / p.sum()


rng = np.random.default_rng(3)
qae, mc = [], []
for m in range(3, 13):
    M = 2 ** m
    dist = qae_distribution(a_true, M)
    est = np.sin(math.pi * np.arange(M) / M) ** 2
    err90 = float(np.sort(np.abs(est - a_true))[np.searchsorted(np.cumsum(dist[np.argsort(np.abs(est - a_true))]), 0.9)])
    qae.append(dict(eval_qubits=m, oracle_calls=M - 1, error_90pct=err90))
for nS in [2 ** k for k in range(3, 21, 2)]:
    errs = np.abs(rng.binomial(nS, a_true, 4000) / nS - a_true)
    mc.append(dict(samples=nS, error_90pct=float(np.quantile(errs, 0.9))))

# ---------------------------------------------------------------- (c) OpenQASM 2.0 export
lines = ["OPENQASM 2.0;", 'include "qelib1.inc";', f"// QFT on {n} qubits; prepare the joint-Hit state of roster {roster} first",
         f"qreg q[{n}];", f"creg c[{n}];"]
for g in gates:
    if g[0] == "h":
        lines.append(f"h q[{g[1]}];")
    elif g[0] == "cp":
        lines.append(f"cu1({g[3]:.15f}) q[{g[1]}],q[{g[2]}];")
    else:
        lines.append(f"swap q[{g[1]}],q[{g[2]}];")
lines.append("measure q -> c;")
(RESULTS / "qft_roster.qasm").write_text("\n".join(lines) + "\n")

verdicts = {"E8_qft_circuit_equals_classical_dft": "PASS" if qft_err < 1e-9 else "FAIL"}
save("E8_quantum_stage", __file__, dict(verdicts=verdicts, roster=roster, T=T, joint_ticks=J, qubits=n, gates=len(gates),
     qft_max_abs_prob_error=qft_err, qft_top_outcomes=peaks, qft_top_probabilities=[float(probs[i]) for i in peaks],
     expected_peak_spacing=2 ** n / T, a_true=a_true, qae=qae, monte_carlo=mc,
     note="Simulation of ideal circuits. Query counts are theoretical; state preparation and the oracle's own cost are not included, and classical exact CRT counting already gives N without sampling."), t0)
print(qft_err, peaks, qae[-1], mc[-1])
