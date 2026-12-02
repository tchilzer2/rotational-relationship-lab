"""Run the whole lab: self-checks, every experiment at its published settings, then the charts.

    python run_all.py            # full settings (about 15 minutes; E4 spends most of it finding 1024-bit planes)
    python run_all.py --quick    # small settings for a fast check (about 1 minute)

Requirements: Python 3.10+, numpy, matplotlib, sympy (E4 only). Each experiment writes results/<ID>.json with its
script hash, versions, parameters, verdicts (PASS/FAIL against PREDICTIONS.md) and the raw numbers.
"""
import subprocess
import sys

quick = "--quick" in sys.argv
steps = [
    ["tests/test_core.py"],
    ["experiments/e1_dial_landscape.py", *(["600", "120", "20"] if quick else ["3000", "300", "300"])],
    ["experiments/e2_why_three.py", "2000" if quick else "20000"],
    ["experiments/e3_gears_and_fourier.py", "500" if quick else "2000"],
    ["experiments/e4_astronomical.py", *(["256", "6"] if quick else ["1024", "12"])],
    ["experiments/e6_noise_probe.py", *(["300", "50"] if quick else ["700", "200"])],
    ["experiments/e8_quantum_stage.py"],
    ["experiments/e9_multiplane.py", *(["120", "60"] if quick else ["300", "300"])],
    ["experiments/e10_controls.py", *(["300", "50"] if quick else ["700", "200"])],
    ["experiments/e11_mixed_base.py"],
    ["experiments/e12_dials_1024.py", "20000" if quick else "200000"],
    ["experiments/make_charts.py"],
    ["experiments/make_charts_phase2.py"],
]
failed = []
for s in steps:
    print("\n==>", " ".join(s), flush=True)
    if subprocess.call([sys.executable, *s]) != 0:
        failed.append(s[0])
print("\nFAILED:" if failed else "\nAll steps finished.", *failed)
sys.exit(1 if failed else 0)
