"""Run the whole lab: self-checks, every experiment at its published settings, then the charts.

    python run_all.py            # full settings (about an hour on 14 cores; the Phase 3 sieve to 10^6 takes ~20 minutes)
    python run_all.py --quick    # small settings for a fast check (several minutes). Ranges are small, so range-dependent
                                 # predictions (for example E20a, Artin to 10^7) can fail in this mode.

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
    ["experiments/e13_reduction.py", "300" if quick else "2000"],
    ["experiments/e14_resonance.py"],
    ["experiments/e15_e16_sieve.py", "3000" if quick else "1000000"],
    ["experiments/e17_cores_triples.py", *(["2000", "300"] if quick else ["100000", "1000"])],
    ["experiments/e18_class_histograms.py", *(["20000", "10000"] if quick else ["100000", "50000"])],
    ["experiments/e19_identical_periods.py"],
    ["experiments/e20_artin_language.py", "100000" if quick else "10000000"],
    ["experiments/e21_compiler.py"],
    ["experiments/e22_quantum_comparison.py"],
    ["experiments/e23_discovery.py", "20000" if quick else "100000"],
    ["tests/test_nodes.py"],
    ["experiments/e24_persistence.py", "2000" if quick else "5000"],
    ["experiments/e25_e27_coupling.py"],
    ["experiments/e26_node_noise.py", *(["2000000", "20"] if quick else ["40000000", "200"])],
    ["experiments/e28_e29_staggers.py", *(["5", "5", "4", "1000"] if quick else ["100", "200", "5", "2000"])],
    ["experiments/e28b_inner_without_7.py", *(["4", "1000"] if quick else ["5", "2000"])],
    ["experiments/e30_inner_without_7_full.py", *(["4", "1000"] if quick else ["6", "2000"])],
    ["experiments/make_charts.py"],
    ["experiments/make_charts_phase2.py"],
    ["experiments/make_charts_phase3.py"],
    ["experiments/make_charts_phase4.py"],
]
failed = []
for s in steps:
    print("\n==>", " ".join(s), flush=True)
    if subprocess.call([sys.executable, *s]) != 0:
        failed.append(s[0])
print("\nFAILED:" if failed else "\nAll steps finished.", *failed)
sys.exit(1 if failed else 0)
