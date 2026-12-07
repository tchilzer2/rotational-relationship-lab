# Rotational Relationship Lab, part 1: Phases 1–4

> **Part 1 holds Phases 1–4.** Phases 5–6 (the Chilzer State Engine, including the runs on real IBM quantum
> computers) are in **part 2**: [tchilzer2/rotational-relationship-lab-2](https://github.com/tchilzer2/rotational-relationship-lab-2),
> DOI [10.5281/zenodo.24791734](https://doi.org/10.5281/zenodo.24791734). The lab is published in parts because Zenodo
> allows at most 100 files per record.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24737534.svg)](https://doi.org/10.5281/zenodo.24737534)

**Thomas Michael Chilzer Jr.** (independent researcher) · December 2026 · research code and findings, not peer reviewed

A lab for mapping relationships between deterministic cycles: the decimal (and other-base) reciprocal orbits of
primes, called **planes**. It works directly on the generating arithmetic, r(t) = b^t mod p, so it never has to
list the digits. Periods can be astronomically long: the lab handles 1024-bit primes, whose joint periods run to
thousands of digits.

It continues the earlier work [full-reptend-node-constraints](https://github.com/tchilzer2/full-reptend-node-constraints)
(DOI [10.5281/zenodo.24639104](https://doi.org/10.5281/zenodo.24639104)) and keeps that work's definitions unchanged:

* plane (p, b): remainder r(t) = b^(t + dial) mod p, period m = ord_p(b), optionally run in reverse;
* **Hit**: 3 divides p + r; on a Hit the **class bit** is 1 when 6 divides p + r;
* roster R: T = lcm of the periods; N(R) = number of ticks mod T at which every plane Hits;
* **dial** (offset): the starting position of each plane. Turning the dials is the "combination lock".

**Why map these relationships.** The goal (from the conversation in [`docs/origin.md`](docs/origin.md)) is to ask
meaningful questions about enormous deterministic cycles without printing them. Which dial settings make several
planes Hit together, and why? Which relationships are forced by structure, and which are free? How does a lab on
classical computers set the exact baseline that any quantum method would have to beat?

## Phase 1 (2026-12-01): findings, most informative first

Full statements, numbers and caveats are in [`RESULTS.md`](RESULTS.md). Predictions were written down before the
runs, in [`PREDICTIONS.md`](PREDICTIONS.md).

1. **Turning the dials saves a plane.** With all dials at zero, the smallest two-state roster found has 4 planes
   (Conjecture 14.3 of the earlier work). With dials, **3 planes suffice**: for example (17, 19, 97) at dials
   (0, 0, 12) has exactly the two joint ticks 96 and 240 (period 288). Four such triples exist below 300.
   **No pair** reaches two states at any dial: all 15,225 pairs of full-reptend primes below 3,000 were checked, every
   dial setting, exactly.
   **Correction (Phase 3):** two statements here were wrong because Phase 1 recorded each roster's *minimum* over dials. The pair
   (7, 19) is two-state at relative dial 1 (it extends the single two-state plane 7), and there are 7 two-state triples
   below 300, not 4. Apart from (7, 19), no pair below 10^6 is two-state at any dial. See [RESULTS_PHASE3.md](RESULTS_PHASE3.md).
2. **The independence estimate is exactly the dial average.** Averaged over every dial setting, N equals
   T·∏(Hits/period). This is proved in RESULTS.md and checked exactly on every pair and triple. The recorded 11-plane
   cores (N = 2 at zero dials) sit at the 24th to 64th percentile of their dial landscapes, which are strongly skewed
   (60% of dial settings close the 7-based core completely). So "far below the estimate" is ordinary for these
   landscapes, not a special property of the zero dial.
3. **Why 3.** Among Hit moduli 2 to 12, only 3 makes every plane's Hit set survive the half-turn
   (r becomes p − r). That is what makes Theorem 2 (no single-state roster) work. The theorem extends to **any base,
   any prime whose period is even (full reptend or not), any dials and any mix of directions**: no counterexample in
   20,000 random rosters. Remove the conditions and it fails as predicted: all-odd periods, or any other Hit modulus,
   allow single-state rosters.
4. **Thomas's noise idea gives an exact symmetry.** When one plane's digit deviations are used as a deterministic probe
   of another, the probe is **exactly silent at every lag** whenever the two periods have different 2-adic valuations
   (648 of 648 pairs). With equal valuations it is never silent (298 of 298). This follows from Midy's half-turn and
   is proved in RESULTS.md.
5. **Same prime, different base = one wheel at another gear.** Plane (p, b2) at tick t is plane (p, b1) at tick
   k·t, where b2 = b1^k. The Hit remainders are the same set for every base. Base 100 is base 10 at gear 2 (half the
   period).
6. **Astronomical planes.** The digit or remainder at position 10^200 of a 1024-bit plane takes about 1 ms. The
   synchronized lock (zero dials, every plane Hits) for 12 planes of 1024 bits is opened exactly by the generalized
   CRT with 29 plane evaluations in 0.06 s (joint period 3,693 digits), while blind search grows like 3^k. Every solution is checked directly.
7. **Quantum stage (simulation only).** A gate-level QFT circuit on the joint-Hit state agrees with the classical DFT
   to 1e-16. Simulated amplitude estimation needs about the square root as many queries as Monte Carlo for the
   same error. These are theoretical query counts, with no hardware and no speedup claimed. Exact classical CRT
   counting already gives N for moderate rosters. The QFT circuit has 60 gates (10 Hadamard, 45 controlled-phase, 5 swap).
   Phase 3 adds complete compiled programs with state preparation and oracle (`results/qrre_*.qasm`).

## Phase 2 (2026-12-02)

Experiments A to D, with predictions committed before each run ([PREDICTIONS_PHASE2.md](PREDICTIONS_PHASE2.md)), are in
[RESULTS_PHASE2.md](RESULTS_PHASE2.md): the noise probe measures class numbers, mixed bases, multi-plane landscapes, and
arbitrary dials on the 1024-bit planes. Scripts: `e9_multiplane.py` (C), `e10_controls.py` (D), `e11_mixed_base.py` (B),
`e12_dials_1024.py` (A). Experiment E (quantum comparison) was run in Phase 3.

## Phase 3 (2026-12-02): re-analysis, open questions, experiment E

[RESULTS_PHASE3.md](RESULTS_PHASE3.md) (predictions committed first: [PREDICTIONS_PHASE3.md](PREDICTIONS_PHASE3.md)).
It re-runs and re-checks everything, corrects two Phase 1 statements, and adds five parts toward the relationship
engine:
* **Private-prime reduction:** planes interact only through the prime-power gears they share.
* **Resonance law:** dial landscapes are built from each plane's own frequency spectrum. Flat ⇔ coprime half-periods
  holds for all 435 million pairs below 10^6.
* **Class numbers:** a plane's even/odd Hit balance is −(3/p)·h(−3p) (held-out tested). The twelve 1024-bit planes'
  landscape is therefore known exactly, without sampling.
* **Relationship compiler:** complete OpenQASM amplitude-estimation programs, verified gate by gate. The quantum
  comparison concludes that estimation beats sampling but not the algebra, and no advantage is claimed.
* **Discovery engine v0:** a hypothesis ledger with held-out testing. It re-found three class-number laws blind.

Scripts `e13_reduction.py` … `e23_discovery.py`, modules `lab/landscape.py`, `lab/qcompile.py`, `lab/discovery.py`.

## Phase 4 (2026-12-03): nodes, nodes of nodes, nodes within nodes

[RESULTS_PHASE4.md](RESULTS_PHASE4.md) (predictions committed first: [PREDICTIONS_PHASE4.md](PREDICTIONS_PHASE4.md)).
It brings in the certified 7-, 11- and 14-plane nodes of the earlier node research. 23 of 23 predictions passed.
* **Coupling law (proved):** two two-state nodes coupled at any offset give exactly 0 or 2 states, and exactly two
  offsets work, given by a formula. So nodes of nodes (and nodes of nodes of nodes) are always two-state or empty. A
  96-plane two-state construct with period about 10^12 is built this way.
* **Noise through nodes (proved + measured):** a node's even/odd imbalance is a weighted sum of the class numbers
  h(-3p) of its planes. The class-number identity holds out to p = 2,483,713.
* **Where nodes fall short of independence (measured):** only in the last few "hands". Below that, the three 11-plane nodes
  match independent planes to within about 7% (ratios 0.95 to 1.07).
* **Staggers and nodes within nodes (measured + proved):** inner two-state nodes made of planes from different nodes
  exist inside coupled clocks (5 planes at minimum without plane 7). A nesting law decides whether an outer node's
  two states land on both inner states or on one.
* **Complete search to 6 planes (v1.3.1, E30):** an uncapped search of all 145,498 sub-rosters of up to 6 planes
  confirms the 5-plane count and finds 94 six-plane inner nodes, 47 of them new minimal ones, all mixing nodes, with
  periods from 1,296 to 20,736. Plane 17 sits in two nodes; its two copies have identical Hits and opposite class signs.

Module `lab/nodes.py`; scripts `e24_persistence.py` … `e30_inner_without_7_full.py`; node data in `data/node_certificates/`.

## v1.3.4–v1.3.5 (2026-12-04): Part 1 complete

Part 1 now holds Phases 1–4 only. The Phase 5 design draft (`PHASE5_DRAFT.md` and `experiments/p5_write_law_explore.py`),
which v1.3.2–v1.3.3 carried here, is in part 2 with the rest of Phase 5, unchanged. v1.3.5 corrects wording only: the 7% statement of Phase 4 now
names the 11-plane nodes it was measured on, and two places that said "your" or "my" now name the person.

**About the DOI.** 10.5281/zenodo.24737534 is the concept DOI and always resolves to the newest version. Each version
also has its own record number.

## Run it

```
pip install numpy matplotlib sympy
python run_all.py --quick     # about a minute
python run_all.py             # published settings, about an hour on 14 cores (Phase 3 sieve to 10^6 ~20 min)
```
Every experiment writes `results/<ID>.json` with its script hash, versions, parameters, the PASS/FAIL verdict for
each prediction, and the raw numbers. `charts/` is redrawn from those files. `tests/test_core.py` checks every fast
method against brute force.

| Experiment | Script | Question |
|---|---|---|
| E1 | `experiments/e1_dial_landscape.py` | The combination lock: N over every dial setting (pairs, triples, the 11-plane cores) |
| E2 | `experiments/e2_why_three.py` | Which Hit moduli give the half-turn symmetry; how far Theorem 2 reaches |
| E3, E5 | `experiments/e3_gears_and_fourier.py` | Gear law between bases; dial landscapes as FFT cross-correlations |
| E4 | `experiments/e4_astronomical.py` | 1024-bit planes: addressing, CRT lock solving, Monte Carlo with error bars |
| E6, E7 | `experiments/e6_noise_probe.py` | Deterministic-noise probe; digit matches forward and reverse |
| E8 | `experiments/e8_quantum_stage.py` | QFT circuit simulation, amplitude estimation vs Monte Carlo, OpenQASM export |

## What is and is not claimed

Everything stated as PASS is either proved (the proofs are short and given in RESULTS.md) or an exact computation in
the stated range. Ranges are finite. "No pair other than (7, 19) is two-state" is verified below 10^6 (Phase 3), not proved. Shared
structure is called classical where it is: Midy's theorem, the generalized CRT, primitive roots, and amplitude
estimation (Brassard, Hoyer, Mosca, Tapp 2002). No quantum advantage is claimed.

## Data

Results and charts are mirrored on Hugging Face:
[LightSoldier7/rotational-relationship-lab](https://huggingface.co/datasets/LightSoldier7/rotational-relationship-lab).
A readable summary is at [chilzer.com/lab](https://chilzer.com/lab).

## Contributions and AI credit

Full statement: [CONTRIBUTIONS.md](CONTRIBUTIONS.md).

The research direction, the plane/Hit/dial concepts and the "combination lock" and "deterministic noise" ideas are the
author's. The conversation that set the direction was held with ChatGPT. Code, experiments and these documents were
prepared with Anthropic's Claude. Independent review of the proofs and code is invited.

Cite as: Chilzer, T. M., Jr. (2026). *Rotational Relationship Lab, part 1: Phases 1–4*. Zenodo. https://doi.org/10.5281/zenodo.24737534
(this DOI always resolves to the latest version).

License: text CC BY 4.0; code MIT.

## Home

The home of this work is the **Chilzer Quantum Labs™** at <https://quantum.chilzer.com>: every part of the lab, the Library of DOIs, the Chilzer QPU Doctor and the Board. Also: <https://chilzer.com> · Hugging Face <https://huggingface.co/LightSoldier7> · GitHub <https://github.com/tchilzer2>


## Trademarks

CHILZER Laboratories™ and the CHILZER Laboratories logo, Chilzer Labs™, Chilzer Quantum Labs™ and the Chilzer Quantum Labs logo, Chilzer State Engine™, Chilzer QPU Doctor™ and the Chilzer QPU Doctor logo, Chilzer AI™, Chilzer Autonomous Mobile Intelligence™, CAMI³™, the CAMI Coin logo, Context Attention Management Integrations™, Chilzer Cycles™, Rotational Relationship Lab™, Project White Hole™, LightSoldier7™ and the slogan Deciding Our Intent™ are trademarks of Thomas Michael Chilzer Jr. The licenses do not grant any right to use these names; see [TRADEMARKS.md](TRADEMARKS.md).
