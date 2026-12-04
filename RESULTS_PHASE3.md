# Phase 3 results (run of 2026-12-02): re-analysis, open questions, the quantum comparison, and engine parts

Author: Thomas Michael Chilzer Jr. (research direction; asked for this re-analysis). Code, predictions, proofs and
analysis: Claude (Anthropic, Claude Opus 5.5), AI contributor. The direction comes from the conversation with ChatGPT
("Patch") in `docs/origin.md`. ChatGPT's later review of this repository (shared by the author) flagged several items
that are fixed below. See CONTRIBUTIONS.md.

Predictions were committed before each group of runs (`PREDICTIONS_PHASE3.md`; the git history shows the order).
Of 19 predictions with a pass/fail criterion, **16 passed and 3 failed** (E13b, E16, and one part of E20b). The failures are kept and
explained. Several passes are proved statements that could only have failed through a bug. The informative
results are marked as such.

---

## The relationship map (what Phase 3 adds to the engine)

The goal from the conversation was a relationship engine in which enormous cycles are *inputs*, never listed out,
and that can "characterize the entire landscape of combinations, especially when the periods become astronomical".
Phase 3 produced five connected parts:

1. **Reduction.** Primes that divide only one plane's period drop out exactly. Planes interact only through the
   prime-power "gears" they share (E13).
2. **Resonance law.** A dial landscape is the sum of the planes' own frequency spectra over the frequency combinations
   that add up to a whole turn. Flatness, interaction order and spread all follow from it (E14, E15, E19).
3. **Arithmetic invariants.** What remains after the reduction is each plane's Hit histogram on the shared gears.
   Mod 2 that histogram is a class number (E18). So the landscape of the twelve 1024-bit planes is known exactly
   without sampling (E18b).
4. **Compiler.** A relationship described in these terms compiles to a complete quantum program, and the emitted
   program reproduces the exact theory when executed gate by gate (E21).
5. **Discovery engine v0.** Hypotheses become predicates, and the results go into a ledger with positive, negative
   and inconclusive outcomes, tested on held-out ranges. The engine re-found three class-number relations blind (E23).

The quantum comparison (E22) uses parts 3 and 4 together. It shows where quantum estimation does help (against sampling)
and where it does not (against the algebra).

---

## 1. Private-prime reduction (E13, `results/E13_reduction.json`)

*Proved; exact on 2,000 random rosters.* For a roster with dials o,
N(o) = Σ_{y ∈ Z_S} ∏_i A_i((y + o_i) mod s_i), where s_i is the part of plane i's period built from primes that divide
another period, S = lcm(s_i), and A_i(c) counts plane i's Hits at ticks ≡ c (mod s_i).
Proof: write T = S·∏P_i with P_i = m_i/s_i (pairwise coprime, coprime to S). By the CRT a tick is (y, z_1, …, z_k), plane i
sees only (y mod s_i, z_i), and summing its Hits over z_i gives A_i. ∎
Checked against brute force (1,824 rosters) and CRT (176), with 1 to 5 planes, any bases (1,573 with mixed bases),
reverse directions (1,615) and planes that are not full reptend (1,793).

**E13b failed.** I predicted at least a 100x speedup on the 11-plane cores. It was slower (0.001x to 0.13x). The cores were
built from primes whose periods are mostly shared factors, so S is nearly the whole joint period. The reduction pays
off when planes carry large private primes, which is the astronomical case (section 4).

## 2. The resonance law (E14, `results/E14_resonance.json`)

*Proved; checked to 4e-16 on 180 full dial landscapes* (pairs and triples, mixed bases and directions).
The Fourier coefficient of the landscape at frequencies (f_1 … f_k) is T·∏Ĥ_i(f_i) when Σ f_i/m_i is an integer, and 0
otherwise. The half-turn makes Ĥ_i vanish at odd f. Consequences:

* **Flatness:** a landscape is flat exactly when no resonant combination has nonzero amplitude.
* **Variance by interaction order** is computed exactly by a short recursion over Z_S (checked against direct
  enumeration to 6e-16). In 1,771 triples below 300, 452 have a genuinely three-way part. All of these share a prime
  across the three periods, always 2 and in 85 cases an odd prime too. Triples with pairwise coprime half-periods have
  none (490 of 490). **C5 from Phase 2 is answered:** "all pairs flat but the triple not" cannot happen when pair
  flatness comes from coprime half-periods, which by section 3 is the only way it happens in range.
* **The √8 of B3 is derived.** By Parseval, Σ_{f≠0}|Ĥ(f)|² = ρ(1−ρ) = 2/9, spread over the m/2 even frequencies. Two
  unrelated Hit sets give Var ≈ 8m/81 and mean m/9, so CV ≈ √(8/m). B3 measured a median of 2.8283; √8 = 2.8284.

## 3. Pairs: flat exactly when coprime, and two-state almost never (E15, E16)

* **E15 (exact in range).** For all 29,500 base-10 full-reptend primes below 10^6, the Hit histogram mod ℓ is
  non-uniform for every prime ℓ dividing (p−1)/2. By the resonance law (take f_p = m_p/ℓ, f_q = −m_q/ℓ), this gives
  **a pair's landscape is flat ⇔ gcd(m_p/2, m_q/2) = 1, for all 435,110,250 pairs below 10^6**. Phase 2 had 2,000.
* **E16 (exact in range; the prediction failed).** N = 2 forces each plane to have a residue class mod g = gcd(m_p, m_q)
  holding 1 or 2 Hits. This exact sieve leaves 49,056 of the 435 million pairs. Their exact landscapes show that **the only
  pair below 10^6 that is two-state at some dial is (7, 19)** (relative dial 1: ticks 5 and 14 of 18). I predicted
  none, so the prediction fails. Plane 7 is two-state on its own ({2, 5}), and (7, 19) extends it, the same exception
  that Conjecture 14.3 of the earlier work makes.
* **Why only small cosets can hold 1 or 2 Hits.** Measured: the largest such coset is at most 0.77·√p·ln p (p = 29)
  and the ratio falls with p. This is consistent with Pólya–Vinogradov equidistribution of Hits in cosets. A proof
  of the pair statement for all p would need explicit constants. It is not given here.

## 4. Astronomical planes, exactly (E18b) and the class-number identity (E18a)

* **E18a (exact on 1,818 primes, held-out tested; a proof is not given here).** For base-10 full-reptend p ≡ 1 (mod 4),
  Hits on even ticks minus Hits on odd ticks = **−(3/p)·h(−3p)**, where (3/p) is the Legendre symbol and h the class
  number. The sign depends only on p mod 12. The relation was fitted on p < 50,000 and held for all 844 primes from
  50,000 to 100,000, and for five more primes up to 10^7 (E22). For p ≡ 3 (mod 4) the difference is 0 (proved: the
  half-turn is an odd shift and preserves Hits). This sits in the family of classical evaluations of Legendre-symbol
  sums (Berndt and others), and I expect it follows from them. It is not claimed as new.
* **E18b (proved).** All twelve 1024-bit planes of E4 have p ≡ 3 (mod 4) and share only the prime 2. By the reduction
  their entire dial landscape depends on the dials mod 2. By the half-turn every A_i(0) = A_i(1). So **the landscape is
  exactly flat**, a stronger statement than predicted. Every Hit count is exact ((p−1)/3 + 2/3 for these p), so the joint count at
  any dials is known exactly (a 3,688-digit integer), and the four-plane density is exactly 1/81 + 9.6·10^-310. Both E12
  intervals contain it. Phase 1's "slightly above 1/81" was sampling noise around this exact value.
* **What this means for "astronomical landscapes".** At any size, the landscape is fixed by the Hit histograms on the
  shared gears. For p ≡ 3 (mod 4) planes sharing only 2 it is flat. For p ≡ 1 (mod 4) planes it carries ripples set by
  class numbers of discriminants of the size of p. Those are exactly computable for moderate p but hard for 1024-bit
  p. That is the problem taken to the quantum comparison.

## 5. Cores and triples (E17, `results/E17_cores_triples.json`)

* **Exact core statistics (E17a passed).** Exact mean and variance (from autocorrelations over the joint period):
  7-core CV 2.56, 17-core 1.25, 23-core 0.70.
  * **Why the 7-core is skewed:** N is never negative while its standard deviation is 2.56 times its mean, so most of
    the mass must sit at 0. With 100,000 samples, 67% of dial settings close the lock (Phase 1 said 60% from 300).
  * **Local obstruction:** for 56% of the closed settings, one shared prime alone forces N = 0. For the 17- and
    23-cores no closed setting is explained by a single prime.
* **Zero dial:** the zero-dial value (N = 2) sits at the 71st (7-core), 25th (17-core) and 25th (23-core) percentile.
  It is ordinary, as Phase 1 said, now with tighter numbers.
* **Two-state triples below 1,000 (exact).** There are 17 (list in the record). 95% of the 32,509 triples were ruled out
  exactly, without computing their landscapes: N = 2 needs a class with 1 or 2 Hits in every plane.
* **Every two-state triple below 300 extends to a two-state 4-plane roster**, with 4 to 12 choices of fourth plane among
  the 57 tried (plane 7 works in every case).

## 6. (p, b) families and the Artin probe (E19, E20)

* **Identical periods couple most (E19, measured).**
  * **Identical periods:** planes from different (p, b) with the same period have dial landscapes 3.6 times more
    spread (median CV) than different-period pairs with the same shared factor (498 and 428 pairs). Their CV·√m is
    2.845, against √8.
  * **One law for the whole family:** for pairs whose periods divide one another, CV·√m follows √8 divided by √(period
    ratio) (2.01, 1.65, 1.43, 1.26 at ratios 2 to 5).
  * **Ranking:** identical periods > same prime with different bases > different primes with shared factors >
    coprime half-periods (flat).

  This answers the conversation's closing question ("same prime, different bases versus same base, different
  primes") with a single law.
* **Artin probe (E20a passed; evidence, not proof).** Up to 10^7, 248,881 of 664,579 primes have 10 as a primitive
  root: share 0.37449, against Artin's constant 0.37396 (relative difference 0.14%, about one binomial standard deviation).
  Artin's conjecture remains open (proved under GRH by Hooley). Computation cannot settle it.
* **The 0–9 language across scales (proved).** Because a full-reptend cycle visits every remainder once, each digit
  occurs within 1 of (p−1)/10 times, and the Hit count is exactly (p−1)/3 (p ≡ 1 mod 3) or (p−1)/3 + 2/3
  (p ≡ 2 mod 3), at every scale. **One part of E20b failed:** Claude's stated formula for that Hit offset was garbled, and
  the correct rule is the one given here.

## 7. Experiment E: the quantum comparison (E21, E22)

* **Compiler (E21 passed).** `lab/qcompile.py` compiles a relationship to a complete OpenQASM 2.0 program:
  * state preparation;
  * a truth-table oracle built from Toffoli ladders;
  * the Grover iterate;
  * phase estimation and measurement.

  The simulator executes the emitted text gate by gate. Five programs (planes 17 and 257, "Hit", "Hit on an even
  tick", and the two-plane relationship (17, 257) at dials (0, 5)) reproduce the exact amplitude-estimation
  distribution to 2e-14. They range up to 19 qubits and 22,614 gates (files `results/qrre_*.qasm`). This answers
  ChatGPT's review: the Phase 1 `qft_roster.qasm` had no state preparation or oracle. It is kept for the record, and
  the new files are complete.
* **Comparison (E22 passed).** The quantity is a plane's even/odd Hit difference δ(p), i.e. its Hit histogram on the
  shared gear 2. This is what remains hard after the reductions.
  * **Classical, measured:** enumeration and the character-sum class number both grow like p (exponents 0.95 and 1.06).
  * **Quantum estimation, computed:** amplitude estimation needs about √p oracle calls for 10% accuracy (exponent 0.50),
    against p for Monte Carlo (0.99). Exact recovery needs about p calls, no better than enumeration. Each call is a
    reversible modular exponentiation, of order n³ gates.
  * **Classical algebra, cited:** since δ(p) = −(3/p)h(−3p), class-number algorithms do better (Shanks, about |D|^(1/4);
    Hafner–McCurley, subexponential).
  * **Verdict:** generic quantum estimation beats sampling but not the algebra. **No quantum advantage is claimed.**
    For this quantity the place where quantum computers are known to help is algebraic: polynomial-time quantum
    algorithms for class groups (Hallgren 2005; Biasse–Song 2016). Those are cited, not implemented.
  * The cost chart is uneven at small p because δ itself is small there.

## 8. Discovery engine v0 (E23, `results/E23_ledger.jsonl`)

The engine fitted small-rational relations between five per-plane quantities and a library of invariants, in each
residue class mod 24, on p < 50,000. It kept only relations exact on every training prime, then tested them on
50,000 ≤ p < 100,000 (3,616 planes in all).

* **Round 1:**
  * it re-found E18 (δ = ∓h(−3p) by class) and D4 of Phase 2 (alternating digit sum = −22·h(−p) for p ≡ 3 mod 4);
  * it found that every plane's Hits split exactly in half by class bit, a consequence of the half-turn (E2);
  * it re-found the Hit-count rule;
  * it reported a **negative** for the alternating remainder sum (no two-term relation).
* **Round 2** was generated from that negative by adding products of invariants. It found the alternating remainder
  sum = −p·h(−p) for p ≡ 3 (mod 4), which is Dirichlet's classical class-number formula.
* All 44 positive entries held on every held-out prime. Roster predicates: "flat ⇔ coprime half-periods" positive;
  "flat ⇔ gcd of periods = 2" positive (an equivalent form); "flat ⇔ different 2-adic valuations" negative
  (counterexample (7, 23)).
* Everything the engine found this round is classical or follows from earlier sections. That is the right first test:
  it shows the loop re-finds known laws without being told them, and records failures as failures.

---

## Re-evaluation of everything before Phase 3

| Item | Verdict | Note |
|---|---|---|
| Full rerun of `run_all.py` in a clean clone | **Confirmed** | Every exact result identical. Script hashes differ only by line endings (git). E4's *sampled* numbers differ (coverage 0.952 vs 0.954): the original run drew its random planes from the same generator the sampling used, and later runs load the saved planes. The statistical conclusions are unchanged. |
| Phase 1, 1a: "no pair reaches two states at any dial" | **Corrected** | False for (7, 19) at relative dial 1. Phase 1 recorded each pair's *minimum* over dials, and (7, 19)'s minimum is 0. Corrected statement: apart from (7, 19), no pair below 10^6 is two-state at any dial (section 3). |
| Phase 1, 1a: "these are all of the triples below 300 that reach N = 2" | **Corrected** | Same cause. There are 7, not 4: add (17, 29, 113), (17, 97, 193), (19, 61, 181). Each also has a dial that closes the lock. Below 1,000 there are 17 (section 5). |
| E1 core percentiles (300 samples) | Confirmed, sharpened | Exact moments and 100,000 samples (section 5). |
| E1/B1 "56% of pairs flat" and "flat ⇔ coprime" | Explained, extended | Proved by resonance plus E15, for all pairs below 10^6. |
| E4 four-plane density "slightly above 1/81" | **Closed** | The exact value is 1/81 + 10^-309 (section 4). |
| E6/D5 excess | Confirmed (Phase 2) | Pairs share planes, so the shares are not independent trials (as stated). |
| B3 √8 | Explained | Derived (section 2). |
| A1, about 3 evaluations per plane | Explained | With S = 2, each plane's Hits are equally split by parity (section 4), so a compatible Hit takes about 3 tries. |
| C5 | Answered | Section 2. |
| C6 (12 rosters per size), D6 (25 pairs) | Still small | Not extended. They remain exploratory. |
| E8 amplitude estimation used the formula, not a circuit | Superseded | E21 executes complete circuits. |
| README "55 QFT gates" | **Fixed** | The circuit has 60 gates (10 H, 45 controlled phase, 5 swap). Thanks to ChatGPT's review. |
| PREDICTIONS.md defines the deviation as d − 4.5; the code uses 2d − 9 | **Noted** | Same signal scaled by 2. Silence and percentiles are unchanged. A note was added. The original text is kept. |
| Two Zenodo numbers | **Explained** | 10.5281/zenodo.24737534 is the concept DOI (always the newest version). Record numbers such as 24737933 are individual versions. |

## Open after Phase 3

1. A proof of the pair statement (section 3) with explicit equidistribution constants.
2. A proof of the E18 identity (expected from classical Legendre-sum evaluations).
3. Astronomical landscapes of p ≡ 1 (mod 4) planes, whose ripples are class numbers of 1024-bit discriminants. This
   is the concrete place where a quantum algorithm (class groups) could matter.
4. Higher shared gears (mod 3, mod 4, …): the histograms there involve cubic and quartic character sums. The
   discovery engine's next library should include them.
5. Hardware: the compiled programs are complete and small enough (13 to 19 qubits) for a real device run.
