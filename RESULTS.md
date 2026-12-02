# Results (run of 2026-12-01)

Author: Thomas Michael Chilzer Jr. Code, predictions, proofs and analysis: Claude (Anthropic, Claude Opus 5.5), AI
contributor. See CONTRIBUTIONS.md.

Each section gives the statement, its status (**proved**, **exact computation in range**, or **exploratory**),
the numbers, the record file in `results/`, and what would overturn it. Definitions are in README.md; the
predictions were fixed beforehand in PREDICTIONS.md. Sections run from most to least informative.

---

## 1. The combination lock: turning the dials (E1, `results/E1_dial_landscape.json`)

### 1a. Three planes can make a two-state lock. Pairs cannot (in range).
*Exact computation in range.*

With zero dials, the earlier work found no two-state roster with fewer than 4 planes (other than {7}). With dials:

| Roster | Dials | Period T | Joint ticks |
|---|---|---|---|
| 17, 19, 97 | 0, 0, 12 | 288 | 96, 240 |
| 19, 109, 181 | 0, 3, 4 | 540 | 47, 317 |
| 61, 109, 181 | 0, 5, 50 | 540 | 99, 369 |
| 97, 193, 257 | 0, 25, 1 | 768 | 355, 739 |

These are all of the triples of full-reptend primes 11 ≤ p < 300 (1,540 triples, every dial setting, exact) that
reach N = 2. Check by hand for (17, 19, 97) with dials (0, 0, 12): at tick 96 the remainders are 1, 11, 50 and the
readings 18, 30, 147 are all divisible by 3. At tick 240 = 96 + 144 = 96 + T/2 they are 1, 11, 47 with readings 18,
30, 144. Only plane 97's class bit changes, as Theorem 2 predicts (v2(96) = 5 = v2(288)).

For **pairs** the smallest N over all dial settings is **4** (at (7, 61) and (17, 97)), across all 15,225 pairs of
full-reptend primes below 3,000. One pair, (7, 19), can be closed completely (N = 0 at relative dial 2).
*Conjecture (extended from 14.3): no pair of planes is two-state at any dial setting.* It would be overturned by
a single pair with min N = 2.

> **Correction (Phase 3):** both statements above are wrong as worded. Phase 1 recorded each roster's *minimum* over all dials, so
> a roster whose landscape takes the value 2 but also 0 was missed. (7, 19) is two-state at relative dial 1 (ticks 5
> and 14). It extends the single two-state plane 7, the same exception as Conjecture 14.3. Below 300 there are 7 two-state
> triples, not 4: add (17, 29, 113), (17, 97, 193), (19, 61, 181). Phase 3 (RESULTS_PHASE3.md, sections 3 and 5) checks
> every dial correctly: apart from (7, 19), no pair below 10^6 is two-state, and there are 17 two-state triples below 1,000.

### 1b. The dial average is exactly the independence estimate.
*Proved, and checked exactly (rational arithmetic) on all 15,225 pairs and 1,540 triples.*

Proof. Sum N over all dial vectors o ∈ Z_{m_1} × … × Z_{m_k}:
Σ_o N(o) = Σ_{t mod T} Σ_o ∏_i H_i(t + o_i) = T · ∏_i h_i, because for each t the inner sum factors and each
factor counts the h_i Hits of plane i. Dividing by ∏ m_i gives the average T · ∏ (h_i / m_i). ∎

So the earlier open question ("why are joint counts so far below the independence estimate?") becomes a
question about the *shape* of the dial landscape. For the recorded cores (300 random dial settings each, exact N for
each):

| Core | N at zero dial | Estimate = exact dial mean | Sample mean | Sample median | Share of dials with N = 0 | Zero dial's percentile |
|---|---|---|---|---|---|---|
| 7-based | 2 | 5.76 | 6.81 | 0 | 60% | 64% at or below |
| 17-based | 2 | 70.92 | 65.85 | 40 | 26% | 26% |
| 23-based | 2 | 6.26 | 6.51 | 6 | 9% | 24% |

The landscapes are strongly skewed: a few dial settings carry most of the joint Hits. A zero-dial value of 2 is
ordinary within them, not extreme. This is a measurement on 300 samples per core (percentiles carry sampling error
of a few points). It does not explain *why* the landscapes are this skewed.

Pairs: 56% of pair landscapes are completely flat (every dial gives the same N). Among non-flat ones the zero dial is
the minimum 33% of the time and the maximum 27% of the time. Triples below 300: the zero dial is below the
landscape median 43% of the time. The zero dial is not systematically low.

### 1c. Turning a dial half a period changes nothing, and N is always even.
*Proved.* For a plane with even period m, b^(m/2) ≡ −1 (mod p) (the only element of order 2), so the remainder
r becomes p − r. The readings p + r and 2p − r sum to 3p, so one is divisible by 3 exactly when the other is: the
Hit set is invariant under a half-turn, and each dial really lives on Z_{m/2}. Evenness of N is Theorem 2 of the
earlier work, which allows any fixed dials. Both were checked on every landscape computed (PASS).

## 2. Why 3 (E2, `results/E2_why_three.json`)

*Proved; checked on 872 planes (primes 5 < p < 400, bases 2 to 20, even period) for each h.*

Claim: the Hit set {t : h | p + r(t)} survives the half-turn for every plane only when h = 3.
Proof. If h | p + r and h | 2p − r then h | 3p; with p prime and larger than h this forces h | 3. So for h ≠ 1, 3 a
Hit at t is never a Hit at t + m/2, and the Hit set is invariant only when it is empty. ∎
Measured: h = 3: 872 of 872 invariant. For h = 2 and 4 to 12, 0% to 7%. Those few are the planes with no Hits at all.

The class bit uses 6 = 2·3 for the same reason: the two quotients (p + r)/3 and (2p − r)/3 sum to p, which is odd, so
exactly one of them is even. The numbers 3 and 6 are where the half-turn symmetry lives.

**Theorem 2 extended.** *Proved* (the earlier proof only uses the half-turn on planes of maximal 2-adic
valuation): for any roster of planes (p, b) with any bases, any dials, any mix of forward and reverse directions, and
at least one even period, every joint tick t has the partner t + T/2. The class bits that flip are exactly the planes
with v2(m) = v2(T). Checked on 20,000 random rosters (1 to 4 planes; 14,170 of them contain a plane that is
**not** full reptend; 18,558 nonempty): no counterexample, and the flip rule held every time.

**Where it stops (predicted and found).** If every period is odd, single-state rosters exist. For example base 2
mod 7 (period 3) has the single Hit at remainder 2 (7 + 2 = 9). Two-plane examples are listed in the JSON. For any
modulus other than 3 single-state planes exist even with even periods: for example h = 2, p = 11; h = 9, p = 7 (the
earlier "Explorer-nine" predicate, 7 + 2 = 9).

## 3. Deterministic noise: the user's idea (E6, `results/E6_noise_probe.json`)

The saved thought: *"Since noise is used in systems as a control to glean specific information, I'll treat
statistical outcomes as noise through a deterministic process."* Implementation: plane p's noise signal is its digit
deviation D_p(t) = 2·digit − 9. It probes plane q through C(k) = Σ over one joint period of D_p(t)·D_q(t + k).
Three records are kept, as planned in the conversation: digits, deviations, probe output.

**Silence theorem.** *Proved; exact on all 946 pairs of full-reptend primes below 700.* If v2(p − 1) ≠ v2(q − 1)
then C(k) = 0 for **every** lag k.
Proof. By Midy's half-turn the digit at t + m/2 is 9 minus the digit at t, so D_p(t + m_p/2) = −D_p(t). Each pair of
residues (a mod m_p, b mod m_q) with b − a ≡ k (mod g), g = gcd(m_p, m_q), meets at exactly one tick of the
joint period, so C(k) = Σ_c A_c B_{c+k} with A, B the sums of D over residue classes mod g. Say v2(m_p) > v2(m_q).
Then g divides m_p/2, so t and t + m_p/2 fall in the same class and cancel: every A_c = 0. ∎
Measured: 648 of 648 unequal-valuation pairs silent; 298 of 298 equal-valuation pairs not silent.

**Is the probe stronger than noise?** *Exploratory.* For 60 equal-valuation pairs, the largest |C(k)| was compared
with 200 controls in which plane q's digits were shuffled. Against plain shuffles the real probe's median
percentile is 92.5% (43% of pairs above the 95th percentile). A plain shuffle destroys Midy's symmetry, so the fairer
control shuffles half the period and keeps the symmetry. Against it the median percentile is 74.5% (28% of pairs
above the 95th; chance would give 5%). There is some structure beyond the symmetry, but it is modest, and
this is a measurement on 60 pairs, not a law.

## 4. Same prime, different base: gears (E3, `results/E3_gears_and_fourier.json`)

*Proved (one line); checked on 2,517 base pairs, primes below 2,000.* If b1 and b2 are both primitive roots mod p
and b2 ≡ b1^k, then b2^t = b1^(kt): plane (p, b2) is plane (p, b1) read at k times the speed. The Hit remainders
{r : 3 | p + r} do not involve the base at all. Changing the base never changes *which* remainders Hit, only the order
in which the wheel shows them. Base 100 is base 10 at gear 2: ord_p(100) = (p − 1)/2 for all 116 full-reptend primes
below 2,000. This answers Patch's closing question in part: **same prime with different bases** couples planes far more tightly
than **same base with different primes**. Median coefficient of variation of the dial landscape is 0.089 against
0.0 (consecutive full-reptend pairs, mostly flat landscapes). The lowest dial gives 72% of the mean against 100%.

## 5. One FFT gives every dial (E5, same file)

*Proved and checked.* For a pair, N(k) = Σ_c A_c B_{c+k} over Z_g, the cyclic cross-correlation of the two Hit
histograms. So one FFT of length g = gcd(m_p, m_q) maps the whole pair landscape. It agrees exactly with integer
arithmetic on every tested pair (for (46171, 30781), 15,390 dial settings in 7 ms). Triples use the same idea after
an exact CRT merge of the first two planes. This Fourier structure is what a quantum Fourier transform would expose
(Section 7). Classically it is already cheap.

## 6. Astronomical periods (E4, `results/E4_astronomical.json`)

Planes: 12 primes of 1024 bits with p − 1 = 2·(known primes), so the order of 10 is certified as p − 1. The primes
pass sympy's BPSW test plus 20 Miller–Rabin rounds: they are probable primes, as is standard at this size.

* **Direct addressing** (*measured*). The remainder and digit at any position cost one modular power: 4 µs at
  position 10^3, 61 µs at 10^12, 1.2 ms at 10^200, 2.0 ms at p − 2 (the end of a period of about 10^308). Walking the
  cycle step by step costs 0.21 s per million positions, so reaching 10^200 that way is out of the question.
* **The synchronized lock** (*exact, verified*). Zero dials, every plane must Hit at the same tick. The generalized
  CRT picks, plane by plane, a Hit phase compatible with the solution so far and merges it. For all 12 planes (joint
  period 3,693 digits long) it needed 29 plane evaluations and 0.06 s. Every returned tick was re-checked by direct
  exponentiation in every plane. Blind search (random ticks until all planes Hit) needed 135 tries at 3 planes and
  11,275 tries (265 s) at 8, growing like 3^k. It was not run beyond 8 planes.
* **Error bars that hold** (*measured*). On 1,000 random rosters with exactly known N (2 to 3 planes below 400),
  Wilson 95% intervals from 2,000 samples covered the true density 95.2% of the time.
* **Density of astronomical rosters** (*exploratory*). With 20,000 samples: 1 plane 0.3354, 2 planes 0.1118,
  3 planes 0.0389, 4 planes 0.0145 (95% interval 0.0128 to 0.0162). The naive prediction (1/3)^k fits 1 to 3 planes.
  At 4 planes the interval sits just above (1/3)^4 = 0.0123. That prediction ignores that all these periods share the
  factor 2 (Hits split unevenly between even and odd ticks). One interval in four missing at the 95% level is not
  strong evidence either way. It is recorded as an open point, not a finding.
  *Closed in Phase 3:* the exact four-plane density is 1/81 + 10^-309 (RESULTS_PHASE3.md section 4). The value above was sampling noise.
* **Reproducibility note.** The 12 planes are fixed in `results/E4_planes_1024_12.json` and re-certified on every
  run (primality of p and of every factor of p − 1, order of 10 equal to p − 1). The first version of the generator
  drew from sympy's unseeded random source, so regenerating from scratch gives different (equally valid) planes. The
  generator is now seeded. A first 1024-bit run also stopped on an assertion that every pair of periods shares only
  the factor 2; the solver was made general (compatible residue class mod the gcd) before the recorded run.

The criterion for E4a was corrected after the first (256-bit) run. The first automatic check asked for nearly
constant time, but PREDICTIONS.md states "polynomial in log n". Both are recorded here: by the first check the
time from 10^3 to 10^200 grew about 120-fold, which is log-like, and enumeration grows a millionfold over the same
kind of range.

## 7. Quantum stage (E8, `results/E8_quantum_stage.json`, `results/qft_roster.qasm`)

*Simulation only.* A 10-qubit QFT circuit (60 gates: 10 Hadamards, 45 controlled phases, 5 swaps; "55" in the first version was a counting slip), applied gate by gate to
the normalized joint-Hit state of (7, 19, 23) (T = 198, J has 16 ticks), matches the classical DFT power spectrum to
1.5e-16. The strongest outcomes (0, 341, 683, …) sit near multiples of 1024/3, because every joint tick of this roster is
≡ 2 (mod 3), which is inherited from plane 7, whose Hits are ticks 2 and 5. This is the same truncated-period peak
structure as in Shor's algorithm.

Amplitude estimation of the joint-Hit density a = 16/198 (exact output distribution of the canonical algorithm):
4,095 oracle calls give a 90th-percentile error of 3.4e-4, while Monte Carlo needs 524,288 samples for 6.3e-4. The
simulated curve is uneven because the exact density lines up differently with the estimator's grid at each size.
The textbook bound (shown in the chart) holds with probability at least 8/π² ≈ 0.81, so a 90th percentile can sit
above it. Overall this is the textbook quadratic query advantage. It ignores state preparation and oracle cost, it is not a hardware
result, and for rosters of this size exact CRT counting gives N directly. **No quantum advantage is claimed.** Where
a quantum method could matter is the open question the lab is built to test: density questions about astronomical
rosters, where exact counting is out of reach and Monte Carlo is the classical baseline (Section 6).

## 8. Digit matches (E7, inside `results/E6_noise_probe.json`)

*Proved by the averaging argument of 1b.* Averaged over all relative offsets, the number of matching digits between
two planes equals T · Σ_d n_p(d) n_q(d) / (m_p m_q), forward or reverse (exact on 435 pairs). Single offsets range
from 0% to 22% matches. Nothing beyond the averaging law was found here. It is listed last for that reason.

---

## Open questions this lab can test next

1. Prove or break the pair statement in 1a (no two-state pair at any dial). The pair formula N(k) = Σ A_c B_{c+k}
   reduces it to a bound on cross-correlations of Hit histograms.
2. Why are the core dial landscapes so skewed (7-based: median 0, mean 5.8)?
3. Is the modest excess in the noise probe (Section 3) explained by a second symmetry?
4. Exact dial maps for 4-plane rosters: does every two-state triple extend?
5. Hardware stage: run `qft_roster.qasm` and an amplitude-estimation circuit on a real device, and compare with the
   classical baseline above.
