# Phase 2 results (run of 2026-12-02): experiments A to D

Author: Thomas Michael Chilzer Jr. (supplied the Phase 2 experiment list). Code, predictions, proofs and analysis: Claude (Anthropic,
Claude Opus 5.5), AI contributor. See CONTRIBUTIONS.md. Predictions were committed before each run, in PREDICTIONS_PHASE2.md
(see the git history). Experiment E (quantum comparison) has **not** been run.

Every stated PASS/FAIL prediction passed (14 in all). That should be read with care: several are proved, so they could
only fail through a bug. The informative items are marked.

## 1. The noise probe measures class numbers (D, `results/E10_controls.json`)

* **Filter law (proved).** Since the digit is (10 r_t - r_{t+1})/p, the DFT of D = 2*digit - 9 is the DFT of the
  remainders times 2(10 - w^j)/p at every nonzero frequency j. The digit probe carries nothing the remainder cycle does
  not. Checked to 1e-15.
* **Class numbers (proved; the formula for one plane is Girstmair's classical class-number formula).** For full-reptend
  p = 3 mod 4, p > 7, the sum of D over even ticks minus odd ticks is -22 h(-p). So for two such planes whose periods
  share only the factor 2, the probe is C(0) = 242 h(-p) h(-q). Exact for 21 primes and 171 pairs below 700.
* **Where the E6 excess comes from (measured; was open question 3 of Phase 1).** Over all 298 equal-valuation pairs
  below 700, 22.8% exceed the 95th percentile of the Midy-preserving control. Split by the shared factor g of the two
  periods: 34.8% for g = 2 (184 pairs), 3.5% for g > 2 (114 pairs; 5% expected). So the excess sits in the g = 2 pairs,
  which is where the class-number formula applies. Pairs share planes, so these shares are not independent trials.
* **Two more silences (proved).** A probe odd under the half-turn on p, against a probe even on q, is zero at every lag
  whenever v2(m_p) >= v2(m_q) (2,488 checks; the other case is nonzero in 1,000 of 1,296). The class-sign probe
  (+1/-1 by class bit on Hits) is silent whenever the valuations differ (648 pairs).
* **Gear rank (exploratory).** In 25 pairs with at least 8 distinct gear changes, the base-10 reading ranks at 0.56 on
  average among them (0.5 = no preference).

## 2. Mixed bases (B, `results/E11_mixed_base.json`)

* **Flat exactly when coprime (one direction proved, the other verified).** For all 6,670 full-reptend pairs below 2,000,
  base 10, the dial landscape is flat exactly when gcd(m_p/2, m_q/2) = 1: 3,727 flat, no exception. This also answers
  Phase 1's remark that 56% of pairs are flat.
* **Gear duality (proved).** N_k(d) = N_{1/k}(-d/k): reading gear k and gear 1/k give the same landscape with dials
  relabelled. 619 checks.
* **Same prime, two bases (measured).** Spread over dials times sqrt(p) stays at 2.84, 2.83, 2.83, 2.83 from p about 1,100 to
  30,500, against sqrt(8) = 2.828 for random Hit sets of density 1/3. The landscapes look random to this statistic.
* **Two planes suffice when the prime is shared (exact).** Two bases on one prime can make a two-state lock: for
  instance p = 11, bases 2 and 6, dial 0, period 10. This occurs for 28 of the 42 primes 11 to 199 (the pair shares
  a prime, so Conjecture 14.3 and the pair conjecture of Phase 1, which concern different primes, are untouched). The
  search for where N = 2 occurs was added after the first run and had no prediction.

## 3. Multi-plane Hit landscapes (C, `results/E9_multiplane.json`)

* **Every count is its exact dial average (proved).** The mean over dials of n_j, the number of ticks where exactly j
  planes Hit, is T times the Poisson-binomial value, for every j (7 triples, all dials, exact).
* **Half-turn (proved).** W(t + T/2) = W(t) when every period is even, so every n_j is even (2,000 random rosters).
* **Mean and variance (proved).** The mean of W does not depend on dials. Its variance depends on them only through the pair counts.
* **Flat landscapes (proved).** Pairwise coprime half-periods make every n_j dial-independent (520 rosters).
* **C5 is untested, not answered.** All 490 triples below 300 with three flat pairs had pairwise coprime half-periods, where flatness is forced.
  A hidden three-way effect would need a different family of rosters.
* **Larger rosters (exploratory; 12 rosters per size, 300 dials each).** Share of settings with N = 0, N = 2, or joint
  Hits at consecutive ticks, real against random Hit sets of the same size that keep the half-turn:
  4 planes 3.3/0.0/51% against 6.8/0.0/50%; 5 planes 0/0/26% against 0/0/21%; 6 planes 6.4/0.3/3.2% against 6.4/0.1/3.6%;
  7 planes 14.1/0.2/1.0% against 12.8/0.1/0.7%. No clear difference. Rosters were limited to half-periods below 400,000.

## 4. Arbitrary dials at 1024 bits (A, `results/E12_dials_1024.json`)

* **Any dial vector (exact, verified).** The generalized CRT opened 20 of 20 random dial vectors on all 12 planes, at 2.81
  plane evaluations per plane. Any chosen pattern (each plane Hit or not, and the class bit) was reached too: 20 of 20.
* **Four-plane density (measured).** 199,990 samples at zero dials give 0.01224 (95% interval 0.01176 to 0.01273); at random dials
  0.01228 (0.01180 to 0.01277). Both contain 1/81 = 0.01235. The slightly high Phase 1 value (0.0145 from 20,000 samples) was a
  sampling fluctuation, and the open point in RESULTS.md section 6 is closed.

## Open

C5 in a family with shared factors; a proof of the converse in section 2; experiment E.
