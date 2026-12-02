# Phase 2 predictions, written before each experiment was run

Same rules as PREDICTIONS.md: a failed prediction is reported as a failure and nothing is removed afterwards.
Experiments are added one at a time, each before its own run. Definitions are unchanged (README.md).

## Experiment C (record E9): multi-plane Hit landscapes. Written 2026-12-02.

For a roster with dials, W(t) is the number of planes that Hit at tick t, and n_j is the number of ticks mod T with
W(t) = j (so n_k = N when there are k planes). h_i is the Hits per period of plane i. No Phase 2 probe was run
before this was written.

| ID | Prediction | Fails if |
|----|------------|----------|
| C1 | Averaged over all dial settings, n_j equals T times the probability of j successes among independent trials with chances h_i/m_i (the Poisson-binomial value), exactly, for every j. | Any exact mean differs. |
| C2 | If every period is even, W(t + T/2) = W(t) at every tick and any dials. So every n_j is even. | Any counterexample. |
| C3 | The mean of W is the sum of h_i/m_i at every dial setting. Its variance depends on the dials only through the pair counts N_ij. | Any exact mismatch. |
| C4 | Put n_i = m_i/2. If the n_i are pairwise coprime, every n_j is the same at every dial setting (a flat landscape). | Any dependence on dials. |
| C5 | Open, no prediction: are there triples whose three pair landscapes are all flat while the triple landscape is not? | (Exploratory.) |
| C6 | Open, no prediction: in rosters of 4 to 7 planes, how often does a random dial setting give N = 0, N = 2, or repeated Hits (all planes Hit at consecutive ticks)? Compared with random Hit sets of the same sizes that keep the half-turn. | (Exploratory.) |

## Experiment D (record E10): deterministic controls beyond the Midy relationship. Written 2026-12-02.

D_p(t) = 2*digit - 9 as in E6; "gear" means changing the base to another primitive root. Classical facts used: the
digit is (10 r_t - r_{t+1})/p, and Girstmair's class-number formula. No Phase 2 probe was run before this was written.

| ID | Prediction | Fails if |
|----|------------|----------|
| D1 | Mixed-parity silence: if the probe on p is odd under the half-turn (D, or the class sign) and the probe on q is even (Hit deviation), the correlation is zero at every lag whenever v2(m_p) >= v2(m_q). | A nonzero value. |
| D2 | Class-sign probe (+1/-1 on Hits by class bit, 0 elsewhere): silent for every pair with different v2, like E6. | A nonzero value. |
| D3 | Filter law: the DFT of D over the period is the DFT of the remainders times 2(10 - w^(+-j))/p at every nonzero frequency j. So the digit probe carries no more than the remainder cycle does. | Error above 1e-9 relative. |
| D4 | For full-reptend p = 3 mod 4, p > 7, the sum of D over even ticks minus the sum over odd ticks is -22 h(-p) (h = class number). So for two such planes with gcd(m_p, m_q) = 2 the probe is C(0) = 242 h(-p) h(-q). | Any mismatch. |
| D5 | Open, no prediction: does the E6 excess over the Midy-preserving control stay when all equal-v2 pairs below 700 are used, and does it concentrate in pairs with gcd 2? | (Exploratory.) |
| D6 | Open, no prediction: rank of the base-10 probe among the probes given by all gear changes of plane q. | (Exploratory.) |

## Experiment B (record E11): mixed-base combinations at larger scale. Written 2026-12-02.

All bases below are primitive roots. n_i = m_i/2. For one prime p with bases b1 and b2 = b1^k, N_k(d) is the number of
ticks with both planes Hitting at relative dial d. No Phase 2 probe was run before this was written.

| ID | Prediction | Fails if |
|----|------------|----------|
| B1 | Different primes, same base: the pair landscape is flat exactly when gcd(n_i, n_j) = 1 (full-reptend primes below 2,000). Proved in one direction (C4); the other is a guess from C5. | A non-coprime pair that is flat. |
| B2 | Gear duality: N_k(d) = N_{1/k}(-d/k) for every dial d. | Any mismatch. |
| B3 | Same prime, different base: relative spread (CV) over dials falls like 1/sqrt(p). Median CV*sqrt(p) changes by less than a factor 1.5 from primes near 1,000 to primes near 30,000, in gears drawn at random. | A larger change. |
| B4 | Open, no prediction: smallest N over all dials for same-prime pairs (p > 7), and for rosters of two bases on one prime plus a second prime. Does mixing bases give a two-state lock with fewer planes or smaller periods than 3 planes of one base? | (Exploratory.) |

## Experiment A (record E12): arbitrary dials on the 1024-bit planes. Written 2026-12-02.

The 12 planes of E4 (results/E4_planes_1024_12.json), each now with its own random dial.

| ID | Prediction | Fails if |
|----|------------|----------|
| A1 | The generalized CRT opens the lock (every plane Hits) for 20 random dial vectors on all 12 planes, using about 3 plane evaluations per plane on average (between 2.4 and 3.6). Every tick is checked directly. | A wrong tick, or the mean outside that range. |
| A2 | Any chosen pattern (each plane Hit or not, and class bit for the Hit planes) can be reached the same way: 20 random patterns, all verified. | A pattern not reached. |
| A3 | Density of joint Hits for the first 4 planes at random dials: a fresh 200,000-sample 95% Wilson interval contains 1/81, and so does one at zero dials. (E4's slightly high value was a sampling fluctuation.) | Either interval misses 1/81. |
