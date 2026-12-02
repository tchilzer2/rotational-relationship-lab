# Predictions, written before the experiments were run (2026-12-01)

Each experiment states what would count as a failure. A prediction that fails is reported as a failure, and nothing is
removed afterwards. One probe was run before this file was written: the full dial landscape of the roster (7, 19, 23)
(mean 8, zero-dial value 16, values {0, 8, 16}). It is recorded here so that nothing is hidden.

Notation (from the earlier research, unchanged): a plane is a prime p with a base b. Its remainder at tick t is
r(t) = b^(t+o) mod p. Here o is the plane's dial (offset). m = ord_p(b) is the period. A **Hit** means 3 | p + r.
On a Hit the class bit is 1 when 6 | p + r. For a roster R, T = lcm of the periods, and N(R, o) is the number of ticks
t mod T at which every plane Hits.

| ID | Prediction | Fails if |
|----|------------|----------|
| E1a | Averaged over all dial settings, N equals the independence estimate T * prod(h_p / m_p) **exactly** (h_p = Hits per period). | Any roster gives a mean that differs (checked with exact fractions). |
| E1b | Turning one dial by half its period, o_p -> o_p + m_p/2, never changes N (the Hit set is half-turn invariant). | Any counterexample. |
| E1c | Theorem 2 extends to every dial setting: N is always even, and never 1. | Any odd N. |
| E1d | Open question, no prediction: can turning the dials give a two-state lock (N = 2) with only 2 or 3 planes? Conjecture 14.3 rules this out at zero dials only. | (Exploratory; the answer is recorded either way.) |
| E1e | Open question, no prediction: is the zero dial (all planes started together) typical, low or high within the dial landscape? | (Exploratory.) |
| E2a | Among hit moduli h = 2..12, only h = 3 makes every plane's Hit set invariant under the half-turn. | Some other h is invariant for all tested primes, or h = 3 fails once. |
| E2b | Theorem 2 (no single-state roster) holds for any base b, any prime with even order ord_p(b) (full reptend or not), any dials and any mix of forward/reverse directions, as long as at least one plane has even order. | Any roster in the random test with N odd. |
| E2c | When every plane has odd order, single-state rosters (N = 1) exist. Example to check: p = 37, base 10 (order 3). | No N = 1 roster is found. |
| E2d | For h != 3, single-state rosters exist even with even orders (so the theorem really needs 3). | None is found in the search range. |
| E3a | Same prime, two bases b1, b2 that are both primitive roots: plane (p, b2) at tick t equals plane (p, b1) at tick k*t, where b2 = b1^k mod p. The Hit remainders are the same set for every base. | Any mismatch. |
| E3b | Base 100 is base 10 at gear 2: ord_p(100) = (p-1)/2 for every full-reptend p. | Any mismatch. |
| E4a | Direct addressing: the digit or remainder at any position n of a plane with an astronomically long period is computed in time polynomial in log n and log p (no enumeration). | Time grows linearly with n. |
| E4b | The synchronized combination lock (all planes Hit at the same tick, zero dials) is solved exactly by the generalized CRT for rosters of 1024-bit full-reptend planes, and every solution checks out by direct modular exponentiation. | Any returned tick fails the direct check. |
| E4c | Monte Carlo estimates of joint Hit density have 95% intervals that cover the exact value in about 95% of trials (checked on rosters where N is known exactly). | Coverage outside 92%-98% over 1000 trials. |
| E5 | The pair dial landscape N(k) is exactly the cyclic cross-correlation of the two planes' Hit histograms mod g = gcd(m_p, m_q). Therefore one FFT of size g gives every dial setting at once. | FFT result differs from brute force. |
| E6 | Deterministic noise probe (the user's idea): let D_p(t) = digit - 4.5. For a pair whose periods have different 2-adic valuations, the cross-correlation sum over the joint period is **exactly zero at every lag**. For equal valuations it is generally nonzero. | A nonzero sum with unequal valuations. |
| E7 | Digit matches between two planes at relative offset k average 1/10 of the ticks over all k. | The mean over k differs from T/10 * (digit-histogram product). |
| E8 | A statevector simulation of the QFT circuit on a Hit-indicator state reproduces the classical DFT power spectrum to 1e-9. Amplitude estimation uses O(1/eps) Grover queries against O(1/eps^2) Monte Carlo samples. These are theoretical query counts, not a hardware speedup. | Simulation and FFT disagree. |


Note added in Phase 3 (the table above is unchanged): E6 was implemented with D_p(t) = 2*digit - 9, which is
2*(digit - 4.5). Scaling by 2 does not change any zero or percentile result.
