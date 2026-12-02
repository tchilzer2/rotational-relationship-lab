# Phase 3 predictions, written before each experiment was run

Same rules as before. A failed prediction is reported as a failure. Groups are added before their own runs.
Notation: plane i has period m_i and Hit indicator H_i. For a roster, a prime is *shared* if it divides at least two
periods. s_i is the part of m_i built from shared primes, S = lcm(s_i), and A_i(c) is the number of Hits of plane i
in one period at ticks t = c (mod s_i). Ĥ_i(f) = (1/m_i) Σ_t H_i(t) e^{-2πi f t / m_i}.

## Part 1 (records E13 to E18). Written 2026-12-02, before any Phase 3 code ran.

Before writing this I looked only at the three core rosters' primes and summary statistics (results/E1, already
published) and checked that ord_257(10) = 256 and ord_65537(10) = 65536.

| ID | Prediction | Fails if |
|----|------------|----------|
| E13a | Private-prime reduction: for every roster and dial vector o, N(o) = Σ_{y in Z_S} ∏_i A_i(y + o_i mod s_i). Exact, any bases and directions. | Any mismatch with brute force or CRT (2,000 random rosters). |
| E13b | The reduction is faster than CRT enumeration by at least 100x on the 11-plane cores. | Less. |
| E14a | Resonance law: the dial landscape's Fourier coefficient at (f_1..f_k) equals T ∏ Ĥ_i(f_i) when Σ f_i/m_i is an integer, and 0 otherwise. | Error above 1e-9 on any tested pair or triple. |
| E14b | Consequence: if the s_i are pairwise coprime after removing 2 from the planes that do not carry the largest power of 2... (stated simply:) a roster's landscape has a pure k-way term only through primes dividing at least two periods. Triples with pairwise coprime half-periods have no 3-way term. | A nonzero pure 3-way variance in such a triple. |
| E14c | For same-prime pairs with two bases, (CV over dials)·sqrt(p) tends to sqrt(8), as derived from the resonance law with Parseval. | Derivation and B3 data disagree by more than 2%. |
| E15 | For every base-10 full-reptend prime p < 10^5 and every prime ℓ dividing (p−1)/2, the Hit histogram of p mod ℓ is not uniform. Hence (with E14a) a pair of such planes is flat exactly when gcd(m_p/2, m_q/2) = 1. | A uniform histogram. |
| E16 | No pair of different base-10 full-reptend primes below 10^5 reaches N = 2 at any dial (extends 3,000). Found by an exact sieve: N = 2 needs a residue class mod g with 1 or 2 Hits in each plane. | A two-state pair. |
| E17a | The cores' exact dial-mean equals the independence estimate. Exact variance: CV > 1 for the 7-core and the 17-core, CV < 1 for the 23-core (from the 300-sample values). | Otherwise. |
| E17b | Open, no prediction: share of zero settings explained by one shared prime alone; two-state triples below 1,000; does each of the four known two-state triples extend to a two-state 4-plane roster with some fourth plane and dial? | (Exploratory.) |
| E18a | For base-10 full-reptend p, the difference between Hits at even and odd ticks, δ(p), is an exact integer combination of h(−p) and h(−3p) (or h(−12p), whichever discriminant is fundamental). The coefficients depend only on p mod 24. They are fitted on p < 50,000 and must hold for every p from 50,000 to 100,000. | Any held-out prime breaks the fitted relation, or no relation fits. |
| E18b | The dial landscape of the twelve 1024-bit planes depends only on the dials mod 2. It is given exactly by the 24 numbers A_i(0), A_i(1), and its relative spread is below 10^-100 (from a Pólya–Vinogradov bound on δ). | A dependence on anything else, or a larger bound. |

## Part 2 (records E19, E20). Written 2026-12-02, after Part 1 ran and before Part 2 ran.

| ID | Prediction | Fails if |
|----|------------|----------|
| E19a | Planes with identical periods but different (p, b), for example (p, b) and (q, c) with ord_p(b) = ord_q(c) = m, couple more strongly than pairs of different periods with the same gcd: the median CV of the dial landscape is at least 1.5 times that of different-period pairs with the same g (base-10 pairs matched on g). | Ratio below 1.5. |
| E19b | For identical-period pairs the resonance law reduces to N(d) = m^2 sum_f H_p-hat(f) conj(H_q-hat(f)) e(fd/m) with every even f resonant, and the CV times sqrt(m) is near sqrt(8) as for same-prime gears (within 5%) when the two Hit sets are unrelated. | Off by more than 5%. |
| E20a | Artin probe: the share of primes up to 10^7 that have 10 as a primitive root is within 0.5% (relative) of Artin's constant 0.3739558. | Outside 0.5%. |
| E20b | Across all base-10 full-reptend primes up to 10^6, the Hit density is (p-1)/3 + {-1/3 or 2/3}/(p-1) exactly (it depends only on p mod 3), and every digit 0..9 occurs (p-1)/10 times up to a correction below 1 per digit. Exact digit counts: digit d occurs floor(((d+1)p-1)/10) - floor((dp-1)/10) times... (stated simply: each count differs from (p-1)/10 by less than 1). | Any count off by 1 or more. |
