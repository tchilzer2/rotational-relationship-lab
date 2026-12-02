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
