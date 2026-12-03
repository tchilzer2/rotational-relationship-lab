# Phase 4 predictions: nodes, coupled nodes, staggers. Written before each part runs

Same rules as before: a failed prediction is reported as a failure, and each part's predictions are committed before
that part's code runs.

Notation. A node is a roster of base-10 full-reptend planes with dials; T = lcm of its periods; N = number of
admissible ticks mod T (every plane Hits). A two-state node has N = 2, with ticks a and a + T/2 (Theorem 2).
Offsets follow the node certificates: a node at offset o, read at clock tick t, is in local tick t + o.
v2(n) is the power of 2 in n. The flip set of a roster is the set of planes with v2(m) = v2(T).

Before writing Part 1, the only thing run was reproducing the certificates with the new `lab/nodes.py`: all nine
nodes (three 11-plane cores, three 14-plane extensions, three 7-plane builds) give their certified ticks and class
words, and the three recorded coupled clocks give their certified periods and ticks (and 0 states at zero offsets).

## Part 1 (records E24, E25, E27). Written 2026-12-03, before any Part 1 experiment ran.

### Derived before the run: the coupling law for two-state nodes

Let A and B be two-state nodes with ticks {a, a + T_A/2} and {b, b + T_B/2}, and g = gcd(T_A, T_B). Couple them
with relative offset k (mod g). By the generalized CRT, a tick of A and a tick of B meet at exactly one tick of the
coupled period when they agree mod g, and never otherwise. Since T_A/g and T_B/g are not both even:
* if v2(T_A) > v2(T_B): T_A/2 = 0 (mod g) and T_B/2 = g/2 (mod g);
* if v2(T_A) = v2(T_B): T_A/2 = T_B/2 = g/2 (mod g).
In both cases the number of meeting pairs is 2 for exactly two values of k (k = b - a and k = b - a + g/2), and 0 for
every other k. So:

**Coupling law (to be tested).** Two two-state nodes coupled at any offset give exactly 0 or 2 states, and exactly 2
of the g relative offsets give 2. The coupled construct is again a two-state node, so the law repeats at every level:
a coupled clock of n two-state nodes is two-state or empty, never anything else. The share of offset vectors that
work is the product of 2/g_j over the coupling steps.

| ID | Prediction | Fails if |
|----|------------|----------|
| E24a | Theorem 2 persists: every node, every coupled clock, and every sub-roster tested in Part 1 with N > 0 has N even, every admissible tick t has partner t + T/2, and the class bits that differ between t and t + T/2 are exactly the flip set. | Any exception. |
| E24b | For every one of the nine nodes, the exact dial-mean (Roster.mean) equals the independence estimate T prod(h_i/m_i), and the reduction N(0) = sum over Z_S equals the CRT count wherever S <= 5e7. | Any mismatch. |
| E24c | Flatness persists inside nodes: for every pair of distinct primes in the node pool (all primes in the nine nodes, 59 or fewer, up to 2,483,713, beyond Phase 3's 10^6 range for pairs involving it), the pair's dial landscape is flat exactly when gcd(m_p/2, m_q/2) = 1. | A counterexample. |
| E24d | Every one of the nine nodes sits at or below its dial-mean at zero dials (N = 2 <= mean). | A node whose mean is below 2. |
| E24e | Pair persistence: among all pairs from the node pool, the only one that reaches N = 2 at some dial is (7, 19). At zero dials, no pair or triple from the pool primes below 5,000 is two-state except rosters containing 7 (Conjecture 14.3 form). | Another two-state pair, or a zero-dial two-state pair/triple without 7. |
| E25a | Coupling law: for every ordered pair of the nine nodes (including a node with itself), the exact landscape over k in Z_g has N(k) in {0, 2}, with exactly two k giving 2, at k = b - a and b - a + g/2. | Any other value or count. |
| E25b | The superplane landscape agrees with brute force on the union roster for every pair of the 7-plane nodes over all k (joint periods up to about 10^6). | Any mismatch. |
| E25c | Lifted flatness: a superplane pair landscape is flat exactly when gcd(T_A/2, T_B/2) = 1 (that is, g = 2). | A counterexample. |
| E25d | Lifted silence: the node state sign (+1 at a, -1 at a + T/2) probed against another node's state sign is zero at every lag when v2(T_A) != v2(T_B), and against another node's indicator whenever v2(T_A) >= v2(T_B). | A nonzero value. |
| E27a | For the three 11-plane cores and the three 14-plane extensions, every coupled triple at every offset vector (o2, o3) in a complete grid over the relevant residues has N in {0, 2}, and the share with N = 2 equals (2/g1)(2/g2) exactly. | Otherwise. |
| E27b | Node-level flip law: in every two-state coupled clock found in E27a, the nodes whose class words differ between the two states are exactly the nodes with v2(T_i) equal to the maximum, and inside them exactly the planes with v2(m) = v2(T_total). For the recorded core clock this means only the 17-core changes (v2 = 8 against 7 and 2). | Otherwise. |
| E27c | The closed form k = b - a or b - a + g/2 reproduces the recorded offsets 52,040, 1,835 and 312,875 as members of the working sets. | Not a member. |
| E27d | Nodes of nodes of nodes: coupling the two recorded three-node clocks (core and extended) with each other, and with the shared-seven clock, again gives only 0 or 2 states, with the predicted share. | Otherwise. |
| E27e | Open, no prediction: how the working offsets are spread, how often a random offset vector for k nodes works, and whether some node pairs are "always compatible" (g = 2). | (Exploratory.) |
