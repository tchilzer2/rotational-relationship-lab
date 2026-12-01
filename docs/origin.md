# Where this lab comes from

The direction was set in a conversation between the author and ChatGPT ("Patch") in late 2026. This is a short
summary, not a transcript.

* **The question.** Full-reptend primes give deterministic cycles whose periods can be astronomically long. Can a
  system (classical first, quantum later) report the *relationships* between several such cycles ("planes") without
  generating their digits?
* **The method agreed on.** Address any position directly with r_n = b^n mod p. Keep the planes independent. Study
  relationships through modular arithmetic and the Chinese remainder theorem. Build an exact classical engine
  first, then a quantum simulator, then hardware, and compare each against the classical baseline.
* **The author's two ideas.**
  1. *A dial system built into combined planes, "like a cosmic combination lock":* turn each plane's rotation
     (offset) and look for the settings where all planes Hit at once, or chosen subsets Hit together. This is E1.
  2. *"Since noise is used in systems as a control to glean specific information, I'll treat statistical outcomes as
     noise through a deterministic process."* This is E6.
* **Bases.** A prime is full reptend in base b when ord_p(b) = p − 1. Every prime has such a base (a primitive root),
  but not every base works for every prime. Base, prime and period are three separate parameters. Closing question
  from the conversation: how do planes that share a prime but differ in base compare with planes that share a base
  but differ in prime? This is E3.
* **Hits** keep the definition from the earlier research (3 | p + r; class bit 6 | p + r), so that every finding
  here can be compared with the recorded nodes and Theorem 2.
