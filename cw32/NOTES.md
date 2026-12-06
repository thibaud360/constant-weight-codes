# A(32,12,15) search notes

Pipeline (all in this folder):

1. `bch.c` builds the extended BCH [32,11,12] code (GF(32) with x^5+x^2+1, zeros alpha^1..alpha^10 and conjugates, plus overall parity).
   It checks d = 12 (weights 12:496, 16:1054, 20:496, 32:1), computes the syndrome histogram of all 565,722,720 weight-15 words,
   and groups cosets into orbits under AΓL(1,32) (order 4960), which leaves the code invariant.
   Best coset count is 572, reached by 16,864 cosets that fall into **5 inequivalent orbits** (sizes 4960, 4960, 992, 992, 4960) → `cosets/coset_00..04.hex`.
2. `pool.c` keeps every weight-15 word with at most C conflicts (|a∩b| >= 10) against a base code. With C=2 around a 572-coset you get about 37k words.
3. `ils.c` is an ARW-style iterated local search for maximum independent set: (1,2)-swaps, forced insertion of the oldest of 4 random vertices,
   an undo log, and acceptance 1/(1+δ·δ*).
4. `tabu.c` is a penalty search over the full space of words (tabu/breakout and Metropolis modes). It did **not** help: from 640+1 words the violation spreads instead of reaching 0.

Results:
- Coset 00 (the orbit the previous attempt used), seed 1: **640** in about 33 s.
- Cosets 02 and 03 (the two orbits of size 992), 15 min each with 8 runs in parallel: **641** both times (`best_641_c02.txt`, `best_641_c03.txt`).
- Cosets 00, 01 and 04 with other seeds: 637–639.

## Round 2 (20 min, 8 runs)
- ILS on a pool of words with at most 5 conflicts against our coset-03 641, started from that 641: also **642** (`runs/s_b641b.hex`).

