# Brouwer table attack — Phase 1: targets and plan

Source: https://aeb.win.tue.nl/codes/Andw.html, downloaded 2026-12-06 (`raw/Andw.html`).
`parse_table.py` → `targets.csv`: 820 cells with n ≤ 32 (w and n−w merged), with lower/upper bounds and source tags.
`rank.py` → `ranked.csv`, ranked by the score below.

## Important context from the table itself
- **A(32,12,15) is now ≥ 646** (Curtis Doering, email 2026-12-05). The 643 we have is therefore *not* a record. A(32,12,13) ≥ 439 (Al).
- The table is being updated almost daily by people running automated (often AI-agent) searches: Bo, Ha, Hu, Mea, Can, Car, Di, Sma, Riy, Pl, Ol, E, R… (≈40 contributors in Oct–Dec 2026). Cells with those tags were just optimised and are ranked down.
- No "free" improvements exist (no cell is below what lengthening gives from its neighbours).

## Scoring
score = 0.5·ln(U/L) + 3·ln(neighbour-implied value / L) + source bonus + size penalty
- **Neighbour-implied value:** the Johnson-type scaling of the 4 neighbours' lower bounds ((n−1,w)·n/(n−w), (n−1,w−1)·n/w, …), capped at U. A large ratio means the neighbours are proportionally much better.
- **Source bonus:** generic (s, sd, l, d, j, p, x, CXY, BCH) +0.6; unmarked with n > 28 (simple construction by Brouwer) +0.3; cyclic/group (c, g) +0.2; 2026 searches −1.5; older dedicated searches −0.5; (d,w) families already heuristically searched by SHP/MS for n ≥ 29 −0.6.
- **Size penalty:** 30 ≤ L ≤ 2500 preferred; L < 12 or L > 4000 excluded (tiny cells are mostly classified, huge ones exceed the tools).
- Caveat: for n > 28 the upper bounds are mostly the plain Johnson bound, so the U/L gaps there are inflated. The neighbour term matters more.

## Top 30
| # | cell | L (tag) | U | why it looks weak |
|---|---|---|---|---|
| 1 | A(30,10,15) | 1458 (unmarked) | 8948 | It is just lengthened from A(29,10,14) = 1458, below its neighbour A(30,10,14) = 1467. Middle weight, so very likely improvable. |
| 2 | A(31,10,11) | 651 (s) | 4141 | Shortened code. Neighbour (30,10,10) = 373 (Cha) scales to about 1050. |
| 3 | A(31,10,15) | 1922 (unmarked) | 15031 | Simple construction. (30,10,14) = 1467 (Bo) scales to about 3030. |
| 4 | A(31,12,9) | 50 (c) | 94 | Circulant. (30,12,8) = 30 scales to 94+, and (30,12,9) = 45 was recently pushed by Mea. |
| 5 | A(30,12,11) | 120 (s) | 268 | Shortened. (29,12,10) = 70 implies about 190. |
| 6 | A(32,12,9) | 60 (c) | 110 | Circulant. (31,12,8) = 31 implies about 110. |
| 7 | A(30,10,9) | 203 (unmarked) | 657 | Simple construction. (29,10,8) = 98 implies about 330. |
| 8 | A(32,10,14) | 2325 (g) | 22213 | Group code. (31,10,13) = 1395 implies about 3190. Large but feasible. |
| 9 | A(32,14,15) | 96 (g) | 277 | Group code. (31,14,14) = 75 implies about 160. |
| 10 | A(29,10,9) | 168 (g) | 523 | Group code. (28,10,8) = 85 implies about 275. |
| 11 | A(31,12,11) | 186 (s) | 380 | Shortened. (30,12,10) = 101 (E) implies about 285. |
| 12 | A(31,14,15) | 72 (c) | 183 | Circulant. (30,14,15) = 62 implies about 120. |
| 13 | A(29,10,10) | 266 (g) | 1090 | Group code. (28,10,9) = 140 implies about 406. |
| 14 | A(32,14,12) | 55 (c) | 118 | Circulant. (31,14,11) = 35 implies about 93. |
| 15 | A(29,10,11) | 406 (g) | 2036 | Group code. (28,10,10) = 225 implies about 593. |
| 16 | A(30,14,12) | 36 (c) | 62 | Circulant. Small search space, so ILS can be close to exhaustive. |
| 17 | A(31,14,12) | 45 (c) | 77 | Circulant. Same family as #16. |
| 18 | A(28,10,12) | 390 (g) | 1977 | Group code. (27,10,12) = 351 implies about 614. |
| 19 | A(32,14,13) | 70 (c) | 183 | Circulant. (31,14,12) = 45 implies about 111. |
| 20 | A(27,8,7) | 303 (sd) | 499 | Shortened by inspection. (26,8,6) = 130 implies about 500. |
| 21 | A(32,10,15) | 2635 (g) | 26361 | Group code. (31,10,14) = 1777 implies about 3790. Largest target. |
| 22 | A(31,10,13) | 1395 (g) | 10530 | Group code. (30,10,12) = 770 (Sma) implies about 1840. |
| 23 | A(30,14,14) | 58 (unmarked) | 95 | Equals A(29,14,14) (lengthening only). |
| 24 | A(30,14,15) | 62 (c) | 104 | Circulant. (29,14,15) = 58 implies about 104. |
| 25 | A(32,10,11) | 992 (g) | 5696 | Group code. (31,10,10) = 465 implies about 1350. |
| 26 | A(30,10,7) | 48 (s) | 85 | Shortened, even though SHP/MS heuristics covered this family (risky). |
| 27 | A(26,10,10) | 130 (c) | 397 | Circulant (BSSS 1990). (25,10,9) = 75 implies about 195. |
| 28 | A(28,10,9) | 140 (g) | 376 | Group code. (27,10,8) = 76 implies about 236. |
| 29 | A(32,10,13) | 1984 (g) | 16755 | Group code. (31,10,12) = 1015 implies about 2500. |
| 30 | A(24,10,9) | 56 (c) | 116 | Circulant (BSSS 1990). (23,10,8) = 33 implies about 88. |

The full list is in `ranked.csv` (cells 31+ for when these run out).

## Hardware
| machine | CPU | RAM | GPU | usable for this |
|---|---|---|---|---|
| Mac | Apple M1, 4 performance + 4 efficiency cores | 8 GB | Apple GPU (Metal, no CUDA) | **none**: per your instruction, the Mac only coordinates (reads results, verifies) |
| Linux server | i5-9400F, 6 cores | 15 GB | GTX 1650 4 GB, CUDA | 6 workers (5 if you want one core free) |

**GPU:** I don't plan to use it. The local searches (ILS, tabu, SA) are sequential and branch-heavy, and each step depends on the last. Only the brute-force scans (coset histograms, pool building over all C(n,w) words) would gain, and those already take 10–60 s on the CPU. Porting to CUDA isn't worth it for these sizes. I'll revisit only if a cell needs millions of coset scans.

## Parallel plan
- **Workers:** 6, all on the server, one cell per worker at a time. Each worker runs a fixed pipeline of strategies on its cell, in order:
  1. **Starting points (about 2 min):**
     - weight-w words in the best cosets of good linear codes with min distance ≥ d (extended BCH / RM / their shortenings and puncturings for the given n), with cosets grouped into orbits under the automorphism group. The best inequivalent orbits are kept, not only the top count (this is what gave 641–643 today);
     - a lexicode / greedy code;
     - cyclic or affine orbit codes when n = 2^m, 2^m − 1 or a prime.
  2. **ILS (`ils`) on a pool around the 3 best starts (about 8 min each, different seeds).** The pool is words with ≤ 2–3 conflicts against the start, capped at 40k words.
  3. **Re-centring:** a pool around the best code found, ILS again (about 5 min).
  4. **Symmetric search:** if the best start has a symmetry of order p (stabiliser of the coset), `sils` searches over orbits of that symmetry (about 5 min).
  5. **Penalty tabu/SA with 2-for-3 swaps on the best code (about 5 min).** Today this penalty search didn't help on A(32,12,15), so it gets the least time.
- **Time box:** about 30 min per cell in the first pass. In a second pass, cells that reached ≥ 98 % of the table bound get 2 h with more seeds.
- **Memory cap:** about 2 GB per worker on the server (6 × 2 = 12 of 15 GB). Enforced through pool caps: ≤ 40k words, so the adjacency list stays under about 400 MB.
- **No duplicate effort:** a coordinator script on the server (in `~/projets/cwtable`, run under `nohup`) owns the queue (`queue.csv`, in rank order). A cell is claimed with an atomic lock file (`claims/n_d_w`) before work starts, and only the coordinator writes `results.csv` / `records/`. The Mac only reads them over SSH.
- **A(32,12,15):** 643 is 3 short of the table's 646. I suggest giving it no dedicated worker in Phase 2, only a slot if the queue empties.
- **Verification:** a generalised `verify.py n d w file` runs on every candidate. A code counts only if it is strictly above the table's lower bound, and the record is saved with its verify output.
- **Nothing gets published, pushed or sent to anyone** without asking you first.
