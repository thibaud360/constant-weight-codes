# Binary constant-weight codes: new lower bound A(31,10,14) ≥ 1778

**Author:** Thibaud Francony  
**Co-author:** Claude (Anthropic, Claude Opus 5.5)

A(n,d,w) is the largest number of binary words of length n and weight w with pairwise Hamming distance ≥ d.
Andries Brouwer's table (https://aeb.win.tue.nl/codes/Andw.html) lists **A(31,10,14) ≥ 1777** (as of 2026-12-06).

**This repository contains a code with 1778 words** (one more):
`cwtable/records/A_31_10_14_1778.txt`: one word per line, 31 characters of 0/1, each of weight 14.

Check it yourself (Python 3, no dependencies):

    python3 cwtable/verify.py cwtable/records/A_31_10_14_1778.txt 31 10 14
    # OK: 1778 words, n=31, w=14, min distance 10 (>= 10)

Method: iterated local search for a maximum independent set (ARW-style (1,2)-swaps, perturbation by forced
insertion) on the conflict graph of a pool of weight-14 words near the table's 1777-word code; started from
that code and found a 1778-word code after about 10 minutes on 3 CPU cores.

## Layout
- `cwtable/`: generic pipeline for any (n,d,w) cell of the table:
  - `coset.c`: starting codes from shortened extended BCH / Reed–Muller cosets.
  - `pool.c`: candidate word pools.
  - `ils.c`: local search.
  - `orbits.c` + `oclique.c`: exact search over orbits of a permutation group.
  - `coordinator.py`, `gsweep.py`: job drivers.
  - `verify.py`: verifier.
  - `records/`: verified codes that beat the table.
- `cw32/`: earlier work on A(32,12,15) (best here: 643 words, below the current table value 646).
