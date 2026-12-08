# New lower bounds: constant-weight codes and covering arrays

**Author:** Thibaud Francony  
**Co-author:** Claude (Anthropic, Claude Opus 5.5)

Computer searches that improve entries of two public tables of combinatorial records. Every result here is
checked by two independent exact checkers before it is listed.

## 1. Binary constant-weight codes (Brouwer's table)

A(n,d,w) is the largest number of binary words of length n and weight w with pairwise Hamming distance ≥ d.
Reference: Andries Brouwer's table, https://aeb.win.tue.nl/codes/Andw.html (checked 2026-12-08).

| Bound | Previous table value | New | Status (2026-12-08) | File |
|---|---|---|---|---|
| A(27,8,11) | 2503 | **≥ 2515** | in the table (Fra) | `cwtable/records/A_27_8_11_2515.txt` |
| A(27,8,12) | 3393 | **≥ 3399** | in the table (Fra) | `cwtable/records/A_27_8_12_3399.txt` |
| A(28,8,10) | 2167 | **≥ 2168** | in the table (Fra) | `cwtable/records/A_28_8_10_2168.txt` |
| A(28,8,11) | 3832 | **≥ 3842** | in the table (Fra) | `cwtable/records/A_28_8_11_3842.txt` |
| A(28,8,9) | 1419 | **≥ 1428** | submitted 2026-12-08 | `cwtable/records/A_28_8_9_1428.txt` |
| A(31,10,14) | 1777 | ≥ 1778 | since improved to 1781 by D. Stapleton | `cwtable/records/A_31_10_14_1778.txt` |

Each file has one codeword per line (n characters 0/1). Check one yourself (Python 3, no dependencies):

    python3 cwtable/verify.py cwtable/records/A_28_8_11_3842.txt 28 8 11
    # OK: 3842 words, n=28, w=11, min distance 8 (>= 8)

Method: iterated local search for a maximum independent set (ARW-style (1,2)-swaps, perturbation by forced
insertion, re-centred candidate pools) on the conflict graph of weight-w words near a starting code.
The starting code is the table's own code, or a lengthened/shortened code from a neighbouring cell.
Each `.verify.txt` file names the start.

## 2. Covering arrays (coveringarraytools.org)

CA(N; t, k, v): an N × k array over v symbols in which every set of t columns contains every t-tuple.
Reference: the maintained table at https://coveringarraytools.org (C. Smolen, ca-tools, doi:10.5281/zenodo.24168008).

| Array | Best known before | New | File |
|---|---|---|---|
| CA(N; 3, 50, 10) | 2621 (PR #214, merged 2026-12-07; table row 2628) | **N = 2620** | `ca/records/CA_2620_3_50_10.txt` |

`ca/results/` holds our arrays for t=3, v=10, k=25..47. They were below the table on 2026-12-07 morning, but
are now above the sizes merged the same afternoon (PR #214), so they are not records. They are kept for the record.

Check (C):

    cc -O2 -o ca/ca_check ca/ca_check.c && ca/ca_check ca/records/CA_2620_3_50_10.txt 3 10

Method: row reduction by tabu search, the move from Nurmela (2004):
- Start from the table's array (A. Dwyer's CA_Database, SCPHF fuse postop NCK).
- Delete the least useful row.
- Repair the uncovered 3-tuples: try every row and keep the best row change, with a tabu tenure.

`ca/submission/` is the submission folder in the format of ca-tools.

## Layout
- `cwtable/`: pipeline for any (n,d,w) cell of Brouwer's table:
  - `coset.c`: shortened BCH / RM cosets as starts.
  - `pool.c`: candidate pools.
  - `ils.c`: local search.
  - `orbits.c` + `oclique.c`: exact search over group orbits.
  - `coordinator.py`, `gsweep.py`: drivers.
  - `verify.py`: verifier.
- `ca/`: covering arrays:
  - `ca_sa.c`: tabu row reduction.
  - `ca_check.c`: independent exact checker.
  - `ca_coord.py`: driver.
  - `PLAN.md`: method and cell choice.
- `cw32/`: earlier work on A(32,12,15) (best here: 643 words, below the current table value 646).
