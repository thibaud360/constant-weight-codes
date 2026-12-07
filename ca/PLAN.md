# Covering arrays: plan (waiting for go)

## Reference table
- Colbourn's ASU tables require a login since Feb 2025; frozen snapshot Nov 2024 (mirrored by U. Grömping, `ugroempi/CAs`).
- Maintained successor: **coveringarraytools.org** (C. Smolen, repo `chrispbsmolen/ca-tools`, DOI 10.5281/zenodo.24168008), updated Dec 2026.
  It has 17,082 rows, including the Colbourn snapshot and the 2026 results.
- Machine-readable data (no HTML scraping):
  - `table/ca_table.csv`: every row, with t, v, k, N, tier, source, date entered.
  - `table/wanted.csv`: best_N, proven floor and status for every open (t, k, v).
  - `table/lower_bounds.csv`, `table/MANIFEST.csv`: arrays available for download.
- Record rule: N strictly below `best_N` in `wanted.csv`, re-read on the day of the claim. Also check the open PRs on ca-tools.

## Where to attack (avoid the busy cells)
Activity = rows entered since 2026-09-01, per (t, v, k-range). Very busy: t=4..6 v=2,3; t=2 v=7,11; t=4 v=6,7.
Quiet, search-feasible candidates (no recent entry in that k-range, N <= 4000):
1. **CA(3, k=26..60, v=6): N=624**, from NIST IPOF, a greedy generator.
   The same N for k=26..60 is a sign of slack. v=6 is not a prime power, so the algebraic methods don't apply.
   Interactions: C(60,3)*216 = 7.4M. Light.
2. **CA(3, k=21..50, v=10): N=2557..2628**, mostly an SCPHF over v=11 then fused.
   Fused arrays have many "don't care" cells, which favours row-deletion post-optimisation.
3. **CA(4, k=22..60, v=5): N=1745..3085.** The best comes from Torres-Jimenez / Izquierdo-Marquez SA and has no array in the table. Harder; secondary.
4. **Background: t=5,6 with v not a prime power (10, 12, 14, 20).** All built by fusing from v+1 or v+2, very quiet.
   N is in the millions, so only compact methods (CPHF) can touch them. Exploratory only.

Not counted as ours: "propagation gaps". The table sometimes hasn't yet applied fuse/derive to a fresh 2026 row
(e.g. t3 v11 k629 N=5291, Canli 2026, implies t3 v10 N<=5289 up to k=629). Those belong to the author of the source row.

## Methods
1. **SA on the full array** (Cohen / Torres-Jimenez style):
   - Objective: number of uncovered t-tuples, with an incremental delta per cell change from per-t-set coverage counts.
   - Start: the best known array (from MANIFEST, when available) with one row removed, or a fused array. Repair to 0 uncovered, then remove another row.
   - Same lesson as A(31,10,14): start from the record.
2. **Post-optimisation by row deletion** (Nayeri–Colbourn–Konjevod): mark the don't-care cells, then move and merge to empty a row. Cheap and strong on greedy or fused arrays.
3. **Fusion then post-optimisation**: take an array over v+1 (prime power), fuse, then apply 2.
4. **CPHF / SCPHF search** for t >= 4 (compact representation): exploratory, low priority.

## Server split (6 cores)
- Brouwer: keep 1 coordinator worker (priority: Meadows cells), stop the transitive-group sweep (0 results above the table so far).
- Covering arrays: 5 workers, one (t, v, k) cell per worker, claims/ lock + coordinator + results.csv + SUMMARY.md, as for Brouwer.
- Memory: coverage counts C(k,t)*v^t bytes, under 0.5 GB per worker for the targets above.

## Verification (two independent checks)
1. Our own C checker (a different code path from the SA): enumerate every t-set of columns and mark every v^t tuple.
2. The table's own exact checker `ca_verify.py` (third-party code, MIT licence).
3. Compare with `best_N` in the latest `wanted.csv` and the open PRs. Save `records/CA_N_t_k_v.txt` + sha256 + both checker outputs + log line.
Nothing is published, submitted (PR / email) or sent without asking.
Their rules for a submission: a named person, affiliation, HOW.md with "AI tools used: yes".
