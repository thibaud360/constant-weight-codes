#!/usr/bin/env python3
"""Exact check: does a code admit an improving k-for-(k+1) swap, k = 1 or 2, in the FULL word space?
Candidates are all weight-w words with <= 2 conflicts against the code (pool file from ./pool with KMAX=2).
Usage: swap23.py code.hex cand.hex n d w   -> prints counts and any improving move found (and writes it)."""
import itertools
import sys
from collections import defaultdict

code_f, cand_f, n, d, w = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6])
T = w - d // 2
code = [int(l, 16) for l in open(code_f) if l.strip()]
cs = set(code)
cand = [int(l, 16) for l in open(cand_f) if l.strip()]
cand = [c for c in cand if c not in cs]
conf = {}
for c in cand:
    s = tuple(i for i, x in enumerate(code) if T < (c & x).bit_count() < w)
    if len(s) <= 2:
        conf[c] = s
ok = lambda a, b: (a & b).bit_count() <= T  # noqa: E731
by0 = [c for c, s in conf.items() if len(s) == 0]
by1, by2 = defaultdict(list), defaultdict(list)
for c, s in conf.items():
    if len(s) == 1:
        by1[s[0]].append(c)
    elif len(s) == 2:
        by2[s].append(c)
print(f"code {len(code)}; candidates with 0/1/2 conflicts: {len(by0)}/{sum(map(len, by1.values()))}/{sum(map(len, by2.values()))}")
if by0:
    print("free word exists (1-for-0 move):", hex(by0[0]))
found = None
for i, L in by1.items():  # 1-for-2
    for a, b in itertools.combinations(L, 2):
        if ok(a, b):
            found = ([i], [a, b]); break
    if found:
        break
print("1-for-2 improving move:", "YES" if found else "none")
if not found:
    pairs = set(by2) | {tuple(sorted((i, j))) for i in by1 for j in by1 if i < j}
    for (i, j) in pairs:
        L = by2.get((i, j), []) + by1.get(i, []) + by1.get(j, [])
        for a, b, c in itertools.combinations(L, 3):
            if ok(a, b) and ok(a, c) and ok(b, c):
                found = ([i, j], [a, b, c]); break
        if found:
            break
    print("2-for-3 improving move:", "YES" if found else "none")
if found:
    rem, add = found
    new = [x for k, x in enumerate(code) if k not in rem] + add
    open(code_f + ".improved", "w").write("".join(f"{v:08x}\n" for v in new))
    print(f"improved code with {len(new)} words written to {code_f}.improved")
