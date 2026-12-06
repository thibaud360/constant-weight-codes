#!/usr/bin/env python3
"""Decode a Brouwer cwc code file into explicit words (hex, bit i = position i).
Formats: plain 0/1 lines; '$BASE=16' hex lines; '$EXEC cycle [L1 L2 ...]' (each block of consecutive
positions is cyclically shifted simultaneously; no lengths = one block of length n); '$EXEC orbit'
(permutation generators in cycle notation up to a '..' line, then orbit representatives).
Usage: decode_cwc.py FILE N OUT.hex   -> prints the number of words."""
import re
import sys

last_gens = []  # generators (permutations of bit positions) used by the last parse()


def parse(text, n, reverse=False, pad_start=False):
    lines = [l.strip() for l in text.splitlines() if l.strip() and not l.strip().startswith("#")]
    if not lines:
        return []
    head = lines[0]
    global last_gens
    last_gens = []
    if head.startswith("$BASE=16"):
        return [int(l, 16) for l in lines[1:]]
    if not head.startswith("$EXEC"):
        return [sum(1 << i for i, c in enumerate(l) if c == "1") for l in lines]
    parts = head.split()
    kind = parts[1]
    if kind == "cycle":
        given = [int(x) for x in parts[2:]]
        first = next((l for l in lines[1:] if l != ".."), "")
        if " " in first:  # segment structure given by spaces: cycle segments whose length is listed
            segs = [len(x) for x in first.split()]
            lens = segs
            cyc = [(L in given) if given else (L == max(segs)) for L in segs]
        else:
            lens = given or [n]
            if sum(lens) > n:
                raise ValueError(f"cycle lengths {lens} exceed {n}")
            cyc = [True] * len(lens)
            if sum(lens) < n:  # remaining positions are fixed points
                extra = [1] * (n - sum(lens))
                lens = extra + lens if pad_start else lens + extra
                cyc = [False] * len(extra) + cyc if pad_start else cyc + [False] * len(extra)
        perm, pos = list(range(n)), 0
        for L, c in zip(lens, cyc):
            for i in range(L):
                perm[pos + i] = pos + ((i + 1) % L if c else i)
            pos += L
        gens = [perm]
        reps = [l for l in lines[1:] if l != ".."]
    elif kind == "orbit":
        gens, k = [], 1
        while k < len(lines) and lines[k] != "..":
            perm = list(range(n))
            for cyc in re.findall(r"\(([^)]*)\)", lines[k]):
                pts = [int(x) for x in cyc.split(",") if x.strip()]
                for i, p in enumerate(pts):
                    perm[p] = pts[(i + 1) % len(pts)]
            gens.append(perm)
            k += 1
        reps = []
        for l in lines[k + 1:]:
            if l == "..":
                break
            reps.append(l)
    else:
        raise ValueError("unknown $EXEC " + kind)
    last_gens = gens
    words = set()
    for r in (x.replace(" ", "") for x in reps):
        if len(r) != n or set(r) - {"0", "1"}:
            raise ValueError(f"bad representative {r!r}")
        if reverse:
            r = r[::-1]
        v = sum(1 << i for i, c in enumerate(r) if c == "1")
        stack = [v]
        while stack:
            x = stack.pop()
            if x in words:
                continue
            words.add(x)
            for g in gens:
                y = 0
                for i in range(n):
                    if x >> i & 1:
                        y |= 1 << g[i]
                if y not in words:
                    stack.append(y)
    return sorted(words)


if __name__ == "__main__":
    f, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    ws = parse(open(f).read(), n, reverse=len(sys.argv) > 4 and sys.argv[4] == "rev")
    with open(out, "w") as o:
        for v in ws:
            o.write(f"{v:08x}\n")
    print(len(ws))
