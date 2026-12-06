#!/usr/bin/env python3
"""Verify a constant-weight code. Usage: verify.py FILE N D W
FILE: one N-char 0/1 string per line (hex words also accepted, bit i = position i).
Checks length N, weight W, all distinct, pairwise distance >= D; prints the count."""
import sys


def main(path, N, D, W):
    words = []
    for ln, line in enumerate(open(path), 1):
        s = line.strip()
        if not s:
            continue
        if len(s) == N and set(s) <= {"0", "1"}:
            v = sum(1 << i for i, c in enumerate(s) if c == "1")
        else:
            try:
                v = int(s, 16)
            except ValueError:
                print(f"FAIL line {ln}: not a {N}-char 0/1 string: {s!r}")
                return 1
            if v >> N:
                print(f"FAIL line {ln}: word longer than {N} bits")
                return 1
        if v.bit_count() != W:
            print(f"FAIL line {ln}: weight {v.bit_count()} != {W}")
            return 1
        words.append(v)
    if len(set(words)) != len(words):
        print("FAIL: duplicate words")
        return 1
    mind = N
    for i in range(len(words)):
        a = words[i]
        for j in range(i + 1, len(words)):
            dd = (a ^ words[j]).bit_count()
            if dd < mind:
                mind = dd
            if dd < D:
                print(f"FAIL: words {i+1},{j+1} at distance {dd} < {D}")
                return 1
    print(f"OK: {len(words)} words, n={N}, w={W}, min distance {mind} (>= {D})")
    return 0


if __name__ == "__main__":
    a = sys.argv
    sys.exit(main(a[1], int(a[2]) if len(a) > 2 else 32, int(a[3]) if len(a) > 3 else 12,
                  int(a[4]) if len(a) > 4 else 15))
