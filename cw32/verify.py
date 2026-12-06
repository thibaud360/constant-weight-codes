#!/usr/bin/env python3
"""Verify a constant-weight code: n=32, w=15, d>=12. One 32-char 0/1 string per line."""
import sys

N, W, D = 32, 15, 12


def main(path):
    words = []
    with open(path) as f:
        for ln, line in enumerate(f, 1):
            s = line.strip()
            if not s:
                continue
            if len(s) != N or any(c not in "01" for c in s):
                print(f"FAIL line {ln}: not a {N}-char 0/1 string: {s!r}")
                return 1
            if s.count("1") != W:
                print(f"FAIL line {ln}: weight {s.count('1')} != {W}")
                return 1
            words.append(int(s, 2))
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
                print(f"FAIL: lines {i+1},{j+1} at distance {dd} < {D}")
                return 1
    print(f"OK: {len(words)} words, n={N}, w={W}, min distance {mind} (>= {D})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
