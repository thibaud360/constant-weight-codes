#!/usr/bin/env python3
"""Convert hex-per-line words to 32-char 0/1 strings (bit i of the word = character i)."""
import sys
for line in open(sys.argv[1]):
    s = line.strip()
    if s:
        v = int(s, 16)
        print("".join("1" if v >> i & 1 else "0" for i in range(32)))
