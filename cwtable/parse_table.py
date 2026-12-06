#!/usr/bin/env python3
"""Parse Brouwer's Andw.html into targets.csv (n<=32, deduplicated by w <-> n-w).
Columns: n,d,w,lower,upper,lower_tag,upper_tag,new_here,has_code_link"""
import csv
import re
import sys

html = open(sys.argv[1] if len(sys.argv) > 1 else "raw/Andw.html", encoding="utf-8").read()
secs = re.split(r'<h1><a name="d(\d+)">', html)
rows_out = {}
for k in range(1, len(secs), 2):
    d = int(secs[k])
    body = secs[k + 1]
    # first table of the section only (the main one)
    m = re.search(r"<table.*?</table>", body, re.S)
    if not m:
        continue
    table = m.group(0)
    trs = re.findall(r"<tr>(.*?)</tr>", table, re.S)
    ws = [int(x) for x in re.findall(r"<th>(\d+)</th>", trs[0])]
    for tr in trs[1:]:
        th = re.match(r"\s*<th>(\d+)</th>", tr)
        if not th:
            continue
        n = int(th.group(1))
        tds = re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)
        for i, td in enumerate(tds):
            if i >= len(ws):
                break
            w = ws[i]
            new_here = 'class="nw"' in td
            link = "href=" in td
            hm = re.search(r'href="([^"]+)"', td)
            href = hm.group(1) if hm else ""
            # separate lower and upper parts at the '-' between numbers (outside tags)
            plain = re.sub(r"<sup>(.*?)</sup>", r"{\1}", td)
            plain = re.sub(r"<[^>]+>", "", plain).strip()
            mm = re.match(r"^(\d+)\.?(?:\{([^}]*)\})?\s*(?:-\s*(\d+)(?:\{([^}]*)\})?)?", plain)
            if not mm:
                continue
            lo = int(mm.group(1))
            lt = mm.group(2) or ""
            up = int(mm.group(3)) if mm.group(3) else lo
            ut = mm.group(4) or ""
            if n > 32:
                continue
            wc = min(w, n - w)
            key = (n, d, wc)
            rec = dict(n=n, d=d, w=wc, lower=lo, upper=up, lower_tag=lt, upper_tag=ut,
                       new_here=int(new_here), has_code_link=int(link), href=href, href_w=w if href else "")
            # keep the entry with the better lower bound if both w and n-w are listed
            if key not in rows_out or rows_out[key]["lower"] < lo:
                rows_out[key] = rec
with open("targets.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(next(iter(rows_out.values())).keys()))
    wr.writeheader()
    for key in sorted(rows_out):
        wr.writerow(rows_out[key])
print(len(rows_out), "cells written to targets.csv")
