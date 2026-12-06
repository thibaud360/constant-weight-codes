#!/usr/bin/env python3
"""Rank weak cells of targets.csv. Writes ranked.csv and prints the top list.
Heuristics: gap U/L, generic vs dedicated-search source tag, neighbour-implied value, tractable size."""
import csv
import math

T = {}
for r in csv.DictReader(open("targets.csv")):
    for k in ("n", "d", "w", "lower", "upper", "new_here", "has_code_link"):
        r[k] = int(r[k])
    T[(r["n"], r["d"], r["w"])] = r


def get(n, d, w):
    if w < 0 or w > n:
        return None
    return T.get((n, d, min(w, n - w)))


SKIP = {(32, 12, 13), (32, 12, 15)}
# sources that are recent (2026) or dedicated computer searches: likely already squeezed
RECENT = set("Ad Al Bo Bol Can Car Cha Di Doe Du Dz E Fe Fr Ga Gi Gu Ha Hu L Lin Mad Mea Mi Moe Mur Ol Pan Pe "
             "Pil Pl R Ra Riy Sa San Sma Smi Sta YZW".split())
DEDICATED_OLD = set("BHLÖ Nu G Ö Ch Ko ACL Bl Ji BJi EB Ex To JX Ho".split())
GENERIC = set("s sb sd l d j p x CXY BCH OA t gs bibd".split())

out = []
for (n, d, w), r in T.items():
    L, U, tag = r["lower"], r["upper"], r["lower_tag"].strip()
    if (n, d, w) in SKIP or L >= U or w < 4 or d >= 2 * w:
        continue
    if L > 4000 or L < 12:
        continue
    gap = math.log(U / L)
    # neighbour-implied estimates (Johnson-type scaling of neighbours' lower bounds)
    ests = []
    for (dn, dw, f) in ((-1, 0, lambda x: x * n / (n - w)), (-1, -1, lambda x: x * n / w),
                        (1, 0, lambda x: x * (n + 1 - w) / (n + 1)), (1, 1, lambda x: x * (w + 1) / (n + 1))):
        nb = get(n + dn, d, w + dw)
        if nb and n + dn <= 32:
            ests.append((f(nb["lower"]), f"{n+dn},{d},{w+dw}:{nb['lower']}"))
    best_est, best_nb = max(ests) if ests else (L, "")
    best_est = min(best_est, U)
    nbr = math.log(max(best_est, L) / L)
    # free improvements: monotonicity A(n,d,w) >= A(n-1,d,w), A(n-1,d,w-1)
    free = []
    for (dn, dw) in ((-1, 0), (-1, -1)):
        nb = get(n + dn, d, w + dw)
        if nb and nb["lower"] > L:
            free.append(f"{n+dn},{d},{w+dw}:{nb['lower']}")
    first = tag.split()[0] if tag else ""
    if first in RECENT:
        tb, tdesc = -1.5, f"recent search ({tag})"
    elif first in DEDICATED_OLD:
        tb, tdesc = -0.5, f"dedicated older search ({tag})"
    elif first in GENERIC:
        tb, tdesc = 0.6, f"generic construction ({tag})"
    elif first in ("c", "g"):
        tb, tdesc = 0.2, f"group/cyclic construction ({tag})"
    elif first == "":
        tb, tdesc = (0.3, "unmarked, n>28 simple construction") if n > 28 else (0.0, "unmarked BSSS 1990")
    else:
        tb, tdesc = 0.0, f"tag {tag}"
    if n >= 29 and (d, w) in {(6,5),(6,6),(8,5),(8,6),(8,7),(10,6),(10,7),(10,8),(12,7),(12,8),(14,8)}:
        tb -= 0.6; tdesc += "; SHP/MS heuristic-searched family"
    if r["new_here"]:
        tb -= 0.3
    # feasibility: prefer moderate sizes
    feas = 0.0 if 30 <= L <= 2500 else -0.4
    score = gap * 0.5 + nbr * 3.0 + tb + feas + (5 if free else 0)
    out.append(dict(n=n, d=d, w=w, lower=L, upper=U, tag=tag, score=round(score, 3), gap=round(U / L, 2),
                    nb_est=round(best_est, 1), nb_from=best_nb, why=tdesc, free="; ".join(free)))
out.sort(key=lambda x: -x["score"])
with open("ranked.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    wr.writeheader()
    wr.writerows(out)
for i, x in enumerate(out[:45], 1):
    print(f"{i:2d} A({x['n']},{x['d']},{x['w']}) L={x['lower']} U={x['upper']} gap={x['gap']} "
          f"nb_est={x['nb_est']} ({x['nb_from']}) {x['why']} {('FREE ' + x['free']) if x['free'] else ''} s={x['score']}")
