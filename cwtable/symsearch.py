#!/usr/bin/env python3
"""Symmetric exact search: for each cell, for groups G = Z_p x| Z_k (x -> r^j x + i mod p on p points,
other n-p points fixed; p prime <= n, k | p-1), plus the record code's own group, enumerate ALL valid
G-orbits (if they fit under CAP) and run an exact max weighted clique for a code strictly larger than
the table bound. Verified records go to records/. Logs to logs/symsearch.log and sym_results.csv.
Usage: symsearch.py WORKERS SECONDS_PER_GROUP [cells from queue.csv: all]"""
import csv
import os
import subprocess
import sys
import threading
import time
from math import gcd

os.chdir(os.path.dirname(os.path.abspath(__file__)))
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 3
SECS = int(sys.argv[2]) if len(sys.argv) > 2 else 600
CAP = 70000
os.makedirs("sym", exist_ok=True)
os.makedirs("records", exist_ok=True)
lock = threading.Lock()


def log(m):
    with lock:
        open("logs/symsearch.log", "a").write(time.strftime("%Y-%m-%d %H:%M:%S ") + m + "\n")


def primes_upto(n):
    return [p for p in range(5, n + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def prim_root(p):
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, q))):
            return g


def groups_for(n):
    """(label, generators) for Z_p x| Z_k with p prime, n-p <= 3 fixed points, 40 <= |G| <= 3000."""
    out = []
    for p in primes_upto(n):
        if n - p > 3:
            continue
        g = prim_root(p)
        for k in range(1, p):
            if (p - 1) % k:
                continue
            order = p * k
            if order < 40 or order > 3000:
                continue
            shift = [(i + 1) % p if i < p else i for i in range(n)]
            gens = [shift]
            if k > 1:
                r = pow(g, (p - 1) // k, p)
                gens.append([(r * i) % p if i < p else i for i in range(n)])
            out.append((f"Z{p}xZ{k}+{n-p}fix", gens, order))
    return out


def record_group(n, d, w):
    t = TARGETS.get((str(n), str(d), str(w)))
    if not t or not t.get("href"):
        return None
    raw = os.path.join("cache", t["href"].replace("/", "_"))
    if not os.path.exists(raw):
        return None
    import decode_cwc
    data = open(raw).read()
    for rev in (False, True):
        try:
            ws = decode_cwc.parse(data, n, reverse=rev)
        except Exception:  # noqa
            return None
        if decode_cwc.last_gens and ws and all((a ^ b).bit_count() >= d for i, a in enumerate(ws) for b in ws[i + 1:]):
            return ("record group", decode_cwc.last_gens, 0)
    return None


def run(cmd, env=None, timeout=None):
    e = dict(os.environ)
    e.update(env or {})
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=e, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return -9, "", "timeout"


def do_cell(c):
    n, d, w, lower = int(c["n"]), int(c["d"]), int(c["w"]), int(c["lower"])
    gl = groups_for(n)
    rg = record_group(n, d, w)
    if rg:
        gl = [rg] + gl
    for label, gens, order in gl:
        tag = f"{n}_{d}_{w}_{label.replace(' ', '_')}"
        gf = f"sym/g_{tag}.txt"
        open(gf, "w").write("\n".join(" ".join(map(str, g)) for g in gens) + "\n")
        of = f"sym/o_{tag}.txt"
        rc, out, err = run(["./orbits", str(n), str(d), str(w), gf, "-", "0", str(CAP), of], timeout=3600)
        info = err.strip().splitlines()
        valid = None
        for l in info:
            if l.startswith("orbits "):
                valid = int(l.split("valid ")[1].split(";")[0])
        complete = valid is not None and valid <= CAP
        rc, out, err = run(["./oclique", of, str(n), str(d), str(w), str(lower), str(SECS), f"sym/q_{tag}.hex"],
                           env={"OC_SAMEGROUP": "1"}, timeout=SECS + 1800)
        res = out.strip()
        found = res.split()[0] if res else "?"
        status = res.split()[1] if len(res.split()) > 1 else err.strip()[-100:]
        log(f"A({n},{d},{w}) {label} |G|={order or '?'} valid orbits {valid} ({'all' if complete else 'sample'}): "
            f"{found} vs table {lower}, search {status}")
        with lock:
            new = not os.path.exists("sym_results.csv")
            with open("sym_results.csv", "a", newline="") as f:
                wr = csv.writer(f)
                if new:
                    wr.writerow(["n", "d", "w", "table", "group", "valid_orbits", "all_orbits", "found", "search", "time"])
                wr.writerow([n, d, w, lower, label, valid, int(complete), found, status, time.strftime("%Y-%m-%d %H:%M")])
        q = f"sym/q_{tag}.hex"
        if os.path.exists(q) and found.isdigit() and int(found) > lower:
            rc, vout, _ = run([sys.executable, "verify.py", q, str(n), str(d), str(w)])
            if rc == 0:
                size = int(found)
                rec = f"records/A_{n}_{d}_{w}_{size}.txt"
                with open(rec, "w") as fo:
                    for l in open(q):
                        if l.strip():
                            v = int(l, 16)
                            fo.write("".join("1" if v >> i & 1 else "0" for i in range(n)) + "\n")
                rc2, vout2, _ = run([sys.executable, "verify.py", rec, str(n), str(d), str(w)])
                open(rec + ".verify.txt", "w").write(vout2.strip() + f"\nmethod: exact clique over {label}-orbits\n")
                log(f"*** RECORD A({n},{d},{w}) >= {size} via {label}: {vout2.strip()}")
            else:
                log(f"A({n},{d},{w}) {label}: candidate FAILED verify: {vout.strip()}")
        for fpath in (of,):
            try:
                os.remove(fpath)
            except OSError:
                pass


TARGETS = {(r["n"], r["d"], r["w"]): r for r in csv.DictReader(open("targets.csv"))}
cells = list(csv.DictReader(open("queue.csv")))
qi = {"i": 0}
ql = threading.Lock()


def worker():
    while True:
        with ql:
            if qi["i"] >= len(cells):
                return
            c = cells[qi["i"]]
            qi["i"] += 1
        try:
            do_cell(c)
        except Exception as ex:  # noqa
            log(f"A({c['n']},{c['d']},{c['w']}) crashed: {ex!r}")


ts = [threading.Thread(target=worker) for _ in range(WORKERS)]
for t in ts:
    t.start()
for t in ts:
    t.join()
log("symsearch done")
