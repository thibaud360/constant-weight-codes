#!/usr/bin/env python3
"""Sweep the GAP transitive-group catalogue: for each target cell and each transitive group of degree
m in {n, n-1, n-2} (other positions fixed), enumerate all valid orbits on weight-w words and run an
exact clique search for a code strictly larger than the table bound. Middle-weight cells (2w = n) also
get the complement-closed variant. Results: gsweep.csv, logs/gsweep.log, records/.
Usage: gsweep.py WORKERS SECONDS_PER_GROUP"""
import csv
import os
import subprocess
import sys
import threading
import time

os.chdir(os.path.dirname(os.path.abspath(__file__)))
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 3
SECS = int(sys.argv[2]) if len(sys.argv) > 2 else 120
CAP = 70000
os.makedirs("gs", exist_ok=True)
lock = threading.Lock()


def log(m):
    with lock:
        open("logs/gsweep.log", "a").write(time.strftime("%Y-%m-%d %H:%M:%S ") + m + "\n")


def load_groups(m):
    path = f"groups/trans{m}.txt"
    if not os.path.exists(path):
        return []
    out = []
    for line in open(path):
        parts = line.split("|")
        head = parts[0].split()
        gens = [list(map(int, p.split())) for p in parts[1:] if p.strip()]
        out.append((int(head[0]), int(head[1]), gens))
    return out


def run(cmd, env=None, timeout=None):
    e = dict(os.environ)
    e.update(env or {})
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=e, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return -9, "", "timeout"


done = set()
if os.path.exists("gsweep.csv"):
    for r in csv.DictReader(open("gsweep.csv")):
        done.add((r["n"], r["d"], r["w"], r["group"], r["compl"]))


def job(c, m, gid, order, gens, compl):
    n, d, w, lower = int(c["n"]), int(c["d"]), int(c["w"]), int(c["lower"])
    label = f"T{m}_{gid}" + (f"+{n-m}fix" if n > m else "")
    key = (str(n), str(d), str(w), label, str(int(compl)))
    if key in done:
        return
    tag = f"{n}_{d}_{w}_{label}_{int(compl)}_{threading.get_ident()}"
    gf, of, qf = f"gs/g_{tag}.txt", f"gs/o_{tag}.txt", f"gs/q_{tag}.hex"
    open(gf, "w").write("\n".join(" ".join(map(str, g + list(range(m, n)))) for g in gens) + "\n")
    env = {"OR_COMPL": "1"} if compl else {}
    t0 = time.time()
    rc, out, err = run(["./orbits_c", str(n), str(d), str(w), gf, "-", "0", str(CAP), of], env=env, timeout=7200)
    valid = None
    for l in err.splitlines():
        if l.startswith("orbits "):
            valid = int(l.split("valid ")[1].split(";")[0])
    complete = valid is not None and valid <= CAP
    found, status = str(lower), "skipped"
    if valid:
        rc, out, err = run(["./oclique", of, str(n), str(d), str(w), str(lower), str(SECS), qf],
                           env={"OC_SAMEGROUP": "1"}, timeout=SECS + 3600)
        res = out.split()
        found, status = (res[0], res[1]) if len(res) >= 2 else ("?", (err.strip()[-80:] or "error"))
    with lock:
        new = not os.path.exists("gsweep.csv")
        with open("gsweep.csv", "a", newline="") as f:
            wr = csv.writer(f)
            if new:
                wr.writerow(["n", "d", "w", "table", "group", "order", "compl", "valid_orbits", "all_orbits",
                             "found", "search", "secs"])
            wr.writerow([n, d, w, lower, label, order, int(compl), valid, int(complete), found, status,
                         int(time.time() - t0)])
    if found.isdigit() and int(found) > lower and os.path.exists(qf):
        rc, vout, _ = run([sys.executable, "verify.py", qf, str(n), str(d), str(w)])
        if rc == 0:
            size = int(found)
            rec = f"records/A_{n}_{d}_{w}_{size}.txt"
            with open(rec, "w") as fo:
                for l in open(qf):
                    if l.strip():
                        v = int(l, 16)
                        fo.write("".join("1" if v >> i & 1 else "0" for i in range(n)) + "\n")
            rc2, vout2, _ = run([sys.executable, "verify.py", rec, str(n), str(d), str(w)])
            open(rec + ".verify.txt", "w").write(vout2.strip() + f"\nmethod: exact clique over orbits of "
                                                  f"transitive group {label} (order {order}), compl={int(compl)}\n")
            log(f"*** RECORD A({n},{d},{w}) >= {size} via {label} compl={int(compl)}: {vout2.strip()}")
        else:
            log(f"A({n},{d},{w}) {label}: candidate FAILED verify: {vout.strip()}")
    elif found.isdigit() and int(found) > lower:
        log(f"A({n},{d},{w}) {label}: found {found} but no output file")
    for p in (gf, of):
        try:
            os.remove(p)
        except OSError:
            pass


cells = ([c for c in csv.DictReader(open("priority.csv"))] if os.path.exists("priority.csv") else []) + \
    [c for c in csv.DictReader(open("queue.csv"))]
per_cell = []
for c in cells:
    n, w = int(c["n"]), int(c["w"])
    js = []
    for m in (n, n - 1, n - 2):
        for gid, order, gens in load_groups(m):
            for compl in ((False, True) if 2 * w == n else (False,)):
                js.append((c, m, gid, order, gens, compl))
    js.sort(key=lambda j: -j[3])  # big groups first: fewer orbits, fastest
    per_cell.append(js)
jobs = []
while any(per_cell):  # round-robin across cells, in rank order
    for js in per_cell:
        if js:
            jobs.append(js.pop(0))
log(f"gsweep: {len(jobs)} jobs over {len(cells)} cells")
qi = {"i": 0}
ql = threading.Lock()


def worker():
    while True:
        with ql:
            if qi["i"] >= len(jobs):
                return
            j = jobs[qi["i"]]
            qi["i"] += 1
        try:
            job(*j)
        except Exception as ex:  # noqa
            log(f"job crashed {j[0]['n']},{j[0]['d']},{j[0]['w']} T{j[1]}_{j[2]}: {ex!r}")


ts = [threading.Thread(target=worker) for _ in range(WORKERS)]
for t in ts:
    t.start()
for t in ts:
    t.join()
log("gsweep done")
