#!/usr/bin/env python3
"""Covering-array coordinator: runs ca_sa row-reduction jobs on target cells, round after round with new
seeds, until stopped. Any array smaller than the table's best size is checked by two independent exact
checkers (our ca_check.c and the table's own ca_verify.py) before it is saved to records/.
Logs: logs/coord.log, results.csv (one row per job). Usage: ca_coord.py WORKERS SECONDS_PER_JOB"""
import csv
import glob
import hashlib
import os
import shutil
import subprocess
import sys
import threading
import time

os.chdir(os.path.dirname(os.path.abspath(__file__)))
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 5
SECS = int(sys.argv[2]) if len(sys.argv) > 2 else 1800
lock = threading.Lock()


def log(m):
    with lock:
        open("logs/coord.log", "a").write(time.strftime("%Y-%m-%d %H:%M:%S ") + m + "\n")


def best_known(t, v, k):
    """Best known N for (t,k,v): smallest listed N over rows with k' >= k (column deletion)."""
    best = None
    for r in TABLE:
        if r["t"] == str(t) and r["v"] == str(v) and r["tier"] in ("CITED", "VERIFIED") and int(r["k"]) >= k:
            n = int(r["N"])
            best = n if best is None or n < best else best
    return best


TABLE = list(csv.DictReader(open("ca_table.csv")))
JOBS = []  # (t, v, k, start file or "random:N"); t3 v10 first (fused SCPHF arrays leave a lot of slack)
for f in sorted(glob.glob("arrays/CA_*_3_*_10.txt"), key=lambda f: int(f.split("_")[3])):
    n, t, k, v = map(int, os.path.basename(f)[3:-4].split("_"))
    if 25 <= k <= 50:
        JOBS.append((3, 10, k, f))
for k in (21, 24, 28, 33, 40, 50):
    JOBS.append((3, 6, k, "arrays/CA_624_3_104_6.txt"))
TARGET = {(t, v, k): best_known(t, v, k) for t, v, k, _ in JOBS}
# newer best sizes not yet in our copy of the table (merged PRs etc.): override.csv rows t,v,k,N
if os.path.exists("override.csv"):
    for r in csv.DictReader(open("override.csv")):
        key = (int(r["t"]), int(r["v"]), int(r["k"]))
        if key in TARGET and int(r["N"]) < TARGET[key]:
            TARGET[key] = int(r["N"])
# one job per cell (several start arrays may exist for the same k)
seen = set()
JOBS = [j for j in JOBS if not ((j[0], j[1], j[2]) in seen or seen.add((j[0], j[1], j[2])))]
state = {"round": 0, "i": 0}
ql = threading.Lock()


def next_job():
    with ql:
        if state["i"] >= len(JOBS):
            state["i"] = 0
            state["round"] += 1
        j = JOBS[state["i"]]
        state["i"] += 1
        return j, state["round"]


def check(path, t, v):
    a = subprocess.run(["./ca_check", path, str(t), str(v)], capture_output=True, text=True)
    b = subprocess.run([sys.executable, "-I", "ca_verify.py", path, str(t), str(v)], capture_output=True, text=True)
    return a.returncode == 0 and b.returncode == 0, (a.stdout + a.stderr).strip(), (b.stdout + b.stderr).strip()


def run_job(t, v, k, start, rnd, wid):
    best = TARGET[(t, v, k)]
    # start from the smallest array we have for this cell: ours (records/) or the current best (arrays/)
    cands = glob.glob(f"records/CA_*_{t}_{k}_{v}.txt") + glob.glob(f"arrays/CA_*_{t}_{k}_{v}.txt")
    if cands and not start.startswith("random:"):
        start = min(cands, key=lambda f: int(os.path.basename(f).split("_")[1]))
    n0 = int(os.path.basename(start).split("_")[1])
    seed = 1000 * rnd + 17 * k + v
    prefix = f"runs/r{rnd}_t{t}v{v}k{k}_s{seed}"
    # target: the first size that would beat the table (but never more than 8 rows below the start in one go)
    nt = max(best - 1, n0 - 8) if n0 >= best else n0 - 1
    t0 = time.time()
    p = subprocess.run(["./ca_sa", start, str(t), str(v), str(k), str(nt), str(SECS), str(seed), prefix],
                       capture_output=True, text=True, timeout=SECS + 600)
    outs = sorted(glob.glob(prefix + "_*.txt"), key=lambda f: int(f.rsplit("_", 1)[1][:-4]))
    ours = int(outs[0].rsplit("_", 1)[1][:-4]) if outs else None
    with lock:
        new = not os.path.exists("results.csv")
        with open("results.csv", "a", newline="") as fo:
            w = csv.writer(fo)
            if new:
                w.writerow(["t", "v", "k", "table_best", "start_N", "our_best", "seed", "secs", "finished"])
            w.writerow([t, v, k, best, n0, ours or "", seed, int(time.time() - t0), time.strftime("%Y-%m-%d %H:%M")])
    log(f"worker {wid} CA(t={t},k={k},v={v}) round {rnd}: start {n0}, table {best}, ours {ours} "
        f"({p.stdout.strip()})")
    for f in outs:
        n = int(f.rsplit("_", 1)[1][:-4])
        if n < best:
            ok, ca, cb = check(f, t, v)
            if ok:
                rec = f"records/CA_{n}_{t}_{k}_{v}.txt"
                shutil.copy(f, rec)
                h = hashlib.sha256(open(rec, "rb").read()).hexdigest()
                open(rec + ".verify.txt", "w").write(
                    f"ca_check: {ca}\nca_verify.py: {cb}\nsha256: {h}\ntable best (ca_table.csv, k'>={k}): {best}\n"
                    f"method: SA row reduction (ca_sa.c) from {start}, seed {seed}\n")
                log(f"*** RECORD CA({n};{t},{k},{v}) < table {best}: {ca} | {cb}")
            else:
                log(f"CA({n};{t},{k},{v}) candidate FAILED a check: {ca} | {cb}")
        else:
            os.remove(f)  # not a record: keep the disk clean


def worker(wid):
    while not os.path.exists("STOP"):
        (t, v, k, start), rnd = next_job()
        try:
            run_job(t, v, k, start, rnd, wid)
        except Exception as ex:  # noqa
            log(f"worker {wid} job CA(t={t},k={k},v={v}) crashed: {ex!r}")


log(f"ca_coord: {len(JOBS)} jobs, {WORKERS} workers, {SECS}s each; targets " +
    ", ".join(f"t{t}v{v}k{k}:{TARGET[(t, v, k)]}" for t, v, k, _ in JOBS))
ts = [threading.Thread(target=worker, args=(i,)) for i in range(WORKERS)]
for th in ts:
    th.start()
for th in ts:
    th.join()
