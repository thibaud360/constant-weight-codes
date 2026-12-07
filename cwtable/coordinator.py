#!/usr/bin/env python3
"""Phase-2 coordinator: runs on the server. Usage: nohup python3 coordinator.py WORKERS BUDGET_S &

Queue order: queue.csv (top 30), then a second pass with 4x budget for cells that reached >= 98 % of
the table bound, then the rest of ranked.csv. One cell per worker; a cell is claimed with an atomic
mkdir in claims/ so two workers never take the same (cell, pass).

Per cell: starting points (cosets of shortened extended BCH/RM codes, two coordinate choices; the
table's own code when it links a plain word list) -> ILS on a conflict-limited pool around the 3 best
starts -> two re-centred ILS rounds around the best code. Every candidate is checked with verify.py;
a code counts only if verify passes, and is a record only if strictly above the table lower bound.
"""
import csv
import fcntl
import os
import subprocess
import sys
import threading
import time
import urllib.request

ROOT = os.path.dirname(os.path.abspath(__file__))
os.chdir(ROOT)
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 6
BUDGET = float(sys.argv[2]) if len(sys.argv) > 2 else 1800
for dname in ("claims", "work", "records", "logs"):
    os.makedirs(dname, exist_ok=True)
lock = threading.Lock()


def log(msg):
    with lock:
        with open("logs/coordinator.log", "a") as f:
            f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")


def run(cmd, env=None, timeout=None):
    e = dict(os.environ)
    if env:
        e.update(env)
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=e, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        return -9, "", "timeout"


def nlines(path):
    try:
        return sum(1 for l in open(path) if l.strip())
    except OSError:
        return 0


def verify(path, n, d, w):
    rc, out, err = run([sys.executable, "verify.py", path, str(n), str(d), str(w)])
    return rc == 0, (out + err).strip()


_cache_lock = threading.Lock()


def fetch_words(n, d, w, href):
    """Download (cached) and decode a table code; return its words with weight w, or None."""
    if not href:
        return None
    os.makedirs("cache", exist_ok=True)
    raw = os.path.join("cache", href.replace("/", "_"))
    with _cache_lock:
        if not os.path.exists(raw):
            try:
                time.sleep(2)  # polite spacing between downloads
                req = urllib.request.Request("https://aeb.win.tue.nl/codes/" + href,
                                             headers={"User-Agent": "Mozilla/5.0 (research script)"})
                data = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", "replace")
                open(raw, "w").write(data)
            except Exception as ex:  # noqa
                log(f"fetch {href} failed: {ex}")
                return None
    data = open(raw).read()
    import decode_cwc
    mask = (1 << n) - 1
    for rev, pad in ((False, False), (True, False), (False, True), (True, True)):
        try:
            ws = decode_cwc.parse(data, n, reverse=rev, pad_start=pad)
        except Exception as ex:  # noqa
            log(f"cannot decode {href}: {ex}")
            return None
        if ws and all(v.bit_count() == n - w for v in ws):
            ws = [(~v) & mask for v in ws]
        if not ws or any(v >> n or v.bit_count() != w for v in ws):
            continue
        if all((a ^ b).bit_count() >= d for i, a in enumerate(ws) for b in ws[i + 1:]):
            return ws
    log(f"{href}: decoded code did not check in either orientation")
    return None


def write_start(words, path, n, d, w, label):
    open(path, "w").write("".join(f"{v:08x}\n" for v in words))
    ok, msg = verify(path, n, d, w)
    log(f"A({n},{d},{w}) start {label}: {msg}")
    return ok


def table_starts(n, d, w, wdir):
    """The cell's own table code, plus codes derived from neighbouring cells' codes."""
    out = []

    def tget(n2, w2):
        if w2 < 0 or w2 > n2:
            return None
        t = targets.get((str(n2), str(d), str(min(w2, n2 - w2))))
        return fetch_words(n2, d, w2, t["href"]) if t and t.get("href") else None

    own = tget(n, w)
    if own:
        p = os.path.join(wdir, "table.hex")
        if write_start(own, p, n, d, w, "table code"):
            out.append((len(own) + 0.5, p, "table code"))
    # shorten from n+1: weight w (drop a 0-coordinate) or weight w+1 (drop a 1-coordinate)
    for w2, bitval in ((w, 0), (w + 1, 1)):
        if n + 1 > 32:
            break
        ws = tget(n + 1, w2)
        if not ws:
            continue
        best = max(range(n + 1), key=lambda j: sum(1 for v in ws if (v >> j & 1) == bitval))
        sub = [v for v in ws if (v >> best & 1) == bitval]
        sub = [((v & ((1 << best) - 1)) | ((v >> (best + 1)) << best)) for v in sub]
        p = os.path.join(wdir, f"short_w{w2}.hex")
        if write_start(sub, p, n, d, w, f"shortened from A({n+1},{d},{w2})"):
            out.append((len(sub), p, f"shortened A({n+1},{d},{w2})"))
    # lengthen from n-1: weight w (add 0 column) or weight w-1 (add 1 column)
    for w2, bit in ((w, 0), (w - 1, 1)):
        ws = tget(n - 1, w2)
        if not ws:
            continue
        sub = [v | (bit << (n - 1)) for v in ws]
        p = os.path.join(wdir, f"length_w{w2}.hex")
        if write_start(sub, p, n, d, w, f"lengthened from A({n-1},{d},{w2})"):
            out.append((len(sub), p, f"lengthened A({n-1},{d},{w2})"))
    return out


def ils_round(n, d, w, base, init, secs, seed, wdir, tag, cap=25000, kmax=8):
    T = w - d // 2
    pool = os.path.join(wdir, f"pool_{tag}.hex")
    for attempt in range(4):
        rc, _, err = run(["./pool", str(n), str(d), str(w), base, str(kmax), str(cap), str(seed), pool],
                         env={"NT": "1"})
        if rc != 0:
            log(f"A({n},{d},{w}) pool failed: {err[-300:]}")
            return None
        out = os.path.join(wdir, f"ils_{tag}.hex")
        rc, _, err = run(["./ils", pool, str(secs), str(seed), out, init],
                         env={"CW_T": str(T), "CW_MAXMEM": "1500000000"}, timeout=secs + 900)
        if rc == 3:  # adjacency too large: shrink pool
            cap //= 2
            continue
        open(os.path.join(wdir, f"ils_{tag}.log"), "w").write(err[-4000:])
        try:
            os.remove(pool)
        except OSError:
            pass
        return out if nlines(out) else None
    return None


def process(cell, budget, pas):
    n, d, w, lower = int(cell["n"]), int(cell["d"]), int(cell["w"]), int(cell["lower"])
    name = f"{n}_{d}_{w}"
    wdir = os.path.join("work", f"{name}_p{pas}")
    os.makedirs(wdir, exist_ok=True)
    t0 = time.time()
    starts = []  # (size, path, label)
    if d <= 16:
        for seed in (0, 1):
            rc, out, err = run(["./coset", str(n), str(d), str(w), "3", str(seed), os.path.join(wdir, f"coset{seed}")],
                               env={"NT": "1"}, timeout=1800)
            for k in range(3):
                p = os.path.join(wdir, f"coset{seed}_{k}.hex")
                if nlines(p):
                    starts.append((nlines(p), p, f"coset s{seed}#{k}"))
    starts += table_starts(n, d, w, wdir)
    prev = os.path.join("work", f"{name}_p{pas-1}", "best.hex")
    if pas > 1 and nlines(prev):
        starts.append((nlines(prev) + 0.7, prev, "previous pass best"))
    if not starts:
        log(f"A({n},{d},{w}) no starting point")
        return 0, "none"
    starts.sort(key=lambda x: -x[0])
    log(f"A({n},{d},{w}) pass {pas}: starts " + ", ".join(f"{int(s)} ({lab})" for s, _, lab in starts[:6]))
    best, best_path, method = 0, None, ""

    def consider(path, label):
        nonlocal best, best_path, method
        k = nlines(path) if path else 0
        if k > best:
            ok, msg = verify(path, n, d, w)
            if ok:
                best, method = k, label
                best_path = os.path.join(wdir, "best.hex")
                with open(path) as src, open(best_path, "w") as dst:
                    dst.write(src.read())
                if best > lower:
                    save_record(n, d, w, best_path, best, msg, label)
            else:
                log(f"A({n},{d},{w}) candidate from {label} FAILED verify: {msg}")

    for s, p, lab in starts:
        consider(p, lab)
    top = starts[:3]
    per = budget * 0.45 / max(1, len(top))
    for i, (s, p, lab) in enumerate(top):
        left = budget - (time.time() - t0)
        per_i = max(60, min(per, left * 0.4))
        r = ils_round(n, d, w, p, p, per_i, 10 + i + 100 * pas, wdir, f"A{i}")
        consider(r, f"ILS from {lab}")
    for j, frac in enumerate((0.3, 0.25)):
        left = budget - (time.time() - t0)
        if left < 60 or not best_path:
            break
        secs = min(left - 30, budget * frac)
        cur = os.path.join(wdir, f"recentre{j}.hex")
        with open(best_path) as src, open(cur, "w") as dst:
            dst.write(src.read())
        r = ils_round(n, d, w, cur, cur, secs, 50 + j + 100 * pas, wdir, f"B{j}", cap=30000, kmax=10)
        consider(r, f"re-centred ILS ({method})")
    return best, method


def save_record(n, d, w, path, size, msg, label):
    words = [int(l, 16) for l in open(path) if l.strip()]
    out = f"records/A_{n}_{d}_{w}_{size}.txt"
    with open(out, "w") as f:
        for v in words:
            f.write("".join("1" if v >> i & 1 else "0" for i in range(n)) + "\n")
    ok, vmsg = verify(out, n, d, w)
    open(out + ".verify.txt", "w").write(vmsg + f"\nmethod: {label}\n")
    log(f"*** RECORD A({n},{d},{w}) >= {size} ({label}); verify: {vmsg}")


def append_result(row):
    new = not os.path.exists("results.csv")
    with open("results.csv", "a", newline="") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        wr = csv.writer(f)
        if new:
            wr.writerow(["n", "d", "w", "table_lower", "our_best", "ratio", "method", "pass", "time_s", "finished"])
        wr.writerow(row)
        fcntl.flock(f, fcntl.LOCK_UN)


queue = ([dict(r) for r in csv.DictReader(open("priority.csv"))] if os.path.exists("priority.csv") else []) + \
    [dict(r) for r in csv.DictReader(open("queue.csv"))]  # priority: large upper/lower gap cells first
ranked = [dict(r) for r in csv.DictReader(open("ranked.csv"))]
targets = {(r["n"], r["d"], r["w"]): r for r in csv.DictReader(open("targets.csv"))}
seen = {(q["n"], q["d"], q["w"]) for q in queue}
rest = []
for r in ranked:
    k = (r["n"], r["d"], r["w"])
    if k not in seen:
        t = targets[k]
        rest.append(dict(n=r["n"], d=r["d"], w=r["w"], lower=r["lower"], upper=r["upper"], tag=r["tag"],
                         href=t.get("href", ""), href_w=t.get("href_w", "")))
pass2 = []
qlock = threading.Lock()
state = {"i": 0}


def priority_job():
    if not os.path.exists("priority.csv"):
        return None
    for c in csv.DictReader(open("priority.csv")):
        cl = f"claims/{c['n']}_{c['d']}_{c['w']}_p1"
        try:
            os.mkdir(cl)
            return (dict(c), BUDGET, 1)
        except FileExistsError:
            continue
    return None


def next_job():
    with qlock:
        j = priority_job()
        if j:
            return j
        while True:
            if state["i"] < len(queue):
                c = queue[state["i"]]; state["i"] += 1; job = (c, BUDGET, 1)
            elif pass2:
                c = pass2.pop(0); job = (c, BUDGET * 4, 2)
            elif rest:
                c = rest.pop(0); job = (c, BUDGET, 1)
            else:
                return None
            cl = f"claims/{c['n']}_{c['d']}_{c['w']}_p{job[2]}"
            try:
                os.mkdir(cl)
                return job
            except FileExistsError:
                continue


def worker(k):
    while True:
        job = next_job()
        if not job:
            return
        c, budget, pas = job
        t0 = time.time()
        log(f"worker {k} starts A({c['n']},{c['d']},{c['w']}) pass {pas}, table {c['lower']}, budget {budget:.0f}s")
        try:
            best, method = process(c, budget, pas)
        except Exception as ex:  # noqa
            log(f"worker {k} A({c['n']},{c['d']},{c['w']}) crashed: {ex!r}")
            best, method = 0, "crash"
        lower = int(c["lower"])
        ratio = best / lower if lower else 0
        append_result([c["n"], c["d"], c["w"], lower, best, f"{ratio:.4f}", method, pas,
                       int(time.time() - t0), time.strftime("%Y-%m-%d %H:%M")])
        log(f"worker {k} done A({c['n']},{c['d']},{c['w']}) pass {pas}: {best} vs table {lower} ({method})")
        if pas == 1 and ratio >= 0.98 and best <= lower:
            with qlock:
                pass2.append(c)


threads = [threading.Thread(target=worker, args=(k,)) for k in range(WORKERS)]
for t in threads:
    t.start()
for t in threads:
    t.join()
log("queue exhausted")
