#!/usr/bin/env python3
"""Write SUMMARY.md from results.csv, records/ and the coordinator log. Usage: summary.py [loop_seconds]"""
import csv
import glob
import os
import sys
import time

os.chdir(os.path.dirname(os.path.abspath(__file__)))


def once():
    rows = list(csv.DictReader(open("results.csv"))) if os.path.exists("results.csv") else []
    best = {}
    for r in rows:
        k = (int(r["n"]), int(r["d"]), int(r["w"]))
        if k not in best or int(r["our_best"]) > int(best[k]["our_best"]):
            best[k] = r
    recs = sorted(glob.glob("records/A_*.txt"))
    recs = [p for p in recs if not p.endswith(".verify.txt")]
    running = []
    if os.path.exists("logs/coordinator.log"):
        lines = open("logs/coordinator.log").read().splitlines()
        started, done = {}, set()
        for l in lines:
            if " starts A(" in l:
                started[l.split(" starts ")[1].split(" pass")[0]] = l[:19]
            if " done A(" in l:
                done.add(l.split(" done ")[1].split(" pass")[0])
        running = [f"{c} (since {t[11:16]})" for c, t in started.items() if c not in done]
    out = [f"# Brouwer table run — summary ({time.strftime('%Y-%m-%d %H:%M')} server time)", ""]
    out.append(f"- Cells finished: {len(best)} (runs: {len(rows)})")
    out.append(f"- Records (strictly above the table, verified): **{len(recs)}**")
    for p in recs:
        v = open(p + ".verify.txt").read().strip().replace("\n", " — ") if os.path.exists(p + ".verify.txt") else ""
        out.append(f"  - `{os.path.basename(p)}`: {v}")
    if best:
        ties = [k for k, r in best.items() if int(r["our_best"]) == int(r["table_lower"])]
        closest = sorted(best.items(), key=lambda kv: -float(kv[1]["ratio"]))
        out.append(f"- Cells where we matched the table: {len(ties)}")
        top = closest[0]
        out.append(f"- Best ratio to the table: A{top[0]} {top[1]['our_best']} / {top[1]['table_lower']} ({float(top[1]['ratio']):.3f})")
    out.append(f"- Running now: {', '.join(running) if running else 'nothing'}")
    out += ["", "| cell | table | ours | ratio | method | pass | time |", "|---|---|---|---|---|---|---|"]
    for k, r in sorted(best.items(), key=lambda kv: -float(kv[1]["ratio"])):
        out.append(f"| A{k} | {r['table_lower']} | {r['our_best']} | {float(r['ratio']):.3f} | {r['method']} | {r['pass']} | {int(r['time_s'])//60} min |")
    open("SUMMARY.md", "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        while True:
            try:
                once()
            except Exception as ex:  # noqa
                open("logs/summary.err", "a").write(repr(ex) + "\n")
            time.sleep(float(sys.argv[1]))
    else:
        once()
