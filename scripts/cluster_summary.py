#!/usr/bin/env python3
"""Aggregate every cluster benchmark in results/ into one table (median of the repetitions).

A run set is a results/<name>.csv produced by scripts/benchmark.sh (columns decomp,map_by,N,P,rep,steps,r,
t_total,t_comp,t_comm). The matching results/<name>.raw.log header tells which hostfile was used; from it we
derive the machines involved ("vms") and their slots ("hostslots", used by perf_model.py to reproduce the placement of
the ranks), so that two-VM and three-VM runs are never mixed. Without a raw log the file name decides.

Output: results/cluster_summary.csv with one row per (vms, decomp, map_by, N, P):
  vms, hostslots, reps, t_total_med, t_total_min, t_total_max, t_comp_med, t_comm_med, comm_share, t_step_s (= median / steps)
Usage: python3 scripts/cluster_summary.py [--results results] [--out results/cluster_summary.csv]
"""
import argparse
import csv
import glob
import os
import re
import statistics as st
from collections import defaultdict

NAMES = {"100.112.127.82": "node1", "100.74.132.105": "node2", "100.107.239.37": "jean"}
SKIP_PREFIX = ("strong_jean", "weak_jean", "baseline_jean", "compare", "pingpong", "convergence", "cluster_summary")


def hosts_of(raw_log):
    """Return (frozenset of VM names, {vm: slots}) from the '# hostfile:' block of a raw log, or (None, {})."""
    vms, slots = [], {}
    inblock = False
    try:
        lines = open(raw_log, errors="replace").read().splitlines()
    except OSError:
        return None, {}
    for line in lines[:15]:
        if line.startswith("# hostfile:") and line.strip() == "# hostfile:":
            inblock = True
            continue
        if inblock:
            m = re.match(r"#\s+(\S+)\s+slots=(\d+)", line)
            if m:
                name = NAMES.get(m.group(1), m.group(1))
                vms.append(name)
                slots[name] = int(m.group(2))
            else:
                break
    return (frozenset(vms) if vms else None), slots


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    ap.add_argument("--out", default="results/cluster_summary.csv")
    a = ap.parse_args()

    groups = defaultdict(list)       # key -> list of (t_total, t_comp, t_comm, steps)
    for f in sorted(glob.glob(os.path.join(a.results, "*.csv"))):
        base = os.path.basename(f)
        if base.startswith(SKIP_PREFIX) or "summary" in base or base.endswith(".tmp"):
            continue
        try:
            rows = list(csv.DictReader(open(f)))
        except Exception:
            continue
        if not rows or not {"decomp", "map_by", "N", "P", "t_total", "t_comp", "t_comm", "steps"} <= set(rows[0]):
            continue
        vms, slots = hosts_of(f[:-4] + ".raw.log")
        if vms is None:                            # no raw log next to the csv: infer from the file name
            if base.startswith("three_node"):
                vms, slots = frozenset(NAMES.values()), {"node1": 2, "node2": 2, "jean": 2}   # cluster/hosts_three_2slots
            elif "node1_node2" in base:
                vms, slots = frozenset({"node1", "node2"}), {"node1": 1, "node2": 1}
            else:
                vms, slots = frozenset({"one-vm"}), {}   # local runs without a hostfile
        label = "+".join(sorted(vms))
        hostslots = ",".join(f"{k}:{slots[k]}" for k in ("node1", "node2", "jean") if k in slots)
        for r in rows:
            try:
                key = (label, hostslots, r["decomp"], r["map_by"], int(r["N"]), int(r["P"]))
                groups[key].append((float(r["t_total"]), float(r["t_comp"]), float(r["t_comm"]), int(r["steps"]), base, r["rep"]))
            except (ValueError, KeyError):
                continue

    out = []
    for key in sorted(groups):
        # Several files may hold the same repetition (copies); keep one value per (file-independent) measurement.
        seen, vals = set(), []
        for t, c, m, s, base, rep in groups[key]:
            sig = (round(t, 6), round(c, 6), round(m, 6))
            if sig in seen:
                continue
            seen.add(sig)
            vals.append((t, c, m, s))
        tt = [v[0] for v in vals]
        tc = [v[1] for v in vals]
        tm = [v[2] for v in vals]
        steps = vals[0][3]
        med = st.median(tt)
        out.append({"vms": key[0], "hostslots": key[1], "decomp": key[2], "map_by": key[3], "N": key[4], "P": key[5], "reps": len(vals),
                    "steps": steps, "t_total_med": round(med, 4), "t_total_min": round(min(tt), 4),
                    "t_total_max": round(max(tt), 4), "t_comp_med": round(st.median(tc), 4),
                    "t_comm_med": round(st.median(tm), 4), "comm_share": round(st.median(tm) / med, 3) if med else "",
                    "t_step_s": round(med / steps, 6)})
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print(f"wrote {a.out}: {len(out)} rows")


if __name__ == "__main__":
    main()
