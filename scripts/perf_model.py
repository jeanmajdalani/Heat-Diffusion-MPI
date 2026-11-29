#!/usr/bin/env python3
"""Performance model of the strip and block solvers (Part 4, Section 8.3 of the project) and its comparison
with the measurements of the cluster.

Model (time of one step, background notes Task 8.2):
    T_step(P, N) = T_comp + T_comm
    T_comp = max over ranks of  (owned nodes) x c(VM, N) x memory factor     (c = measured ns per node-step)
    T_comm = sum over the halo phases of  max over ranks of  max(t_link(out), t_link(in))
    t_link(m) = t_s + m t_w          fitted separately for small messages (<= 32 KiB, "eager") and for
                                     large ones (>= 64 KiB, "rendezvous") on the ping-pong of the VM pair.
Strips use two phases (rows of N+1 doubles, up then down); Blocks use four phases (two row phases of
n_x doubles, two column phases of n_y doubles, columns being strided). The rank placement
(--map-by node or slot, hostfile order node1, node2, jean) is reproduced from the 'hostslots' column of
results/cluster_summary.csv (run scripts/cluster_summary.py first).

Inputs : results/pingpong_*.csv, results/baseline_jean.csv, results/single_node_baseline_node{1,2}.raw.log,
         results/cluster_summary.csv
Outputs: results/model_vs_measured.csv, results/model_params.csv, results/model_vs_measured.png,
         results/model_strong_scaling.png, results/model_crossover.csv, results/model_real_cluster.png
Usage  : python3 scripts/perf_model.py [--results results] [--plateau 2] [--ts-us 1 --bw-gbs 10]
Assumptions (written down on purpose): halo messages of different rank pairs do not compete for the same
link; when k > plateau ranks share a VM and N >= 2048 the per-rank compute time is multiplied by k/plateau
(the stencil is memory-bandwidth bound); compute rates of VMs that are not measured at N are interpolated
in log N.
"""
import argparse
import csv
import math
import os
import re
import statistics as st
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

COL = {"strips": "#257de0", "blocks": "#f47230"}
ORDER = ["node1", "node2", "jean"]            # hostfile order used for all cluster runs
PAIR_FILE = {frozenset({"node1", "node2"}): "pingpong_node1_node2.csv",
             frozenset({"node1", "jean"}): "pingpong_node1_jean.csv",
             frozenset({"node2", "jean"}): "pingpong_node2_jean.csv"}
EAGER_MAX, RDV_MIN = 32768, 65536              # Open MPI 4.1.6 TCP: eager up to 64 KiB, rendezvous above


# ------------------------------------------------------------------ inputs
def read_pingpong(path):
    pts = defaultdict(list)
    for r in csv.reader(open(path)):
        try:
            pts[int(r[0])].append(float(r[2]))
        except (ValueError, IndexError):
            continue
    return {b: st.median(v) for b, v in pts.items()}


def fit(points, lo, hi):
    xs = [b for b in sorted(points) if lo <= b <= hi]
    ys = [points[b] for b in xs]
    tw_mb, ts = np.polyfit([x / 1e6 for x in xs], ys, 1)     # x in MB: well-conditioned fit
    return max(ts, 0.0), max(tw_mb / 1e6, 1e-12)


class Link:
    def __init__(self, points):
        self.small = fit(points, 8, EAGER_MAX)
        self.large = fit(points, RDV_MIN, 1 << 30)

    def t(self, m):
        ts, tw = self.small if m < RDV_MIN else self.large
        return ts + m * tw


def load_links(res, ts_us=None, bw_gbs=None):
    links = {}
    for pair, fn in PAIR_FILE.items():
        links[pair] = Link(read_pingpong(os.path.join(res, fn)))
    links["same"] = Link(read_pingpong(os.path.join(res, "pingpong_same_vm_shm.csv")))
    return links


class Synthetic:                                 # an idealised link, e.g. a real cluster
    def __init__(self, ts, tw):
        self.small = self.large = (ts, tw)

    def t(self, m):
        return self.small[0] + m * self.small[1]


def load_rates(res):
    """c[vm] = {N: seconds per node-step} from the serial baselines."""
    c = defaultdict(dict)
    rows = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(res, "baseline_jean.csv"))):
        rows[int(r["N"])].append(float(r["t_total"]) / int(r["steps"]) / (int(r["N"]) - 1) ** 2)
    c["jean"] = {n: st.median(v) for n, v in rows.items()}
    for vm in ("node1", "node2"):
        rows, n = defaultdict(list), None
        for line in open(os.path.join(res, f"single_node_baseline_{vm}.raw.log")):
            m = re.match(r"\w+ N=(\d+) REP", line)
            if m:
                n = int(m.group(1))
                continue
            m = re.search(r"steps=(\d+).*t_total=([\d.e+-]+)", line)
            if m and n:
                rows[n].append(float(m.group(2)) / int(m.group(1)) / (n - 1) ** 2)
        c[vm] = {k: st.median(v) for k, v in rows.items()}
    return c


def rate(c, vm, N):
    ns = sorted(c[vm])
    ys = [c[vm][k] for k in ns]
    return float(np.interp(math.log(N), [math.log(k) for k in ns], ys))


# ------------------------------------------------------------------ geometry
def dims_create(P):
    best = (P, 1)
    for b in range(1, int(P ** 0.5) + 1):
        if P % b == 0:
            best = (P // b, b)
    return best


def count_of(M, parts, c):
    return M // parts + (1 if c < M % parts else 0)


def layout(decomp, P, N):
    """(rows, cols, [(ny, nx) per rank])  rank = row*cols + col; strips: cols = 1 and nx = N-1."""
    M = N - 1
    if decomp == "strips":
        pr, pc = P, 1
    else:
        pr, pc = dims_create(P)
    own = []
    for r in range(pr):
        for c in range(pc):
            own.append((count_of(M, pr, r), count_of(M, pc, c) if decomp == "blocks" else M))
    return pr, pc, own


def place(P, map_by, hostslots):
    """Open MPI placement. hostslots e.g. 'node1:2,node2:2,jean:16' (hostfile order)."""
    slots = {}
    for item in hostslots.split(","):
        if item:
            k, v = item.split(":")
            slots[k] = int(v)
    hosts = [h for h in ORDER if h in slots] or ["node1"]
    free = {h: slots.get(h, P) for h in hosts}
    out = []
    if map_by == "slot":
        for h in hosts:
            while free[h] > 0 and len(out) < P:
                out.append(h)
                free[h] -= 1
    else:
        while len(out) < P and any(free[h] > 0 for h in hosts):
            for h in hosts:
                if free[h] > 0 and len(out) < P:
                    out.append(h)
                    free[h] -= 1
    while len(out) < P:                          # oversubscription: cycle
        out.append(hosts[len(out) % len(hosts)])
    return out


# ------------------------------------------------------------------ model
def step_time(decomp, N, P, vms, links, c, plateau=2.0):
    pr, pc, own = layout(decomp, P, N)
    cnt = defaultdict(int)
    for v in vms:
        cnt[v] += 1

    def link(a, b):
        if a == b:
            return links["same"]
        return links[frozenset({a, b})] if frozenset({a, b}) in links else links["default"]

    comp = 0.0
    for r, (ny, nx) in enumerate(own):
        mult = max(1.0, cnt[vms[r]] / plateau) if N >= 2048 else 1.0
        comp = max(comp, ny * nx * rate(c, vms[r], N) * mult)      # rate in s per node-step

    def rank(i, j):
        return i * pc + j

    def phase(dr, dc, msg_of):
        """all ranks send to (row+dr, col+dc) and receive from (row-dr, col-dc)"""
        worst = 0.0
        for i in range(pr):
            for j in range(pc):
                r = rank(i, j)
                tt = 0.0
                ti, tj = i + dr, j + dc
                if 0 <= ti < pr and 0 <= tj < pc:
                    tt = max(tt, link(vms[r], vms[rank(ti, tj)]).t(msg_of(r)))
                si, sj = i - dr, j - dc
                if 0 <= si < pr and 0 <= sj < pc:
                    tt = max(tt, link(vms[r], vms[rank(si, sj)]).t(msg_of(rank(si, sj))))
                worst = max(worst, tt)
        return worst

    row_msg = lambda r: own[r][1] * 8          # n_x doubles (strips: N-1+... ~ N+1 in the code)
    col_msg = lambda r: own[r][0] * 8          # n_y doubles
    if decomp == "strips":
        row_msg = lambda r: (N + 1) * 8        # the code sends N+1 doubles per row
    comm = 0.0
    if P > 1:
        comm += phase(1, 0, row_msg) + phase(-1, 0, row_msg)
        if decomp == "blocks":
            comm += phase(0, 1, col_msg) + phase(0, -1, col_msg)
    return comp, comm


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    ap.add_argument("--plateau", type=float, default=2.0)
    ap.add_argument("--ts-us", type=float, default=1.0, help="latency of the 'real cluster' scenario")
    ap.add_argument("--bw-gbs", type=float, default=10.0, help="bandwidth of the 'real cluster' scenario")
    a = ap.parse_args()
    res = a.results
    links = load_links(res)
    links["default"] = links[frozenset({"node1", "node2"})]
    c = load_rates(res)

    # parameters table
    with open(os.path.join(res, "model_params.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["link", "ts_small_ms", "bandwidth_small_MBps", "ts_large_ms", "bandwidth_large_MBps"])
        for k, L in links.items():
            if k == "default":
                continue
            name = "same VM (shared memory)" if k == "same" else "-".join(sorted(k))
            w.writerow([name, round(L.small[0] * 1e3, 4), round(1 / L.small[1] / 1e6, 2),
                        round(L.large[0] * 1e3, 4), round(1 / L.large[1] / 1e6, 2)])
    with open(os.path.join(res, "model_params.csv")) as fh:
        print(fh.read())

    # measured vs predicted
    summ = list(csv.DictReader(open(os.path.join(res, "cluster_summary.csv"))))
    out = []
    for r in summ:
        if r["vms"] == "one-vm":
            continue
        N, P, steps = int(r["N"]), int(r["P"]), int(r["steps"])
        vms = place(P, r["map_by"], r["hostslots"])
        comp, comm = step_time(r["decomp"], N, P, vms, links, c, a.plateau)
        pred = (comp + comm) * steps
        meas = float(r["t_total_med"])
        out.append({"vms": r["vms"], "hostslots": r["hostslots"], "decomp": r["decomp"], "map_by": r["map_by"], "N": N, "P": P,
                    "placement": "/".join({"node1": "n1", "node2": "n2", "jean": "j"}[v] for v in vms), "reps": r["reps"],
                    "measured_s": meas, "predicted_s": round(pred, 4), "ratio_meas_over_pred": round(meas / pred, 3),
                    "pred_comm_share": round(comm / (comp + comm), 3), "meas_comm_share": r["comm_share"]})
    with open(os.path.join(res, "model_vs_measured.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    # figure 1: measured vs predicted
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    for d in ("strips", "blocks"):
        pts = [(o["predicted_s"] / int(1) , o["measured_s"], o["P"]) for o in out if o["decomp"] == d and o["P"] > 1]
        ax.scatter([p[0] for p in pts], [p[1] for p in pts], color=COL[d], label=d.capitalize(), s=34,
                   marker="o" if d == "strips" else "s", alpha=.85)
    lim = [1e-2, 3e3]
    ax.plot(lim, lim, color="#8a8f98", lw=1, ls=":")
    ax.plot(lim, [2 * x for x in lim], color="#c9ccd1", lw=.8, ls=":")
    ax.plot(lim, [x / 2 for x in lim], color="#c9ccd1", lw=.8, ls=":")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("model prediction (s, 500 steps)"); ax.set_ylabel("measured median (s)")
    ax.set_title("Model against measurements, 2 and 3 VMs\n(dotted: y = x, x/2, 2x)", fontsize=10)
    ax.grid(alpha=.25); ax.legend(fontsize=8.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(res, "model_vs_measured.png"), dpi=170); plt.close(fig)

    # figure 2: time per step against P, model lines and measured points (3 VMs)
    three = [o for o in out if o["vms"] == "jean+node1+node2"]
    Ns = [512, 2048, 8192]
    fig, axs = plt.subplots(2, 3, figsize=(11.5, 6.4), sharex=True)
    for ri, mb in enumerate(["node", "slot"]):
        for ci, N in enumerate(Ns):
            ax = axs[ri][ci]
            for d in ("strips", "blocks"):
                Pm, Tm = [], []
                for P in range(1, 7):
                    rows = [o for o in three if o["decomp"] == d and o["map_by"] == mb and o["N"] == N and o["P"] == P]
                    if rows:
                        best = max(rows, key=lambda o: int(o["reps"]))
                        Pm.append(P); Tm.append(best["measured_s"] / 500)
                ax.plot(Pm, Tm, "o" if d == "strips" else "s", color=COL[d], ms=6, ls="none", label=f"{d} measured")
                vmsP = {P: place(P, mb, "node1:2,node2:2,jean:2") for P in range(1, 7)}
                Pp, Tp = [], []
                for P in range(1, 7):
                    cp, cm = step_time(d, N, P, vmsP[P], links, c, a.plateau)
                    Pp.append(P); Tp.append(cp + cm)
                ax.plot(Pp, Tp, "-" if d == "strips" else "--", color=COL[d], lw=1.5, label=f"{d} model")
            ax.set_yscale("log"); ax.grid(alpha=.25)
            ax.set_title(f"N = {N}, --map-by {mb}", fontsize=9.5)
            if ci == 0:
                ax.set_ylabel("time per step (s)")
            if ri == 1:
                ax.set_xlabel("P")
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
    axs[0][0].legend(fontsize=7.5, ncol=2)
    fig.suptitle("Strips and Blocks on Jean + node1 + node2 over Tailscale: measurements and model", fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(res, "model_strong_scaling.png"), dpi=170); plt.close(fig)

    # crossover: smallest N for which two (or four) ranks beat one rank on the VM pair
    rows = []
    for pair in (("node1", "node2"), ("node1", "jean"), ("node2", "jean")):
        for d in ("strips", "blocks"):
            for P in (2, 4):
                vms = [pair[i % 2] for i in range(P)]
                found = None
                for N in [int(512 * 2 ** (k / 4)) for k in range(0, 4 * 8 + 1)]:
                    cp1, _ = step_time(d, N, 1, [pair[0]], links, c, a.plateau)
                    cpP, cmP = step_time(d, N, P, vms, links, c, a.plateau)
                    if cpP + cmP < cp1:
                        found = N
                        break
                rows.append([f"{pair[0]}-{pair[1]}", d, P, found if found else ">131072"])
    with open(os.path.join(res, "model_crossover.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pair", "decomp", "P", "smallest_N_where_model_says_P_ranks_beat_1_rank"])
        w.writerows(rows)

    # real-cluster scenario: ts = 1 us, bandwidth bw, one rank per node, compute rate of Jean's VM
    syn = {"same": links["same"], "default": Synthetic(a.ts_us * 1e-6, 1 / (a.bw_gbs * 1e9))}
    c_real = {"nodeX": c["jean"]}
    fig, axs = plt.subplots(1, 3, figsize=(11.5, 3.9), sharey=True)
    Pset = [1, 2, 4, 8, 16, 32, 64]
    for ax, N in zip(axs, Ns):
        for d in ("strips", "blocks"):
            sp = []
            for P in Pset:
                vms = [f"n{i}" for i in range(P)]
                cr = {v: c["jean"] for v in vms}
                cp, cm = step_time(d, N, P, vms, syn, cr, a.plateau)
                cp1, _ = step_time(d, N, 1, ["n0"], syn, {"n0": c["jean"]}, a.plateau)
                sp.append(cp1 / (cp + cm))
            ax.plot(Pset, sp, "-o" if d == "strips" else "--s", color=COL[d], label=d, ms=4)
        ax.plot(Pset, Pset, ":", color="#8a8f98", lw=1)
        ax.set_xscale("log", base=2); ax.set_yscale("log", base=2)
        ax.set_title(f"N = {N}", fontsize=10); ax.set_xlabel("P (one rank per node)"); ax.grid(alpha=.25)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[0].set_ylabel("predicted speed-up S(P)"); axs[0].legend(fontsize=8.5)
    fig.suptitle(f"Model for a real cluster: t_s = {a.ts_us:g} us, bandwidth {a.bw_gbs:g} GB/s (dotted: ideal)", fontsize=10.5)
    fig.tight_layout(); fig.savefig(os.path.join(res, "model_real_cluster.png"), dpi=170); plt.close(fig)
    print("wrote model_params.csv, model_vs_measured.csv/.png, model_strong_scaling.png, model_crossover.csv, model_real_cluster.png")


if __name__ == "__main__":
    main()
