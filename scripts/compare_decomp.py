#!/usr/bin/env python3
"""Strips vs Blocks on one VM, from results/strong_jean_summary.csv.

Writes results/compare_strips_blocks.csv (one row per N and P) and results/compare_strips_blocks.png
(ratio t_blocks / t_strips versus P, one line per N; below 1 = Blocks faster).
Usage: python3 scripts/compare_decomp.py [--summary results/strong_jean_summary.csv] [--out results]
"""
import argparse
import csv
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = {512: "#257de0", 2048: "#f47230", 8192: "#00b894"}

ap = argparse.ArgumentParser()
ap.add_argument("--summary", default="results/strong_jean_summary.csv")
ap.add_argument("--out", default="results")
a = ap.parse_args()

d = {}
for r in csv.DictReader(open(a.summary)):
    d[(r["decomp"], int(r["N"]), int(r["P"]))] = r
Ns = sorted({k[1] for k in d})
Ps = sorted({k[2] for k in d})

os.makedirs(a.out, exist_ok=True)
rows = []
for N in Ns:
    for P in Ps:
        s, b = d.get(("strips", N, P)), d.get(("blocks", N, P))
        if not s or not b:
            continue
        ts, tb = float(s["t_median_s"]), float(b["t_median_s"])
        rows.append({"N": N, "P": P, "t_strips_s": ts, "t_blocks_s": tb, "ratio_blocks_over_strips": round(tb / ts, 3),
                     "comm_share_strips": s["comm_share"], "comm_share_blocks": b["comm_share"],
                     "speedup_strips": s["speedup"], "speedup_blocks": b["speedup"]})
with open(os.path.join(a.out, "compare_strips_blocks.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

fig, ax = plt.subplots(figsize=(7.4, 4.4))
ax.axhline(1.0, color="#8a8f98", lw=1, ls=":")
for N in Ns:
    pts = [(r["P"], r["ratio_blocks_over_strips"]) for r in rows if r["N"] == N]
    ax.plot([p for p, _ in pts], [v for _, v in pts], "-o", color=COLORS.get(N, None), label=f"N = {N}")
ax.set_xlabel("P (processes, one VM)"); ax.set_ylabel("t_blocks / t_strips  (below 1: Blocks faster)")
ax.set_title("Strips vs Blocks on one VM (median of 3 runs)", fontsize=10.5)
ax.set_xticks(Ps); ax.grid(alpha=.25); ax.legend(fontsize=8.5)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(os.path.join(a.out, "compare_strips_blocks.png"), dpi=170)
print("wrote", os.path.join(a.out, "compare_strips_blocks.csv"), "and", os.path.join(a.out, "compare_strips_blocks.png"))
