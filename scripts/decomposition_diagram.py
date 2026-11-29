#!/usr/bin/env python3
"""Decomposition diagrams for the report (Strips vs 2D Blocks) and halo-volume comparison.

Outputs (default in results/):
  decomposition.png   : (a) Strips, (b) Blocks, (c) ghost layers + MPI_Type_vector of one block
  halo_volume.png     : doubles sent per process per step, Strips vs Blocks, versus P
Usage: python3 scripts/decomposition_diagram.py [--out results] [--N 13] [--P 6] [--bigN 8192]
The block layout reproduces src/heat_blocks.hpp exactly: MPI_Dims_create(P,2) -> dims = {rows, cols},
count_of(dim,c) = M/dims + (c < M%dims), M = N-1.
"""
import argparse
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

C_STRIP, C_BLOCK, C_GREY = "#257de0", "#f47230", "#8a8f98"
PALETTE = ["#cfe3fb", "#fde0cf", "#d3f2e8", "#e7dcf7", "#fbefc4", "#f9d4dc", "#d9e8cf", "#d5dce6",
           "#f3d9c0", "#c9ecf0", "#e8d0e8", "#e0e6b8"]


def dims_create(P):
    """What MPI_Dims_create(P, 2, {0,0}) returns: most balanced pair, dims[0] >= dims[1]."""
    best = (P, 1)
    for b in range(1, int(P ** 0.5) + 1):
        if P % b == 0:
            best = (P // b, b)
    return best


def split(M, parts):
    """(first, count) of each part, first index counted from 1, same formulas as the C++ code."""
    out = []
    for c in range(parts):
        cnt = M // parts + (1 if c < M % parts else 0)
        first = 1 + c * (M // parts) + min(c, M % parts)
        out.append((first, cnt))
    return out


def panel_grid(ax, N, boxes, title, color):
    M = N - 1
    S = N + 1  # nodes 0..N: boundary ring (grey) + M x M interior
    ax.set_xlim(0, S); ax.set_ylim(0, S); ax.set_aspect("equal")
    ax.add_patch(Rectangle((0, 0), S, S, fc="#eceef1", ec="#444", lw=1.2, zorder=0))
    for k in range(1, N):
        ax.plot([k, k], [0, S], color="#d9dce1", lw=0.5, zorder=0)
        ax.plot([0, S], [k, k], color="#d9dce1", lw=0.5, zorder=0)
    centers = {}
    for rank, (x0, nx, y0, ny) in boxes.items():
        ax.add_patch(Rectangle((x0 - 0.0, y0 - 0.0), nx, ny, fc=PALETTE[rank % len(PALETTE)], ec=color, lw=1.8, alpha=.95))
        ax.text(x0 + nx / 2, y0 + ny / 2, f"rank {rank}\n{nx}x{ny}", ha="center", va="center", fontsize=8.5)
        centers[rank] = (x0 + nx / 2, y0 + ny / 2, nx, ny, x0, y0)
    ax.set_title(title, fontsize=10.5)
    ax.set_xticks([]); ax.set_yticks([])
    ax.text(S / 2, -0.9, "x  (i)", ha="center", fontsize=8, color=C_GREY)
    ax.text(-0.9, S / 2, "y  (j)", va="center", rotation=90, fontsize=8, color=C_GREY)
    return centers


def arrows(ax, centers, pairs, color):
    for a, b in pairs:
        xa, ya = centers[a][:2]; xb, yb = centers[b][:2]
        ax.add_patch(FancyArrowPatch((xa, ya), (xb, yb), arrowstyle="<->", mutation_scale=9, lw=1.1,
                                     color=color, shrinkA=14, shrinkB=14, zorder=5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results")
    ap.add_argument("--N", type=int, default=13)
    ap.add_argument("--P", type=int, default=6)
    ap.add_argument("--bigN", type=int, default=8192)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    N, P = a.N, a.P
    M = N - 1
    S_ = N + 1
    pr, pc = dims_create(P)

    # ---------------- figure 1: decomposition ----------------
    fig = plt.figure(figsize=(14.5, 5.6))
    ax1 = fig.add_axes([0.03, 0.10, 0.28, 0.78])
    ax2 = fig.add_axes([0.35, 0.10, 0.28, 0.78])
    ax3 = fig.add_axes([0.67, 0.10, 0.31, 0.78])

    rows = split(M, P)
    strips = {r: (1, M, rows[r][0], rows[r][1]) for r in range(P)}
    c1 = panel_grid(ax1, N, strips, f"(a) Strips: P={P} horizontal bands, 1-D chain\n2 neighbours, 2 messages / step", C_STRIP)
    arrows(ax1, c1, [(r, r + 1) for r in range(P - 1)], C_STRIP)

    ry, cx = split(M, pr), split(M, pc)
    blocks, rank = {}, 0
    for iy in range(pr):
        for ix in range(pc):
            blocks[rank] = (cx[ix][0], cx[ix][1], ry[iy][0], ry[iy][1]); rank += 1
    c2 = panel_grid(ax2, N, blocks, f"(b) Blocks: P={P} -> MPI_Dims_create gives {pr}x{pc} (rows x cols)\nup to 4 neighbours, 4 messages / step", C_BLOCK)
    pairs = []
    for iy in range(pr):
        for ix in range(pc):
            r = iy * pc + ix
            if ix + 1 < pc: pairs.append((r, r + 1))
            if iy + 1 < pr: pairs.append((r, r + pc))
    arrows(ax2, c2, pairs, C_BLOCK)
    ax2.text(S_ / 2, -1.9, "grey ring = Dirichlet boundary nodes;  rank = row * cols + col  (reorder = 0)", ha="center", fontsize=8, color=C_GREY)

    # (c) one block with ghost layers, column datatype
    nx, ny = max(b[1] for b in blocks.values()), max(b[3] for b in blocks.values())
    pitch = nx + 2
    ax3.set_xlim(-0.8, nx + 3.6); ax3.set_ylim(-1.3, ny + 4.0); ax3.set_aspect("equal"); ax3.axis("off")
    for j in range(ny + 2):
        for i in range(nx + 2):
            ghost = i in (0, nx + 1) or j in (0, ny + 1)
            corner = i in (0, nx + 1) and j in (0, ny + 1)
            fc = "#ffffff" if corner else ("#f2f3f5" if ghost else PALETTE[1])
            ax3.add_patch(Rectangle((i, j), 1, 1, fc=fc, ec="#b9bdc4", lw=0.7, hatch="////" if corner else None))
    for i in range(1, nx + 1):
        ax3.add_patch(Rectangle((i, 0), 1, 1, fc="#cfe3fb", ec=C_STRIP, lw=1.4))
        ax3.add_patch(Rectangle((i, ny + 1), 1, 1, fc="#cfe3fb", ec=C_STRIP, lw=1.4))
    for j in range(1, ny + 1):
        ax3.add_patch(Rectangle((0, j), 1, 1, fc="#fbd9c5", ec=C_BLOCK, lw=1.4))
        ax3.add_patch(Rectangle((nx + 1, j), 1, 1, fc="#fbd9c5", ec=C_BLOCK, lw=1.4))
    ax3.text((nx + 2) / 2, ny / 2 + 0.5, f"owned nodes  {nx} x {ny}", ha="center", va="center", fontsize=9)
    ax3.text((nx + 2) / 2, -0.7, f"rows (blue): {nx} contiguous doubles, MPI_DOUBLE count = nx", ha="center", fontsize=8.3, color=C_STRIP)
    ax3.text((nx + 2) / 2, ny + 2.1, "ghost rows: from the 'up' / 'down' neighbours", ha="center", fontsize=8.3, color=C_STRIP)
    ax3.text((nx + 2) / 2, -1.25, f"columns (orange): MPI_Type_vector(ny={ny}, 1, pitch={pitch})", ha="center", fontsize=8.3, color=C_BLOCK)
    ax3.text((nx + 2) / 2, ny + 3.3, "(c) One block with its ghost layers\ncorners (hatched) are never exchanged", ha="center", fontsize=10.5)
    # stride arrows on the right column
    ax3.annotate("", xy=(nx + 2.2, 2.5), xytext=(nx + 2.2, 1.5), arrowprops=dict(arrowstyle="<->", color=C_BLOCK))
    ax3.text(nx + 2.3, 2.0, "stride\n= pitch", fontsize=7.5, color=C_BLOCK, va="center")
    fig.savefig(os.path.join(a.out, "decomposition.png"), dpi=170)
    plt.close(fig)

    # ---------------- figure 2: halo volume vs P ----------------
    Nb = a.bigN
    Mb = Nb - 1
    Ps = [4, 6, 8, 9, 12, 16, 25, 36, 64]
    strips_v, blocks_v = [], []
    for p in Ps:
        strips_v.append(2 * (Nb + 1))                      # up + down rows of N+1 doubles
        r_, c_ = dims_create(p)
        nyb = -(-Mb // r_); nxb = -(-Mb // c_)              # largest block (ceil)
        blocks_v.append(2 * nxb + 2 * nyb)                  # 2 rows + 2 columns
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.plot(Ps, strips_v, "-o", color=C_STRIP, label="Strips: 2(N+1)  (independent of P)")
    ax.plot(Ps, blocks_v, "--s", color=C_BLOCK, label="Blocks: 2(n_x + n_y)  (about 4N/sqrt(P))")
    for p, v in zip(Ps, blocks_v):
        r_, c_ = dims_create(p)
        ax.annotate(f"{r_}x{c_}", (p, v), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=7.5, color=C_BLOCK)
    ax.set_xscale("log", base=2); ax.set_yscale("log", base=2)
    ax.set_xlabel("P (processes)"); ax.set_ylabel("doubles sent per step by a rank with all neighbours")
    ax.set_title(f"Halo volume, N = {Nb}: same at P = 4, Blocks send less for P > 4\n(Strips: 2 messages of N+1; Blocks: 4 messages, 2 of them strided columns)", fontsize=9.5)
    ax.grid(alpha=.25); ax.legend(fontsize=8.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "halo_volume.png"), dpi=170); plt.close(fig)
    print("wrote", os.path.join(a.out, "decomposition.png"), "and", os.path.join(a.out, "halo_volume.png"))
    print(f"P={P}: dims = {pr}x{pc}; N={N} -> blocks {sorted(set((b[1], b[3]) for b in blocks.values()))} (nx, ny)")


if __name__ == "__main__":
    main()
