#!/usr/bin/env python3
"""mesh picture for Tutorial 3: boundaries of the whole domain and a zoom on the start of the wall.
   python3 plot_mesh.py ../mesh/grid_120 -o ../figures/mesh      (writes mesh.png and mesh.pdf)"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_native

ap = argparse.ArgumentParser(); ap.add_argument("grid"); ap.add_argument("-o", "--out", default="mesh")
A = ap.parse_args()
X, C, B = read_native(A.grid)
col = {1: "tab:blue", 2: "tab:red", 3: "tab:green", 4: "k"}
nam = {1: "inflow, code 1 (post-shock state)", 2: "outflow, code 2", 3: "top, code 3 (moving shock imposed)", 4: "wall, code 4"}
fig, axs = plt.subplots(2, 1, figsize=(8.5, 6.2), gridspec_kw=dict(height_ratios=[1, 1.25]))
for ax, (xl, yl, lw) in zip(axs, [((-0.05, 4.05), (-0.05, 1.05), 0.0), ((-0.02, 0.5), (-0.02, 0.25), 0.3)]):
    if lw:
        keep = (X[C][:, :, 0].min(1) < xl[1]) & (X[C][:, :, 1].min(1) < yl[1])
        pc = PolyCollection(X[C[keep]], facecolors="none", edgecolors="0.35", linewidths=lw); pc.set_rasterized(len(C) > 150000)
        ax.add_collection(pc)
    for code in np.unique(B[:, 5]):
        ax.add_collection(LineCollection(X[B[B[:, 5] == code][:, 1:3] - 1], colors=col[code], linewidths=2.2, label=nam[code]))
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_xlabel("x"); ax.set_ylabel("y")
x0 = 1 / 6
axs[0].plot([x0, x0 + 1 / np.sqrt(3)], [0, 1], "m--", lw=1.2, label="initial shock (60° to the wall)")
axs[0].annotate("x = 1/6", (x0, 0), (x0 + 0.05, 0.12), fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.6))
axs[0].text(0.03, 0.72, "ρ = 8, p = 116.5\n|u| = 8.25", fontsize=8); axs[0].text(2.2, 0.5, "ρ = 1.4, p = 1, u = 0", fontsize=8)
axs[0].legend(fontsize=7, loc="lower right", ncol=2, framealpha=0.95)
axs[0].set_title(f"domain and boundary codes ({len(C)} quadrilaterals)", fontsize=10)
axs[1].plot([x0, x0 + 0.25 / np.sqrt(3)], [0, 0.25], "m--", lw=1.2)
axs[1].set_title("zoom on the start of the reflecting wall at x = 1/6", fontsize=10)
fig.tight_layout()
fig.savefig(A.out + ".png", dpi=160, bbox_inches="tight"); fig.savefig(A.out + ".pdf", bbox_inches="tight"); print("wrote", A.out + ".png/.pdf")
