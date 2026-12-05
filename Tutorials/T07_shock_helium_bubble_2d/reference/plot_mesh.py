#!/usr/bin/env python3
"""mesh picture for Tutorial 7: whole channel with boundary codes and initial condition, and a zoom.
   python3 plot_mesh.py ../mesh/grid_64 -o ../figures/mesh      (writes mesh.png and mesh.pdf)"""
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
col = {1: "tab:blue", 2: "tab:red", 4: "k"}
nam = {1: "inflow, code 1 (post-shock air)", 2: "outflow, code 2", 4: "wall, code 4"}
fig, axs = plt.subplots(2, 1, figsize=(9, 5.6), gridspec_kw=dict(height_ratios=[1, 1.9]))
th = np.linspace(0, 2 * np.pi, 200)
for ax, (xl, yl, lw) in zip(axs, [((-0.255, 0.255), (-0.004, 0.104), 0.12), ((-0.205, -0.015), (-0.003, 0.103), 0.3)]):
    keep = (X[C][:, :, 0].max(1) > xl[0]) & (X[C][:, :, 0].min(1) < xl[1])
    pc = PolyCollection(X[C[keep]], facecolors="none", edgecolors="0.4", linewidths=lw); pc.set_rasterized(len(C) > 40000)
    ax.add_collection(pc)
    for code in np.unique(B[:, 5]):
        ax.add_collection(LineCollection(X[B[B[:, 5] == code][:, 1:3] - 1], colors=col[code], linewidths=2.2, label=nam[code]))
    ax.plot(-0.05 + 0.025 * np.cos(th), 0.05 + 0.025 * np.sin(th), "m-", lw=1.4, label="helium bubble, R = 0.025")
    ax.plot([-0.1, -0.1], [0, 0.1], "g--", lw=1.4, label="shock at t = 0 (moves in +x)")
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
axs[0].legend(fontsize=6.5, loc="upper right", ncol=3, framealpha=0.95, bbox_to_anchor=(1.0, 1.75))
axs[0].set_title(f"{len(C)} quadrilaterals", fontsize=10, loc="left")
axs[1].set_title("zoom: shock, bubble and the start of the stretched zone", fontsize=10)
fig.tight_layout()
fig.savefig(A.out + ".png", dpi=160, bbox_inches="tight"); fig.savefig(A.out + ".pdf", bbox_inches="tight"); print("wrote", A.out + ".png/.pdf")
