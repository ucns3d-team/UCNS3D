#!/usr/bin/env python3
"""mesh picture for Tutorial 11: side view (x-y) and cross-section (y-z) of the hexahedral grid.
   python3 plot_mesh.py ../mesh/grid_32 -o ../figures/mesh      (writes mesh.png and mesh.pdf)"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_native

ap = argparse.ArgumentParser(); ap.add_argument("grid"); ap.add_argument("-o", "--out", default="mesh")
A = ap.parse_args()
X, C, B = read_native(A.grid)
x, y, z = (np.unique(np.round(X[:, k], 9)) for k in range(3))        # tensor-product grid: the node lines
fig, axs = plt.subplots(1, 2, figsize=(11, 2.9), gridspec_kw=dict(width_ratios=[4.6, 1]))
ax = axs[0]
ax.vlines(x, 0, 0.1, colors="0.45", lw=0.3); ax.hlines(y, x[0], x[-1], colors="0.45", lw=0.3)
ax.plot([x[0], x[0]], [0, 0.1], color="tab:blue", lw=2.5, label="inflow, code 1 (post-shock air)")
ax.plot([x[-1], x[-1]], [0, 0.1], color="tab:red", lw=2.5, label="outflow, code 2")
ax.plot([x[0], x[-1]], [0, 0], "k", lw=2.5, label="walls, code 4 (y and z sides)"); ax.plot([x[0], x[-1]], [0.1, 0.1], "k", lw=2.5)
th = np.linspace(0, 2 * np.pi, 200)
ax.plot(-0.05 + 0.025 * np.cos(th), 0.05 + 0.025 * np.sin(th), "m-", lw=1.5, label="helium bubble, R = 0.025")
ax.plot([-0.1, -0.1], [0, 0.1], "g--", lw=1.5, label="shock at t = 0 (moves in +x)")
ax.set_aspect("equal"); ax.set_xlim(-0.255, 0.255); ax.set_ylim(-0.004, 0.104); ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
ax.legend(fontsize=6.5, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.02))
ax = axs[1]
ax.vlines(z, 0, 0.1, colors="0.45", lw=0.3); ax.hlines(y, 0, 0.1, colors="0.45", lw=0.3)
ax.plot([0, 0.1, 0.1, 0, 0], [0, 0, 0.1, 0.1, 0], "k", lw=2.5)
ax.plot(0.05 + 0.025 * np.cos(th), 0.05 + 0.025 * np.sin(th), "m-", lw=1.5)
ax.set_aspect("equal"); ax.set_xlabel("z [m]"); ax.set_ylabel("y [m]"); ax.set_title(f"cross-section\n{len(C)} hexahedra in total", fontsize=8)
fig.tight_layout()
fig.savefig(A.out + ".png", dpi=160, bbox_inches="tight"); fig.savefig(A.out + ".pdf", bbox_inches="tight"); print("wrote", A.out + ".png/.pdf")
