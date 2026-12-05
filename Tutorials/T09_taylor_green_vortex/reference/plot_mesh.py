#!/usr/bin/env python3
"""picture of the periodic box mesh: python3 plot_mesh.py grid_dir out_base  (writes out_base.png and out_base.pdf)"""
import sys, os
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_native
X, cells, bnd = read_native(sys.argv[1]); base = os.path.splitext(sys.argv[2])[0]
q = X[bnd[:, 1:5] - 1]                                   # boundary faces (K, 4, 3)
c = q.mean(axis=1); L = X.max()
fig = plt.figure(figsize=(5.6, 5.2)); ax = fig.add_subplot(projection="3d")
for sel, col in ((np.isclose(c[:, 0], L), "#9ecae1"), (np.isclose(c[:, 1], 0), "#c7e9c0"), (np.isclose(c[:, 2], L), "#fdd0a2")):
    pc = Poly3DCollection(q[sel], facecolors=col, edgecolors="k", linewidths=0.25); pc.set_rasterized(True); ax.add_collection3d(pc)
ax.set_xlim(0, L); ax.set_ylim(0, L); ax.set_zlim(0, L); ax.set_box_aspect((1, 1, 1)); ax.view_init(22, -50)
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
t = [0, np.pi, 2 * np.pi]; lab = ["0", "π", "2π"]
ax.set_xticks(t, lab); ax.set_yticks(t, lab); ax.set_zticks(t, lab)
ax.set_title(f"{len(cells)} hexahedra, all six faces periodic (code 5)", fontsize=10)
fig.savefig(base + ".png", dpi=160, bbox_inches="tight"); fig.savefig(base + ".pdf", dpi=200, bbox_inches="tight"); print("wrote", base)
