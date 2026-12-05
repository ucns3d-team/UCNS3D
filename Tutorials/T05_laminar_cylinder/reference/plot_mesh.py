#!/usr/bin/env python3
"""Mesh pictures (PNG + vector PDF) from the native grid.   usage: python3 plot_mesh.py [grid_dir] [out_dir]"""
import sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from ucns3d_post import read_native

grid = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "mesh", "grid")
out = sys.argv[2] if len(sys.argv) > 2 else "."
X, C, B = read_native(grid)
cen = X[C].mean(1)
col = {4: "k", 6: "tab:orange"}; nam = {4: "wall (code 4)", 6: "far field (code 6)"}


def save(fig, name):
    """vector PDF + PNG; the PNG is reduced to 64 colours to keep it small"""
    fig.savefig(os.path.join(out, name + ".pdf"))
    fig.savefig(os.path.join(out, name + ".png"), dpi=160)
    from PIL import Image
    Image.open(os.path.join(out, name + ".png")).convert("RGB").quantize(64).save(os.path.join(out, name + ".png"), optimize=True)


def panel(ax, xl, yl, lw, title):
    m = (cen[:, 0] > xl[0] - 6) & (cen[:, 0] < xl[1] + 6) & (cen[:, 1] > yl[0] - 6) & (cen[:, 1] < yl[1] + 6)
    ax.add_collection(PolyCollection(X[C[m]], facecolors="none", edgecolors="0.25", linewidths=lw))
    for code in np.unique(B[:, 5]):
        seg = X[B[B[:, 5] == code][:, 1:3] - 1]
        ax.add_collection(LineCollection(seg, colors=col[code], linewidths=1.6, label=nam[code]))
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_xlabel("x / D"); ax.set_ylabel("y / D")
    ax.set_title(title, fontsize=9)


fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), gridspec_kw=dict(width_ratios=[1, 1.9]))
panel(ax[0], (-41, 41), (-41, 41), 0.2, f"whole domain, {len(C)} cells")
ax[0].legend(loc="upper right", fontsize=7)
panel(ax[1], (-3, 12), (-3.6, 3.6), 0.25, "cylinder and near wake")
fig.tight_layout()
save(fig, "mesh")
plt.close(fig)

fig, ax = plt.subplots(figsize=(5.2, 4.6))
panel(ax, (-0.9, 0.9), (-0.8, 0.8), 0.35, "structured ring next to the wall")
fig.tight_layout()
save(fig, "mesh_wall")
print("wrote mesh.png/.pdf and mesh_wall.png/.pdf in", out)
