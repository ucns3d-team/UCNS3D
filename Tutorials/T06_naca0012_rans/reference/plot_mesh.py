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
Q = X[C]
col = {4: "tab:blue", 6: "tab:orange"}; nam = {4: "wall (code 4)", 6: "far field (code 6)"}


def save(fig, name):
    """vector PDF + PNG; the PNG is reduced to 64 colours to keep it small"""
    fig.savefig(os.path.join(out, name + ".pdf"))
    fig.savefig(os.path.join(out, name + ".png"), dpi=160)
    from PIL import Image
    Image.open(os.path.join(out, name + ".png")).convert("RGB").quantize(64).save(os.path.join(out, name + ".png"), optimize=True)


def panel(ax, xl, yl, lw, title, equal=True, legend=False):
    # draw only the cells that touch the window
    m = (Q[:, :, 0].max(1) > xl[0]) & (Q[:, :, 0].min(1) < xl[1]) & (Q[:, :, 1].max(1) > yl[0]) & (Q[:, :, 1].min(1) < yl[1])
    ax.add_collection(PolyCollection(Q[m], facecolors="none", edgecolors="0.25", linewidths=lw))
    for code in np.unique(B[:, 5]):
        seg = X[B[B[:, 5] == code][:, 1:3] - 1]
        ax.add_collection(LineCollection(seg, colors=col[code], linewidths=1.4, label=nam[code]))
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_xlabel("x / c"); ax.set_ylabel("y / c")
    if equal: ax.set_aspect("equal")
    if legend: ax.legend(loc="upper right", fontsize=7)
    ax.set_title(title, fontsize=9)


fig, ax = plt.subplots(1, 2, figsize=(10, 4.8))
panel(ax[0], (-102, 103), (-102, 102), 0.15, f"whole domain, {len(C)} cells", legend=True)
panel(ax[1], (-0.6, 1.9), (-1.1, 1.1), 0.2, "aerofoil")
fig.tight_layout(); save(fig, "mesh"); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(9.5, 4.2))
panel(ax[0], (-0.012, 0.04), (-0.024, 0.024), 0.25, "leading edge")
panel(ax[1], (0.96, 1.04), (-0.03, 0.03), 0.25, "trailing edge")
fig.tight_layout(); save(fig, "mesh_wall"); plt.close(fig)
print("wrote mesh.png/.pdf and mesh_wall.png/.pdf in", out)
