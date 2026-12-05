#!/usr/bin/env python3
"""
Tutorial 8: pictures of the mesh (whole domain, interaction region, corner close-up).
    python3 plot_mesh.py GRID_DIR OUT_DIR [--L 2.4]
Each picture is written as PNG (README) and PDF (the mesh lines are rasterised inside the PDF).
"""
import argparse, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_native

ap = argparse.ArgumentParser(); ap.add_argument("grid"); ap.add_argument("out"); ap.add_argument("--L", type=float, default=2.4)
a = ap.parse_args()
X, C, B = read_native(a.grid); L = a.L
col = {1: "tab:blue", 2: "tab:red", 3: "tab:green", 4: "k"}
nam = {1: "inflow (1)", 2: "outflow (2)", 3: "symmetry / slip (3)", 4: "no-slip wall (4)"}


def draw(ax, xl, yl, lw, aspect="equal", legend=True):
    pc = PolyCollection(X[C], facecolors="none", edgecolors="0.3", linewidths=lw); pc.set_rasterized(True); ax.add_collection(pc)
    for code in np.unique(B[:, 5]):
        ax.add_collection(LineCollection(X[B[B[:, 5] == code][:, 1:3] - 1], colors=col[code], linewidths=2.0, label=nam[code]))
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect(aspect); ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    if legend: ax.legend(fontsize=7, loc="upper left", framealpha=0.95)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(a.out, f"{name}.{ext}"), dpi=165, bbox_inches="tight")
    plt.close(fig); print("wrote", name)


fig, ax = plt.subplots(figsize=(9, 2.6))
draw(ax, (X[:, 0].min() - 0.02, X[:, 0].max() + 0.02), (-0.01, X[:, 1].max() + 0.01), 0.12, aspect=3.0)
ax.set_title(f"whole domain, {len(C)} quadrilaterals (y axis stretched 3×)", fontsize=9); save(fig, "mesh_domain")

fig, ax = plt.subplots(figsize=(8, 4.6))
draw(ax, (L - 0.12, X[:, 0].max() + 0.004), (-0.004, 0.16), 0.15)
ax.set_title("interaction region", fontsize=9); save(fig, "mesh_interaction")

fig, ax = plt.subplots(figsize=(6.5, 4.2))
draw(ax, (L - 0.004, L + 0.006), (-0.0002, 0.005), 0.25, legend=False)
ax.set_title("corner close-up (wall-normal clustering)", fontsize=9); save(fig, "mesh_corner")
