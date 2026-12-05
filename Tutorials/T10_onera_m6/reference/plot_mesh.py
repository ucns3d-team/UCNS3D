#!/usr/bin/env python3
"""
plot_mesh.py -- pictures of the ONERA M6 mesh from the native grid files (boundary faces only):
the wing surface in plan view and the symmetry plane (whole domain, wing, nose and trailing edge).

    python3 plot_mesh.py GRID_DIRECTORY [output_directory]

Each figure is written as .png and .pdf (the mesh lines are rasterised inside the pdf).
"""
import sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_native

gd = sys.argv[1] if len(sys.argv) > 1 else "../case"
out = sys.argv[2] if len(sys.argv) > 2 else "."
X, C, B = read_native(gd)


def add(axis, polys, fc="none", ec="k", lw=0.25):
    pc = PolyCollection(polys, facecolors=fc, edgecolors=ec, linewidths=lw)
    pc.set_rasterized(True); axis.add_collection(pc)


def save(fig, name):
    png = os.path.join(out, name + ".png")
    fig.savefig(png, dpi=150, bbox_inches="tight")
    fig.savefig(os.path.join(out, name + ".pdf"), dpi=220, bbox_inches="tight")
    plt.close(fig)
    try:                                   # fewer colours -> much smaller png
        from PIL import Image
        Image.open(png).convert("RGB").quantize(colors=32).save(png, optimize=True)
    except ImportError:
        pass
    print("wrote", name + ".png/.pdf")


# ---- wing surface, plan view (upper side: faces whose normal points up)
b = B[B[:, 5] == 4][:, 1:5] - 1
P = X[b]; nrm = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
cen = P.mean(1); up = cen[:, 2] > 0
polyU = [X[f[:3] if f[2] == f[3] else f][:, [1, 0]] for f in b[up]]
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw=dict(width_ratios=[1.75, 1]), constrained_layout=True)
add(axs[0], polyU, fc="#dfe8f2", lw=0.2)
axs[0].set_xlim(-0.02, 1.22); axs[0].set_ylim(1.17, -0.03); axs[0].set_aspect("equal")
axs[0].set_xlabel("y [m]  (span)"); axs[0].set_ylabel("x [m]  (flow from top to bottom)")
axs[0].set_title(f"wing surface, upper side: {up.sum()} of {len(b)} wall faces")
add(axs[1], polyU, fc="#dfe8f2", lw=0.3)
axs[1].set_xlim(1.02, 1.21); axs[1].set_ylim(0.76, 0.57); axs[1].set_aspect("equal")
axs[1].set_xlabel("y [m]"); axs[1].set_title("leading edge at the tip")
save(fig, "mesh_surface")

# ---- symmetry plane
s = B[B[:, 5] == 3][:, 1:5] - 1
polyS = [X[f[:3] if f[2] == f[3] else f][:, [0, 2]] for f in s]
isq = np.array([f[2] != f[3] for f in s])
col = np.where(isq, "#f6dcc0", "#ffffff")
views = [("whole domain", (-10.2, 11.4), (-10.2, 10.2), 0.25),
         ("wing root section", (-0.15, 0.95), (-0.33, 0.33), 0.25),
         ("nose", (-0.02, 0.07), (-0.045, 0.045), 0.3),
         ("blunt trailing edge", (0.790, 0.822), (-0.016, 0.016), 0.3)]
fig, axs = plt.subplots(2, 2, figsize=(10, 8.4), constrained_layout=True)
for a, (ttl, xl, zl, lw) in zip(axs.ravel(), views):
    keep = [i for i, p in enumerate(polyS) if p[:, 0].max() > xl[0] and p[:, 0].min() < xl[1] and p[:, 1].max() > zl[0] and p[:, 1].min() < zl[1]]
    add(a, [polyS[i] for i in keep], fc=col[keep], lw=lw)
    a.set_xlim(*xl); a.set_ylim(*zl); a.set_aspect("equal"); a.set_title(ttl); a.set_xlabel("x [m]"); a.set_ylabel("z [m]")
save(fig, "mesh_symmetry")
