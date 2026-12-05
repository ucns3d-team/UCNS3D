#!/usr/bin/env python3
"""Vorticity picture of the wake from a UCNS3D .vtu file.   usage: python3 plot_wake.py OUT_xxxx.vtu [wake.png] [dpi, default 300]

The output file holds cell averages of density, u, v and pressure.  The vorticity dv/dx - du/dy is computed
here from the velocity interpolated to the mesh nodes (in ParaView use the "Gradient" filter instead)."""
import sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from ucns3d_post import read_vtu, to_points, triangles

fn = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else "wake.png"
dpi = int(sys.argv[3]) if len(sys.argv) > 3 else 300
U, D = 0.2, 1.0
d = read_vtu(fn); P = d["points"]
tri, owner = triangles(d)
T = mtri.Triangulation(P[:, 0], P[:, 1], tri)
xc, yc = P[tri, 0].mean(1), P[tri, 1].mean(1)
dudx, dudy = mtri.LinearTriInterpolator(T, to_points(d, d["cell"]["u"])).gradient(xc, yc)
dvdx, dvdy = mtri.LinearTriInterpolator(T, to_points(d, d["cell"]["v"])).gradient(xc, yc)
w = (np.asarray(dvdx) - np.asarray(dudy)) * D / U
fig, ax = plt.subplots(2, 1, figsize=(9, 5.6), sharex=True)
m = ax[0].tripcolor(T, facecolors=w, cmap="RdBu_r", vmin=-2, vmax=2, rasterized=True)
fig.colorbar(m, ax=ax[0], label="vorticity  ω D / U", shrink=0.9, pad=0.02)
sp = np.hypot(d["cell"]["u"], d["cell"]["v"])[owner] / U
m = ax[1].tripcolor(T, facecolors=sp, cmap="viridis", vmin=0, vmax=1.4, rasterized=True)
fig.colorbar(m, ax=ax[1], label="velocity magnitude / U", shrink=0.9, pad=0.02)
for a in ax:
    a.add_patch(plt.Circle((0, 0), 0.5, color="0.6", zorder=5))
    a.set_xlim(-2, 22); a.set_ylim(-3.2, 3.2); a.set_aspect("equal"); a.set_ylabel("y / D")
ax[1].set_xlabel("x / D"); ax[0].set_title(f"t U / D = {d['time']*U/D:.1f}", fontsize=9)
fig.tight_layout(); fig.savefig(out, dpi=dpi, pil_kwargs={"optimize": True}); print("wrote", out)
