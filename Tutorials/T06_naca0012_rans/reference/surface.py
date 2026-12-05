#!/usr/bin/env python3
"""Pressure and skin-friction distributions from a UCNS3D surface file SURF_xxxx.vtu (2D wall = line cells).

usage: python3 surface.py SURF_a.vtu [SURF_b.vtu ...] [--labels A B ...] [--mach 0.15] [--aoa 10] [--cf-files N] [-o cp.png]

For every file a text table  <file>.cp.txt  (x, y, Cp, Cf, side) is written next to the picture, and the
force coefficients are re-computed from the surface data as a check of FORCE.dat.
  Cp = (p - p_inf) / (0.5 rho_inf U_inf^2),   p_inf = 1/gamma, rho_inf = 1, U_inf = Mach   (pres = -1 set-up)
  ssx, ssy in the file are already the wall shear-stress components divided by 0.5 rho_inf U_inf^2.
"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from ucns3d_post import read_vtu

ap = argparse.ArgumentParser()
ap.add_argument("files", nargs="+"); ap.add_argument("--labels", nargs="*")
ap.add_argument("--mach", type=float, default=0.15); ap.add_argument("--aoa", type=float, default=10.0)
ap.add_argument("--gamma", type=float, default=1.4); ap.add_argument("-o", "--out", default="cp.png")
ap.add_argument("--cf-files", type=int, default=None, help="draw Cf only for the first N files (default: all)")
a = ap.parse_args()
q = 0.5 * a.mach**2; pinf = 1.0 / a.gamma; al = np.radians(a.aoa)
labels = a.labels or [os.path.basename(f) for f in a.files]

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
for k, (fn, lab) in enumerate(zip(a.files, labels)):
    d = read_vtu(fn); P = d["points"][:, :2]; c = d["cell"]
    seg = np.array([P[p] for p in d["polys"]])            # (faces, 2 nodes, xy)
    mid = seg.mean(1); t = seg[:, 1] - seg[:, 0]; S = np.linalg.norm(t, axis=1)
    nrm = np.c_[t[:, 1], -t[:, 0]] / S[:, None]
    # make the normal point from the fluid into the aerofoil (towards the chord line)
    nrm *= np.where(nrm[:, 1] * mid[:, 1] > 0, -1.0, 1.0)[:, None]
    cp = (c["pressure"] - pinf) / q
    upper = mid[:, 1] >= 0
    tx = np.abs(t[:, 0]) / S; ty = np.sign(t[:, 0]) * t[:, 1] / S        # unit tangent pointing downstream
    cf = c["ssx"] * tx + c["ssy"] * ty                                   # skin friction along the surface
    fx = (cp * nrm[:, 0] * S).sum() + (c["ssx"] * S).sum()
    fy = (cp * nrm[:, 1] * S).sum() + (c["ssy"] * S).sum()
    cl = fy * np.cos(al) - fx * np.sin(al); cdr = fx * np.cos(al) + fy * np.sin(al)
    cdf = (c["ssx"] * S).sum() * np.cos(al) + (c["ssy"] * S).sum() * np.sin(al)
    print(f"{lab}: {len(S)} wall faces, CL = {cl:.4f}, CD = {cdr:.5f} (pressure {cdr-cdf:.5f} + friction {cdf:.5f})")
    o = np.argsort(mid[:, 0])
    np.savetxt(os.path.splitext(fn)[0] + ".cp.txt", np.c_[mid[o], cp[o], cf[o], upper[o]],
               fmt="%.6e %.6e %.6e %.6e %d", header="x y Cp Cf upper(1)/lower(0)")
    for side, ls in ((upper, "-"), (~upper, "--")):
        s = np.argsort(mid[side, 0])
        ax[0].plot(mid[side, 0][s], cp[side][s], ls, color=f"C{k}", lw=1.2, label=lab if ls == "-" else None)
        if a.cf_files is None or k < a.cf_files:
            ax[1].plot(mid[side, 0][s], cf[side][s], ls, color=f"C{k}", lw=1.2, label=lab if ls == "-" else None)
ax[0].invert_yaxis(); ax[0].set_xlabel("x / c"); ax[0].set_ylabel("Cp"); ax[0].grid(lw=0.3); ax[0].legend(fontsize=8)
ax[0].set_title("pressure coefficient (solid: upper, dashed: lower)", fontsize=9)
ax[1].set_xlabel("x / c"); ax[1].set_ylabel("Cf"); ax[1].grid(lw=0.3); ax[1].set_ylim(-0.002, 0.03)
ax[1].set_title("skin-friction coefficient", fontsize=9); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(a.out, dpi=160); fig.savefig(os.path.splitext(a.out)[0] + ".pdf")
print("wrote", a.out, "and the .pdf next to it")
