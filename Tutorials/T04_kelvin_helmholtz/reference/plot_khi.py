#!/usr/bin/env python3
"""Tutorial 4: density pictures and simple diagnostics of Kelvin-Helmholtz runs.

  side-by-side density pictures of several solution files
      python3 plot_khi.py panels -o out.png  "label 1" file1.vtu  "label 2" file2.vtu ...
  one line of numbers per file (time, min/max density, total mass, vertical kinetic energy)
      python3 plot_khi.py stats file1.vtu file2.vtu ...

Needs ../../tools/ucns3d_post.py (numpy, matplotlib, vtk).
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_vtu


def pick(d, names):
    for n in names:
        if n in d["cell"]: return d["cell"][n]
    sys.exit(f"none of {names} in file; available: {list(d['cell'])}")


def areas(d):
    P = d["points"]; a = np.zeros(len(d["polys"]))
    for i, p in enumerate(d["polys"]):
        x, y = P[p, 0], P[p, 1]
        a[i] = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    return a


def stats(files):
    print("# file  time  rho_min  rho_max  mass  Ey = integral of rho v^2 / 2")
    for f in files:
        d = read_vtu(f); r = pick(d, ["density", "Density", "rho"]); v = pick(d, ["V", "v"]); a = areas(d)
        print(f"{f}  {d['time']:.4f}  {r.min():.5f}  {r.max():.5f}  {np.sum(r * a):.8f}  {np.sum(0.5 * r * v * v * a):.6e}")


def panels(out, pairs, ncol=None, vmin=0.9, vmax=2.1, var=("density", "Density", "rho"), cmap="RdYlBu_r", label="density"):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    n = len(pairs); ncol = ncol or min(n, 3); nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.3 * ncol + 0.6, 3.45 * nrow), squeeze=False)
    for ax in axs.flat: ax.axis("off")
    for ax, (lab, f) in zip(axs.flat, pairs):
        d = read_vtu(f); v = pick(d, list(var))
        pc = PolyCollection([d["points"][p, :2] for p in d["polys"]], array=v, cmap=cmap, edgecolors="face", linewidths=0.25, antialiaseds=False)
        pc.set_clim(vmin, vmax); pc.set_rasterized(True); ax.add_collection(pc)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.axis("on"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(lab.replace("%t", f"{d['time']:.2f}"), fontsize=9)
    fig.subplots_adjust(wspace=0.04, hspace=0.12, right=0.9)
    cax = fig.add_axes([0.915, 0.2, 0.014, 0.6]); fig.colorbar(pc, cax=cax, label=label)
    fig.savefig(out, dpi=300, bbox_inches="tight", pil_kwargs={"optimize": True}); print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    if sys.argv[1] == "stats": stats(sys.argv[2:])
    elif sys.argv[1] == "panels":
        a = sys.argv[2:]; out = "khi.png"; ncol = None; kw = {}
        while a and a[0].startswith("-"):
            if a[0] == "-o": out = a[1]
            elif a[0] == "--ncol": ncol = int(a[1])
            elif a[0] == "--var": kw = dict(var=(a[1],), label=a[1], vmin=float(a[2]), vmax=float(a[3]), cmap="gray_r"); a = a[2:]
            a = a[2:]
        panels(out, list(zip(a[0::2], a[1::2])), ncol, **kw)
    else: sys.exit(__doc__)
