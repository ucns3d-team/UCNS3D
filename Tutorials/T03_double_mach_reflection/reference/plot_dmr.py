#!/usr/bin/env python3
"""
Pictures for Tutorial 3 (double Mach reflection) from UCNS3D .vtu files.

  python3 plot_dmr.py contours OUT_xxx.vtu -o density.png [--title "..."]      30 density lines, 0 <= x <= 3
  python3 plot_dmr.py zoom     OUT_xxx.vtu -o zoom.png    [--title "..."]      Mach stem and wall jet
  python3 plot_dmr.py compare  A.vtu "label A" B.vtu "label B" -o compare.png  two runs, zoom, one above the other
  python3 plot_dmr.py wall     A.vtu "label A" [B.vtu "label B" ...] -o wall.png --dat wall_density.dat
                                                                               density in the first cell row on the wall

The mesh of this tutorial is a uniform quadrilateral grid, so the cell values are sorted into a
2D array (by cell centre) and plotted with matplotlib.  Needs numpy, matplotlib, vtk.
"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_vtu

LEVELS = np.linspace(1.5, 22.0, 30)          # 30 density contours, close to the range used in the literature


def structured(fn, var="density"):
    """returns x (nx), y (ny), v (ny, nx) for a tensor-product quadrilateral mesh"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    cc = vtk.vtkCellCenters(); cc.SetInputData(g); cc.Update()
    c = v2n(cc.GetOutput().GetPoints().GetData())
    v = v2n(g.GetCellData().GetArray(var))
    x = np.unique(np.round(c[:, 0], 9)); y = np.unique(np.round(c[:, 1], 9))
    assert len(x) * len(y) == len(v), "not a tensor-product mesh"
    i = np.searchsorted(x, np.round(c[:, 0], 9)); j = np.searchsorted(y, np.round(c[:, 1], 9))
    a = np.empty((len(y), len(x))); a[j, i] = v
    fd = g.GetFieldData()
    t = float(v2n(fd.GetArray("TimeValue"))[0]) if fd.GetArray("TimeValue") else None
    return x, y, a, t


def draw(ax, x, y, a, xlim, ylim, flood=True):
    if flood:
        ax.pcolormesh(x, y, a, cmap="turbo", vmin=LEVELS[0], vmax=LEVELS[-1], shading="nearest", rasterized=True)
        ax.contour(x, y, a, levels=LEVELS, colors="k", linewidths=0.3)
    else:
        ax.contour(x, y, a, levels=LEVELS, colors="k", linewidths=0.45)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_aspect("equal"); ax.set_xlabel("x"); ax.set_ylabel("y")


ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=["contours", "zoom", "compare", "wall"])
ap.add_argument("args", nargs="+"); ap.add_argument("-o", "--out", default="dmr.png")
ap.add_argument("--title"); ap.add_argument("--dat"); ap.add_argument("--dpi", type=int, default=None,
                help="resolution of the PNG (default: 350 contours and compare, 400 zoom, 160 for the wall line plot)")
A = ap.parse_args()
if A.dpi is None: A.dpi = {"contours": 350, "zoom": 400, "compare": 350, "wall": 160}[A.mode]

if A.mode == "contours":
    x, y, a, t = structured(A.args[0])
    fig, ax = plt.subplots(figsize=(9, 3.4)); draw(ax, x, y, a, (0, 3), (0, 1), flood=False)
    ax.set_title(A.title or f"density, 30 contours from {LEVELS[0]} to {LEVELS[-1]}, t = {t:.3f}", fontsize=10)
    print(f"{A.args[0]}: t = {t}, density min {a.min():.4f} max {a.max():.4f}")
elif A.mode == "zoom":
    x, y, a, t = structured(A.args[0])
    fig, ax = plt.subplots(figsize=(8, 4.2)); draw(ax, x, y, a, (2.0, 2.9), (0, 0.5))
    ax.set_title(A.title or f"density near the Mach stem, t = {t:.3f}", fontsize=10)
elif A.mode == "compare":
    n = len(A.args) // 2
    fig, axs = plt.subplots(n, 1, figsize=(6.2, 3.3 * n))
    for k, ax in enumerate(np.atleast_1d(axs)):
        x, y, a, t = structured(A.args[2 * k]); draw(ax, x, y, a, (2.0, 2.9), (0, 0.5))
        ax.set_title(A.args[2 * k + 1], fontsize=10)
        print(f"{A.args[2*k+1]}: density min {a.min():.4f} max {a.max():.4f}")
    fig.tight_layout()
else:
    n = len(A.args) // 2
    fig, ax = plt.subplots(figsize=(7.5, 3.6)); cols = []
    for k in range(n):
        x, y, a, t = structured(A.args[2 * k]); ax.plot(x, a[0], lw=0.9, label=A.args[2 * k + 1])
        cols.append(np.interp(np.linspace(0, 4, 801), x, a[0]))
    ax.set_xlim(0, 3.2); ax.set_xlabel("x"); ax.set_ylabel("density in the first cell row above the wall")
    ax.grid(lw=0.3); ax.legend(fontsize=8)
    if A.dat:
        np.savetxt(A.dat, np.c_[np.linspace(0, 4, 801), np.array(cols).T], fmt="%.6f",
                   header="x  " + "  ".join('"%s"' % A.args[2 * k + 1] for k in range(n)))
fig.savefig(A.out, dpi=A.dpi, bbox_inches="tight", **({"pil_kwargs": {"optimize": True}} if A.out.lower().endswith(".png") else {}))
print("wrote", A.out)
if A.mode == "wall":                      # line plot: also a vector PDF with the same base name
    fig.savefig(os.path.splitext(A.out)[0] + ".pdf", bbox_inches="tight")
