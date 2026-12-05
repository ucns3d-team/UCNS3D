#!/usr/bin/env python3
"""
Pictures and numbers for Tutorial 7 (2D shock / helium bubble) from UCNS3D .vtu files.

  python3 plot_bubble2d.py list     RUN_DIR                       time stored in every OUT_*.vtu
  python3 plot_bubble2d.py panels   RUN_DIR -o evolution.png [--times 0 100e-6 ...] [--xlim -0.13 0.17]
        for every requested time the nearest snapshot: helium volume fraction (top half shown mirrored
        is NOT used: full channel), density and numerical schlieren
  python3 plot_bubble2d.py single   OUT_x.vtu -o final.png        large schlieren + volume fraction picture
  python3 plot_bubble2d.py history  RUN_DIR -o history.png --dat history.dat
        shock position, bubble upstream / downstream edge (volume fraction 0.5 on the axis y = 0.05),
        helium "mass" integral and inflow-boundary pressure against time

The mesh of this tutorial is a tensor-product quadrilateral grid, so the cell values are sorted into
2D arrays by cell centre.  Needs numpy, matplotlib, vtk.
"""
import sys, os, glob, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load(fn, names=("density", "pressure", "volume_fraction", "u")):
    """x (nx), y (ny), dict of (ny, nx) arrays, time"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    cc = vtk.vtkCellCenters(); cc.SetInputData(g); cc.Update()
    c = np.round(v2n(cc.GetOutput().GetPoints().GetData()).astype(float), 9)
    x = np.unique(c[:, 0]); y = np.unique(c[:, 1])
    i = np.searchsorted(x, c[:, 0]); j = np.searchsorted(y, c[:, 1])
    out = {}
    for n in names:
        a = np.empty((len(y), len(x))); a[j, i] = v2n(g.GetCellData().GetArray(n)); out[n] = a
    t = float(v2n(g.GetFieldData().GetArray("TimeValue"))[0])
    return x, y, out, t


def time_of(fn):
    """read only the time stamp (fast: looks for the TimeValue field in the header)"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update()
    return float(v2n(r.GetOutput().GetFieldData().GetArray("TimeValue"))[0])


def snapshots(d):
    f = sorted(glob.glob(os.path.join(d, "OUT_*.vtu")), key=lambda s: int(s.split("_")[-1].split(".")[0]))
    return f


def schlieren(x, y, rho, k=40.0):
    gy, gx = np.gradient(rho, y, x)
    g = np.hypot(gx, gy)
    return np.exp(-k * g / g.max())


ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=["list", "panels", "single", "history"])
ap.add_argument("src"); ap.add_argument("-o", "--out", default="bubble.png")
ap.add_argument("--times", type=float, nargs="+"); ap.add_argument("--xlim", type=float, nargs=2, default=[-0.13, 0.17])
ap.add_argument("--dat")
ap.add_argument("--dpi", type=int, default=None, help="resolution of the field pictures (default: 220 panels, 450 single)")
A = ap.parse_args()

if A.mode == "list":
    for f in snapshots(A.src): print(f"{os.path.basename(f):16s} t = {time_of(f)*1e6:8.2f} microseconds")
    sys.exit()

if A.mode == "single":
    x, y, v, t = load(A.src)
    fig, axs = plt.subplots(2, 1, figsize=(9, 5.2), sharex=True)
    axs[0].pcolormesh(x, y, schlieren(x, y, v["density"]), cmap="gray", vmin=0, vmax=1, shading="nearest", rasterized=True)
    axs[0].set_title(f"numerical schlieren exp(-40 |grad rho| / max|grad rho|), t = {t*1e6:.0f} microseconds", fontsize=9)
    m = axs[1].pcolormesh(x, y, v["volume_fraction"], cmap="turbo", vmin=0, vmax=0.95, shading="nearest", rasterized=True)
    axs[1].set_title("helium volume fraction", fontsize=9); axs[1].set_xlabel("x [m]")
    for ax in axs: ax.set_aspect("equal"); ax.set_xlim(*A.xlim); ax.set_ylabel("y [m]")
    fig.colorbar(m, ax=axs, shrink=0.5, pad=0.02)
    fig.savefig(A.out, dpi=A.dpi or 450, bbox_inches="tight", pil_kwargs={"optimize": True}); print("wrote", A.out); sys.exit()

files = snapshots(A.src); T = np.array([time_of(f) for f in files])

if A.mode == "panels":
    pick = [int(np.argmin(abs(T - t))) for t in A.times]
    n = len(pick)
    fig, axs = plt.subplots(n, 3, figsize=(13.5, 1.62 * n + 0.6), sharex=True, sharey=True)
    for r, k in enumerate(pick):
        x, y, v, t = load(files[k])
        m0 = axs[r, 0].pcolormesh(x, y, v["volume_fraction"], cmap="turbo", vmin=0, vmax=0.95, shading="nearest", rasterized=True)
        m1 = axs[r, 1].pcolormesh(x, y, v["density"], cmap="viridis", vmin=0.2, vmax=1.9, shading="nearest", rasterized=True)
        axs[r, 2].pcolormesh(x, y, schlieren(x, y, v["density"]), cmap="gray", vmin=0, vmax=1, shading="nearest", rasterized=True)
        axs[r, 0].set_ylabel(f"t = {t*1e6:.0f} µs\ny [m]", fontsize=8)
        print(f"{os.path.basename(files[k])}: t = {t*1e6:.2f} us  density {v['density'].min():.4f}..{v['density'].max():.4f}  "
              f"pressure {v['pressure'].min():.0f}..{v['pressure'].max():.0f}  vf {v['volume_fraction'].min():.4f}..{v['volume_fraction'].max():.4f}")
    for ax in axs.ravel(): ax.set_aspect("equal"); ax.set_xlim(*A.xlim); ax.set_yticks([0, 0.05]); ax.tick_params(labelsize=7)
    for ax, s in zip(axs[0], ["helium volume fraction", "density [kg/m³]", "numerical schlieren"]): ax.set_title(s, fontsize=9)
    for ax in axs[-1]: ax.set_xlabel("x [m]", fontsize=8)
    fig.tight_layout()
    fig.colorbar(m0, ax=axs[:, 0], orientation="horizontal", shrink=0.8, pad=0.09 / n * 4, aspect=40)
    fig.colorbar(m1, ax=axs[:, 1], orientation="horizontal", shrink=0.8, pad=0.09 / n * 4, aspect=40)
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap="gray"), ax=axs[:, 2], orientation="horizontal", shrink=0.8, pad=0.09 / n * 4, aspect=40)
    fig.savefig(A.out, dpi=A.dpi or 220, bbox_inches="tight", pil_kwargs={"optimize": True}); print("wrote", A.out)

if A.mode == "history":
    rows = []
    for f in files:
        x, y, v, t = load(f)
        jc = len(y) // 2                                   # the two rows next to the axis y = 0.05
        vf = 0.5 * (v["volume_fraction"][jc - 1] + v["volume_fraction"][jc])
        p = v["pressure"]
        pw = p[len(y) // 8]                                # a row away from the bubble for the shock position
        k = np.where(pw > 0.5 * (101325 + 159060))[0]
        xs = x[k.max()] if len(k) else np.nan              # most downstream point with post-shock pressure
        b = np.where(vf > 0.5)[0]
        xu, xd = (x[b.min()], x[b.max()]) if len(b) else (np.nan, np.nan)
        dx = np.gradient(x); dy = np.gradient(y)
        he = (v["volume_fraction"] * dx[None, :] * dy[:, None]).sum()        # area of helium
        rows.append([t, xs, xu, xd, he, p[:, 0].min(), p[:, 0].max(), p[:, -1].min(), p[:, -1].max(), v["u"][:, 0].min(), v["u"][:, 0].max()])
    R = np.array(rows)
    hdr = "t[s] x_shock x_bubble_upstream x_bubble_downstream helium_area[m2] p_min_inflow p_max_inflow p_min_outflow p_max_outflow u_min_inflow u_max_inflow"
    if A.dat: np.savetxt(A.dat, R, fmt="%.6e", header=hdr)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    us = R[:, 0] * 1e6
    axs[0].plot(us, R[:, 1], "k-o", ms=3, label="incident / transmitted shock (y = 0.0125)")
    axs[0].plot(us, R[:, 2], "b-s", ms=3, label="bubble upstream edge (axis)")
    axs[0].plot(us, R[:, 3], "r-^", ms=3, label="bubble downstream edge (axis)")
    axs[0].plot(us, -0.10 + 418.8e-6 * us, "k:", lw=0.8, label="x = −0.10 + 418.8 t  (Mach 1.22)")
    axs[0].set_ylim(-0.12, 0.26); axs[0].set_xlabel("t [µs]"); axs[0].set_ylabel("x [m]"); axs[0].legend(fontsize=7); axs[0].grid(lw=0.3)
    axs[1].plot(us, R[:, 5], "b-", label="inflow boundary cells, min"); axs[1].plot(us, R[:, 6], "b--", label="inflow boundary cells, max")
    axs[1].plot(us, R[:, 7], "r-", label="outflow boundary cells, min"); axs[1].plot(us, R[:, 8], "r--", label="outflow boundary cells, max")
    axs[1].set_xlabel("t [µs]"); axs[1].set_ylabel("pressure [Pa]"); axs[1].legend(fontsize=7); axs[1].grid(lw=0.3)
    fig.tight_layout(); fig.savefig(A.out, dpi=160, bbox_inches="tight")
    fig.savefig(os.path.splitext(A.out)[0] + ".pdf", bbox_inches="tight"); print("wrote", A.out, "and .pdf")
