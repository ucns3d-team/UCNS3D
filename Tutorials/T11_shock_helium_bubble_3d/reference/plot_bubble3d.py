#!/usr/bin/env python3
"""
Pictures and numbers for Tutorial 11 (3D shock / helium bubble) from UCNS3D .vtu files.

  python3 plot_bubble3d.py list    RUN_DIR                      time stored in every OUT_*.vtu
  python3 plot_bubble3d.py slices  RUN_DIR -o slices.png --times 0 150e-6 300e-6 ...
        mid-plane z = 0.05 (mean of the two cell layers next to it): helium volume fraction, density,
        pressure, for the snapshot nearest to each requested time
  python3 plot_bubble3d.py history RUN_DIR -o history.png --dat history.dat
        shock position, bubble edges on the axis, helium volume, pressure in the boundary cell layers

The mesh of this tutorial is a tensor-product hexahedral grid, so the cell values are sorted into
3D arrays by cell centre.  Needs numpy, matplotlib, vtk.
"""
import sys, os, glob, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load(fn, names=("density", "pressure", "volume_fraction", "u")):
    """x, y, z cell-centre coordinates, dict of (nz, ny, nx) arrays, time"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    cc = vtk.vtkCellCenters(); cc.SetInputData(g); cc.Update()
    c = np.round(v2n(cc.GetOutput().GetPoints().GetData()).astype(float), 9)
    x, y, z = (np.unique(c[:, k]) for k in range(3))
    i, j, k = (np.searchsorted(a, c[:, n]) for n, a in enumerate((x, y, z)))
    out = {}
    for n in names:
        a = np.empty((len(z), len(y), len(x))); a[k, j, i] = v2n(g.GetCellData().GetArray(n)); out[n] = a
    return x, y, z, out, float(v2n(g.GetFieldData().GetArray("TimeValue"))[0])


def time_of(fn):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update()
    return float(v2n(r.GetOutput().GetFieldData().GetArray("TimeValue"))[0])


ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=["list", "slices", "history"]); ap.add_argument("src")
ap.add_argument("-o", "--out", default="bubble3d.png"); ap.add_argument("--times", type=float, nargs="+")
ap.add_argument("--xlim", type=float, nargs=2, default=[-0.13, 0.2]); ap.add_argument("--dat")
ap.add_argument("--dpi", type=int, default=220, help="resolution of the slices picture (default 220)")
A = ap.parse_args()
files = sorted(glob.glob(os.path.join(A.src, "OUT_*.vtu")), key=lambda s: int(s.split("_")[-1].split(".")[0]))
T = np.array([time_of(f) for f in files])

if A.mode == "list":
    for f, t in zip(files, T): print(f"{os.path.basename(f):16s} t = {t*1e6:8.2f} microseconds")

if A.mode == "slices":
    pick = [int(np.argmin(abs(T - t))) for t in A.times]; n = len(pick)
    fig, axs = plt.subplots(n, 3, figsize=(13.5, 1.5 * n + 0.6), sharex=True, sharey=True, squeeze=False)
    for r, q in enumerate(pick):
        x, y, z, v, t = load(files[q]); kc = len(z) // 2
        mid = lambda a: 0.5 * (a[kc - 1] + a[kc])
        m0 = axs[r, 0].pcolormesh(x, y, mid(v["volume_fraction"]), cmap="turbo", vmin=0, vmax=0.95, shading="nearest", rasterized=True)
        m1 = axs[r, 1].pcolormesh(x, y, mid(v["density"]), cmap="viridis", vmin=0.2, vmax=1.9, shading="nearest", rasterized=True)
        m2 = axs[r, 2].pcolormesh(x, y, mid(v["pressure"]) / 1e5, cmap="coolwarm", vmin=0.9, vmax=1.9, shading="nearest", rasterized=True)
        axs[r, 0].set_ylabel(f"t = {t*1e6:.0f} µs\ny [m]", fontsize=8)
        print(f"{os.path.basename(files[q])}: t = {t*1e6:.2f} us  density {v['density'].min():.4f}..{v['density'].max():.4f}  "
              f"pressure {v['pressure'].min():.0f}..{v['pressure'].max():.0f}  vf {v['volume_fraction'].min():.4f}..{v['volume_fraction'].max():.4f}")
    for ax in axs.ravel(): ax.set_aspect("equal"); ax.set_xlim(*A.xlim); ax.set_yticks([0, 0.05]); ax.tick_params(labelsize=7)
    for ax, s in zip(axs[0], ["helium volume fraction, plane z = 0.05", "density [kg/m³]", "pressure [bar]"]): ax.set_title(s, fontsize=9)
    for ax in axs[-1]: ax.set_xlabel("x [m]", fontsize=8)
    fig.tight_layout()
    for m, k in ((m0, 0), (m1, 1), (m2, 2)):
        fig.colorbar(m, ax=axs[:, k], orientation="horizontal", shrink=0.8, pad=0.36 / n, aspect=40)
    fig.savefig(A.out, dpi=A.dpi, bbox_inches="tight", pil_kwargs={"optimize": True}); print("wrote", A.out)

if A.mode == "history":
    rows = []
    for f in files:
        x, y, z, v, t = load(f); kc, jc = len(z) // 2, len(y) // 2
        vf = v["volume_fraction"][kc - 1:kc + 1, jc - 1:jc + 1].mean((0, 1))           # axis of the channel
        p = v["pressure"]
        k = np.where(p[1, 1] > 0.5 * (101325 + 159060))[0]                            # along a corner of the channel
        xs = x[k.max()] if len(k) else np.nan
        b = np.where(vf > 0.5)[0]
        xu, xd = (x[b.min()], x[b.max()]) if len(b) else (np.nan, np.nan)
        dx, dy, dz = np.gradient(x), np.gradient(y), np.gradient(z)
        he = (v["volume_fraction"] * dx[None, None, :] * dy[None, :, None] * dz[:, None, None]).sum()
        rows.append([t, xs, xu, xd, he, p[:, :, 0].min(), p[:, :, 0].max(), p[:, :, -1].min(), p[:, :, -1].max(),
                     v["u"][:, :, 0].min(), v["u"][:, :, 0].max()])
    R = np.array(rows)
    hdr = "t[s] x_shock x_bubble_upstream x_bubble_downstream helium_volume[m3] p_min_inflow p_max_inflow p_min_outflow p_max_outflow u_min_inflow u_max_inflow"
    if A.dat: np.savetxt(A.dat, R, fmt="%.6e", header=hdr)
    us = R[:, 0] * 1e6
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    axs[0].plot(us, R[:, 1], "k-o", ms=3, label="shock (corner of the channel)")
    axs[0].plot(us, R[:, 2], "b-s", ms=3, label="bubble upstream edge (axis)")
    axs[0].plot(us, R[:, 3], "r-^", ms=3, label="bubble downstream edge (axis)")
    axs[0].plot(us, -0.10 + 418.8e-6 * us, "k:", lw=0.8, label="x = −0.10 + 418.8 t  (Mach 1.22)")
    axs[0].set_ylim(-0.12, 0.26); axs[0].set_xlabel("t [µs]"); axs[0].set_ylabel("x [m]"); axs[0].legend(fontsize=7); axs[0].grid(lw=0.3)
    axs[1].plot(us, R[:, 5], "b-", label="inflow boundary cells, min"); axs[1].plot(us, R[:, 6], "b--", label="inflow boundary cells, max")
    axs[1].plot(us, R[:, 7], "r-", label="outflow boundary cells, min"); axs[1].plot(us, R[:, 8], "r--", label="outflow boundary cells, max")
    axs[1].set_xlabel("t [µs]"); axs[1].set_ylabel("pressure [Pa]"); axs[1].legend(fontsize=7); axs[1].grid(lw=0.3)
    fig.tight_layout(); fig.savefig(A.out, dpi=160, bbox_inches="tight")
    fig.savefig(os.path.splitext(A.out)[0] + ".pdf", bbox_inches="tight"); print("wrote", A.out, "and .pdf")
