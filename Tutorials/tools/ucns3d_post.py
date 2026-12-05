#!/usr/bin/env python3
"""
ucns3d_post.py -- small plotting helper for the UCNS3D tutorials (ParaView does the same job
interactively; this script is for quick, repeatable pictures).

Needs:  pip install numpy matplotlib vtk

  list the variables of a solution file
      python3 ucns3d_post.py info OUT_100.vtu
  2D contour plot of a cell variable (flood + optional contour lines and mesh)
      python3 ucns3d_post.py contour OUT_100.vtu --var density -o density.png [--lines 30] [--mesh]
             [--xlim 0 1 --ylim 0 1] [--vmin a --vmax b] [--cmap viridis] [--schlieren]
  3D: the same on a plane cut (default z = mid-plane)
      python3 ucns3d_post.py contour OUT_100.vtu --var density --slice z 0.05 -o cut.png
  picture of a native 2D grid
      python3 ucns3d_post.py mesh GRID_DIRECTORY -o mesh.png [--xlim .. --ylim ..]

As a module:  from ucns3d_post import read_vtu, read_native, cell_centres
"""
import argparse, os, sys
import numpy as np


# ------------------------------------------------------------------------------- readers
def read_vtu(fn, slice_axis=None, slice_pos=None):
    """returns dict: points (N,3), polys (list of index arrays), cell (dict name -> array), time.
    With slice_axis ('x','y','z') a 3D file is cut by a plane first; the cut polygons are returned
    with the two in-plane coordinates in points[:, :2]."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    fd = g.GetFieldData()
    time = float(v2n(fd.GetArray("TimeValue"))[0]) if fd.GetArray("TimeValue") else None
    if slice_axis:
        ax = "xyz".index(slice_axis)
        b = g.GetBounds()
        pos = 0.5 * (b[2 * ax] + b[2 * ax + 1]) if slice_pos is None else slice_pos
        pl = vtk.vtkPlane(); o = [0.0, 0.0, 0.0]; o[ax] = pos; nrm = [0.0, 0.0, 0.0]; nrm[ax] = 1.0
        pl.SetOrigin(o); pl.SetNormal(nrm)
        c = vtk.vtkCutter(); c.SetCutFunction(pl); c.SetInputData(g); c.Update(); g = c.GetOutput()
        pts = v2n(g.GetPoints().GetData())
        keep = [k for k in range(3) if k != ax]
        pts = np.c_[pts[:, keep], pts[:, ax]]
        ca = g.GetPolys()
    else:
        pts = v2n(g.GetPoints().GetData()); ca = g.GetCells()
    conn = v2n(ca.GetConnectivityArray()); off = v2n(ca.GetOffsetsArray())
    polys = [conn[off[i]:off[i + 1]] for i in range(len(off) - 1)]
    cd = g.GetCellData()
    cell = {cd.GetArrayName(i): v2n(cd.GetArray(i)) for i in range(cd.GetNumberOfArrays())}
    return dict(points=pts, polys=polys, cell=cell, time=time)


def read_native(d="."):
    """native binary grid -> (X (N,dim), cells (M,4|8) 0-based, bnd (K,6) [id, n1..n4, code])"""
    size = os.path.getsize(os.path.join(d, "GRID.vrt"))
    m = int(np.fromfile(os.path.join(d, "GRID.vrt"), dtype="<i4", count=1)[0])
    dim = (m - 4) // 8
    X = np.fromfile(os.path.join(d, "GRID.vrt"), dtype=np.dtype([("a", "<i4"), ("i", "<i4"), ("x", "<f8", dim), ("b", "<i4")]))["x"]
    nc = 4 if dim == 2 else 8
    C = np.fromfile(os.path.join(d, "GRID.cel"), dtype=np.dtype([("a", "<i4"), ("d", "<i4", nc + 1), ("b", "<i4")]))["d"][:, 1:] - 1
    B = np.fromfile(os.path.join(d, "GRID.bnd"), dtype=np.dtype([("a", "<i4"), ("d", "<i4", 6), ("b", "<i4")]))["d"]
    return X, C, B


def cell_centres(d):
    return np.array([d["points"][p].mean(0) for p in d["polys"]])


def to_points(d, v):
    """area-free average of a cell variable to the nodes (for smooth contour lines)"""
    n = len(d["points"]); s = np.zeros(n); w = np.zeros(n)
    for p, val in zip(d["polys"], v):
        s[p] += val; w[p] += 1
    return s / np.maximum(w, 1)


def triangles(d):
    tri, owner = [], []
    for i, p in enumerate(d["polys"]):
        for k in range(1, len(p) - 1):
            tri.append((p[0], p[k], p[k + 1])); owner.append(i)
    return np.array(tri), np.array(owner)


def get_var(d, name):
    """cell variable by name; 'name:k' picks component k of a multi-component array"""
    comp = None
    if ":" in name: name, comp = name.split(":"); comp = int(comp)
    if name not in d["cell"]:
        sys.exit(f"variable '{name}' not in file; available: {', '.join(d['cell'])}")
    v = d["cell"][name]
    if v.ndim == 2: v = v[:, comp or 0]
    return v


def schlieren(d, v):
    """numerical schlieren exp(-k |grad v| / max|grad v|) from a least-squares-free nodal gradient"""
    import matplotlib.tri as mtri
    tri, owner = triangles(d)
    T = mtri.Triangulation(d["points"][:, 0], d["points"][:, 1], tri)
    gx, gy = mtri.LinearTriInterpolator(T, to_points(d, v)).gradient(*[T.x[tri].mean(1), T.y[tri].mean(1)])
    g = np.hypot(np.asarray(gx), np.asarray(gy))
    out = np.zeros(len(d["polys"])); cnt = np.zeros(len(d["polys"]))
    np.add.at(out, owner, g); np.add.at(cnt, owner, 1)
    g = out / np.maximum(cnt, 1)
    return np.exp(-15.0 * g / np.percentile(g, 99.9))


# -------------------------------------------------------------------------------- plots
def contour(d, v, out, title=None, lines=0, mesh=False, xlim=None, ylim=None, vmin=None, vmax=None,
            cmap="viridis", label=None, figsize=None, dpi=400, cbar=True):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    import matplotlib.tri as mtri
    P = d["points"]
    xl = xlim or (P[:, 0].min(), P[:, 0].max()); yl = ylim or (P[:, 1].min(), P[:, 1].max())
    if figsize is None:
        ar = (yl[1] - yl[0]) / (xl[1] - xl[0]); w = 8.0; figsize = (w, max(2.2, min(9.0, w * ar + 0.9)))
    fig, ax = plt.subplots(figsize=figsize)
    pc = PolyCollection([P[p, :2] for p in d["polys"]], array=v, cmap=cmap,
                        edgecolors="k" if mesh else "face", linewidths=0.15 if mesh else 0.2)
    pc.set_clim(vmin if vmin is not None else v.min(), vmax if vmax is not None else v.max())
    ax.add_collection(pc)
    if lines:
        tri, _ = triangles(d)
        ax.tricontour(mtri.Triangulation(P[:, 0], P[:, 1], tri), to_points(d, v),
                      levels=np.linspace(pc.get_clim()[0], pc.get_clim()[1], lines), colors="k", linewidths=0.35)
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_xlabel("x"); ax.set_ylabel("y")
    if cbar: fig.colorbar(pc, ax=ax, label=label, shrink=0.85, pad=0.02)
    if title: ax.set_title(title, fontsize=10)
    kw = {"pil_kwargs": {"optimize": True}} if out.lower().endswith(".png") else {}
    fig.savefig(out, dpi=dpi, bbox_inches="tight", **kw); plt.close(fig)
    print("wrote", out)


def mesh_plot(grid_dir, out, xlim=None, ylim=None, title=None, dpi=160, lw=0.3, figsize=None):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection, LineCollection
    X, C, B = read_native(grid_dir)
    if X.shape[1] != 2: sys.exit("mesh picture: 2D grids only")
    xl = xlim or (X[:, 0].min(), X[:, 0].max()); yl = ylim or (X[:, 1].min(), X[:, 1].max())
    if figsize is None:
        ar = (yl[1] - yl[0]) / (xl[1] - xl[0]); w = 8.0; figsize = (w, max(2.2, min(9.0, w * ar + 0.7)))
    fig, ax = plt.subplots(figsize=figsize)
    ax.add_collection(PolyCollection(X[C], facecolors="none", edgecolors="0.25", linewidths=lw))
    col = {1: "tab:blue", 2: "tab:red", 3: "tab:green", 4: "k", 5: "tab:purple", 6: "tab:orange"}
    nam = {1: "inflow (1)", 2: "outflow (2)", 3: "symmetry (3)", 4: "wall (4)", 5: "periodic (5)", 6: "farfield (6)"}
    for code in np.unique(B[:, 5]):
        seg = X[B[B[:, 5] == code][:, 1:3] - 1]
        ax.add_collection(LineCollection(seg, colors=col.get(code, "m"), linewidths=1.6, label=nam.get(code, str(code))))
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.legend(loc="upper right", fontsize=7, framealpha=0.9)
    ax.set_title(title or f"{len(C)} cells", fontsize=10)
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    if out.lower().endswith(".png"):                              # vector twin for the LaTeX guide
        fig.savefig(out[:-4] + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("info"); a.add_argument("vtu")
    a = sub.add_parser("contour"); a.add_argument("vtu"); a.add_argument("--var", required=True)
    a.add_argument("-o", "--out", default="contour.png"); a.add_argument("--lines", type=int, default=0)
    a.add_argument("--mesh", action="store_true"); a.add_argument("--schlieren", action="store_true")
    a.add_argument("--xlim", type=float, nargs=2); a.add_argument("--ylim", type=float, nargs=2)
    a.add_argument("--vmin", type=float); a.add_argument("--vmax", type=float); a.add_argument("--cmap", default="viridis")
    a.add_argument("--slice", nargs=2, metavar=("AXIS", "POS")); a.add_argument("--title")
    a.add_argument("--dpi", type=int, default=400, help="resolution of the PNG (default 400, about 2000-2800 pixels wide)")
    a = sub.add_parser("mesh"); a.add_argument("dir"); a.add_argument("-o", "--out", default="mesh.png")
    a.add_argument("--xlim", type=float, nargs=2); a.add_argument("--ylim", type=float, nargs=2); a.add_argument("--title")
    A = ap.parse_args()
    if A.cmd == "info":
        d = read_vtu(A.vtu)
        print(f"{A.vtu}: {len(d['points'])} points, {len(d['polys'])} cells, time {d['time']}")
        for k, v in d["cell"].items():
            print(f"  {k:24s} {str(v.shape):14s} min {v.min(): .6g}  max {v.max(): .6g}")
    elif A.cmd == "contour":
        d = read_vtu(A.vtu, *( (A.slice[0], float(A.slice[1])) if A.slice else (None, None)))
        v = get_var(d, A.var)
        if A.schlieren: v = schlieren(d, v)
        contour(d, v, A.out, title=A.title or f"{A.var}, t = {d['time']:.6g}" if d["time"] is not None else A.var,
                lines=A.lines, mesh=A.mesh, xlim=A.xlim, ylim=A.ylim, vmin=A.vmin, vmax=A.vmax,
                cmap="gray" if A.schlieren else A.cmap, label="schlieren" if A.schlieren else A.var, dpi=A.dpi)
    else:
        mesh_plot(A.dir, A.out, A.xlim, A.ylim, A.title)


if __name__ == "__main__":
    main()
