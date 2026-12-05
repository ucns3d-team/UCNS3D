#!/usr/bin/env python3
"""
check_mesh.py -- sanity checks of a native UCNS3D 3D grid (GRID.cel/.vrt/.bnd) before running:
cell types, cell volumes (must all be positive), flatness of the symmetry plane, height of the
first cell on the wall, size of the wall faces.

    python3 check_mesh.py GRID_DIRECTORY
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ucns3d_post import read_native


def tetvol(a, b, c, d):
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a) / 6.0


def volumes(X, C):
    """volume of every cell from a split into tetrahedra around the cell centre (native ordering:
    hexa n1..n8, prism n1 n2 n3 n3 n4 n5 n6 n6, pyramid n1 n2 n3 n4 n5x4, tetra n1 n2 n3 n3 n4x4)"""
    P = X[C]; cen = P.mean(1)                      # repeated nodes only shift the centre a little
    vol = np.zeros(len(C))
    faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]   # outward for a positive hexa
    for f in faces:
        a, b, c, d = (P[:, k] for k in f)
        fc = 0.25 * (a + b + c + d)
        for p, q in ((a, b), (b, c), (c, d), (d, a)):
            vol -= tetvol(p, q, fc, cen)
    return vol


def wall_heights(X, C, B):
    """centres of the wall faces and height of the cell on each of them: distance of the nodes of the cell
    that are not on the wall face from that face"""
    wb = B[B[:, 5] == 4][:, 1:5] - 1
    wall = np.zeros(len(X), bool); wall[np.unique(wb)] = True
    faces_of = {}
    for k, f in enumerate(wb): faces_of.setdefault(f.min(), []).append(k)
    a, b, c = X[wb[:, 0]], X[wb[:, 1]], X[wb[:, 2]]
    nrm = np.cross(b - a, c - a); nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    h = np.full(len(wb), np.nan)
    for i in np.where(wall[C].sum(1) >= 3)[0]:
        cn = set(C[i].tolist())
        for n in cn:
            for k in faces_of.get(n, []):
                fn = set(wb[k].tolist())
                if fn <= cn:
                    off = np.array(sorted(cn - fn))
                    h[k] = np.abs((X[off] - a[k]) @ nrm[k]).min()
    fc = np.array([X[np.unique(f)].mean(0) for f in wb])
    return fc, h


def face_check(C):
    """every face must belong to one cell (boundary) or two cells (interior); returns the numbers of faces
    with 1, 2 and more than 2 cells"""
    quads = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    keys = []
    for q in quads:
        f = np.sort(C[:, q], 1)
        f = f[(np.diff(f, axis=1) != 0).sum(1) >= 2]                   # at least three different nodes
        g = f.copy(); g[:, 1:][f[:, 1:] == f[:, :-1]] = -1; g.sort(1)  # triangle -> (-1, a, b, c)
        keys.append(g)
    n = np.unique(np.vstack(keys), axis=0, return_counts=True)[1]
    return (n == 1).sum(), (n == 2).sum(), (n > 2).sum()


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "."
    X, C, B = read_native(d)
    nu = np.array([len(np.unique(c)) for c in C])
    name = {4: "tetrahedra", 5: "pyramids", 6: "prisms", 8: "hexahedra"}
    print(f"{len(X)} nodes, {len(C)} cells: " + ", ".join(f"{(nu == k).sum()} {name[k]}" for k in (8, 6, 5, 4) if (nu == k).any()))
    v = volumes(X, C)
    print(f"cell volume: min {v.min():.3e}  max {v.max():.3e}  total {v.sum():.6g}   negative or zero: {(v <= 0).sum()}")
    P = X[C]; q = v / np.linalg.norm(P.max(1) - P.min(1), axis=1) ** 3      # volume / (bounding-box diagonal)^3
    for k in (8, 6, 5, 4):
        if (nu == k).any(): print(f"   {name[k]:10s} min volume {v[nu == k].min():.3e}   min volume/diagonal^3 {q[nu == k].min():.2e}")
    flat = np.where(((nu == 4) | (nu == 5)) & (q < 1e-7))[0]
    print(f"flat tetrahedra/pyramids (volume/diagonal^3 < 1e-7): {len(flat)}")
    for i in flat[:10]: print("   cell", i + 1, name[nu[i]], "at", np.round(P[i].mean(0), 4), f"volume {v[i]:.2e}")
    n1, n2, n3 = face_check(C)
    print(f"faces: {n2} interior, {n1} on the boundary ({len(B)} boundary faces in GRID.bnd), {n3} shared by more than two cells")
    for code, nm in ((3, "symmetry"), (4, "wall"), (6, "far field")):
        b = B[B[:, 5] == code]
        if not len(b): continue
        n = np.unique(b[:, 1:5]) - 1
        print(f"boundary code {code} ({nm}): {len(b)} faces ({(b[:, 3] != b[:, 4]).sum()} quadrilaterals), "
              + "  ".join(f"{'xyz'[i]} [{X[n, i].min():.6g}, {X[n, i].max():.6g}]" for i in range(3)))
    wb = B[B[:, 5] == 4][:, 1:5] - 1
    a, b, c, d4 = (X[wb[:, k]] for k in range(4))
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1) + 0.5 * np.linalg.norm(np.cross(c - a, d4 - a), axis=1)
    fc, h = wall_heights(X, C, B)
    print(f"wall faces: {len(wb)}, wetted area {area.sum():.4f} m2, faces without a cell: {np.isnan(h).sum()}")
    print(f"first cell height on the wall: min {np.nanmin(h):.3e}  median {np.nanmedian(h):.3e}  max {np.nanmax(h):.3e} m")
    if (v <= 0).any(): sys.exit("ERROR: cells with non-positive volume")
    if n3 or n1 != len(B): sys.exit("ERROR: the cells do not fit together (overlapping cells or a hole in the boundary); change HNEAR or HTIP slightly and mesh again")
    if len(flat): sys.exit("ERROR: flat (zero-volume) cells; change HNEAR or HTIP slightly and mesh again")


if __name__ == "__main__":
    main()
