#!/usr/bin/env python3
"""
gmsh2ucns3d.py -- convert a Gmsh mesh (.msh, format 2.2 ASCII) to the UCNS3D native
binary grid files GRID.cel, GRID.vrt and GRID.bnd.

    gmsh -2 case.geo -format msh2 -o case.msh        (use -3 for a 3D mesh)
    python3 gmsh2ucns3d.py case.msh [-o run_dir] [--scale 1.0] [--ascii]

Only numpy is needed.  The dimension (2D/3D) is detected from the elements.

Boundary conditions are taken from the *names* of the Gmsh physical groups (Physical Curve
in 2D, Physical Surface in 3D).  The name must start with one of the keywords below
(case-insensitive, anything may follow, e.g. "wall_upper", "periodic_x0"):

    inflow, inlet        -> 1      symmetry, slip       -> 3      periodic  -> 5
    outflow, outlet      -> 2      wall                 -> 4      farfield  -> 6

Every volume cell (2D: surface cell) must also belong to a physical group, which is the
Gmsh default behaviour as soon as one physical group is defined.

Native format written (little-endian Fortran unformatted records, 4-byte markers):
    GRID.vrt : id, x, y [, z]                               (int32, float64 ...)
    GRID.cel : id, n1..n4 (2D)  or  id, n1..n8 (3D)         (int32 ...)
               triangle  n1 n2 n3 n3          tetrahedron n1 n2 n3 n3 n4 n4 n4 n4
               pyramid   n1 n2 n3 n4 n5x4     prism       n1 n2 n3 n3 n4 n5 n6 n6
    GRID.bnd : id, n1, n2, 0, 0, code (2D)  or  id, n1..n4, code (3D; triangle: n3 repeated)
Cells are written with positive area/volume (counter-clockwise in 2D).
"""
import argparse, os, sys
import numpy as np

KEYS = [("inflow", 1), ("inlet", 1), ("outflow", 2), ("outlet", 2), ("symmetry", 3), ("slip", 3),
        ("wall", 4), ("periodic", 5), ("farfield", 6)]
NAMES = {1: "inflow", 2: "outflow", 3: "symmetry", 4: "wall", 5: "periodic", 6: "farfield"}
NNODE = {1: 2, 2: 3, 3: 4, 4: 4, 5: 8, 6: 6, 7: 5, 15: 1}          # gmsh type -> nodes (linear only)
ENAME = {2: "triangles", 3: "quadrilaterals", 4: "tetrahedra", 5: "hexahedra", 6: "prisms", 7: "pyramids"}


def read_msh2(fn):
    with open(fn) as f:
        L = f.read().split("\n")
    i, phys, nodes, elems = 0, {}, None, {}
    while i < len(L):
        s = L[i].strip()
        if s == "$MeshFormat":
            ver = L[i + 1].split()
            if not ver[0].startswith("2") or ver[1] != "0":
                sys.exit(f"{fn}: need MSH format 2.2 ASCII (run gmsh with  -format msh2), found {' '.join(ver)}")
            i += 2
        elif s == "$PhysicalNames":
            n = int(L[i + 1])
            for l in L[i + 2:i + 2 + n]:
                d, tag, name = l.split(None, 2)
                phys[(int(d), int(tag))] = name.strip().strip('"')
            i += 2 + n
        elif s == "$Nodes":
            n = int(L[i + 1])
            a = np.array(" ".join(L[i + 2:i + 2 + n]).split(), dtype=float).reshape(n, 4)
            nodes = (a[:, 0].astype(np.int64), a[:, 1:])
            i += 2 + n
        elif s == "$Elements":
            n = int(L[i + 1])
            for l in L[i + 2:i + 2 + n]:
                t = l.split()
                et, nt = int(t[1]), int(t[2])
                if et not in NNODE:
                    sys.exit(f"element type {et} is not supported (only first-order elements: set Mesh.ElementOrder = 1)")
                elems.setdefault(et, []).append([int(t[3])] + [int(x) for x in t[3 + nt:3 + nt + NNODE[et]]])
            i += 2 + n
        else:
            i += 1
    if nodes is None or not elems:
        sys.exit(f"{fn}: no nodes/elements found")
    return phys, nodes, {k: np.array(v, dtype=np.int64) for k, v in elems.items()}


def code_of(name):
    low = name.lower()
    for key, code in KEYS:
        if low.startswith(key):
            return code
    return None


def records(ints=None, reals=None):
    """structured array of Fortran unformatted records: int32 block followed by float64 block"""
    ni = ints.shape[1]; nr = 0 if reals is None else reals.shape[1]
    size = 4 * ni + 8 * nr
    fields = [("m1", "<i4"), ("i", "<i4", (ni,))] + ([("r", "<f8", (nr,))] if nr else []) + [("m2", "<i4")]
    a = np.empty(len(ints), dtype=np.dtype(fields))
    a["m1"] = a["m2"] = size; a["i"] = ints
    if nr: a["r"] = reals
    return a


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("msh"); ap.add_argument("-o", "--out", default=".")
    ap.add_argument("--scale", type=float, default=1.0, help="multiply the coordinates by this factor")
    ap.add_argument("--ascii", action="store_true", help="write formatted files (needs binio = 0 in the code profile)")
    A = ap.parse_args()
    phys, (nid, X), E = read_msh2(A.msh)
    X = X * A.scale
    dim = 3 if any(t in E for t in (4, 5, 6, 7)) else 2
    lut = np.full(nid.max() + 1, -1, dtype=np.int64); lut[nid] = np.arange(len(nid))

    # ---------------------------------------------------------------- cells
    cells = []                                                     # list of (n,4) or (n,8) arrays, 0-based file nodes
    count = {}
    for et in ((2, 3) if dim == 2 else (4, 5, 6, 7)):
        if et not in E: continue
        c = lut[E[et][:, 1:]]; p = X[c]; count[et] = len(c)
        if dim == 2:
            a = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, -1, 1] - p[:, 0, 1]) - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, -1, 0] - p[:, 0, 0])
            c[a < 0] = c[a < 0][:, ::-1]
            cells.append(c[:, [0, 1, 2, 2]] if et == 2 else c)
        else:
            third = {4: 2, 5: 3, 6: 2, 7: 3}[et]; top = {4: 3, 5: 4, 6: 3, 7: 4}[et]
            v = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, third] - p[:, 0]), p[:, top] - p[:, 0])
            neg = v < 0
            if et == 4: c[neg] = c[neg][:, [0, 2, 1, 3]]
            if et == 5: c[neg] = c[neg][:, [0, 3, 2, 1, 4, 7, 6, 5]]
            if et == 6: c[neg] = c[neg][:, [0, 2, 1, 3, 5, 4]]
            if et == 7: c[neg] = c[neg][:, [0, 3, 2, 1, 4]]
            pad = {4: [0, 1, 2, 2, 3, 3, 3, 3], 5: [0, 1, 2, 3, 4, 5, 6, 7], 6: [0, 1, 2, 2, 3, 4, 5, 5],
                   7: [0, 1, 2, 3, 4, 4, 4, 4]}[et]
            cells.append(c[:, pad])
    cells = np.vstack(cells)
    if dim == 2 and np.ptp(X[np.unique(cells), 2]) > 1e-12 * max(1.0, np.abs(X).max()):
        sys.exit("2D mesh must lie in the plane z = const")

    # ------------------------------------------------------------ boundaries
    bnd, summary, bad = [], [], []
    for et in ((1,) if dim == 2 else (2, 3)):
        if et not in E: continue
        for tag in np.unique(E[et][:, 0]):
            name = phys.get((dim - 1, int(tag)), f"<unnamed physical group {tag}>")
            code = code_of(name)
            f = lut[E[et][E[et][:, 0] == tag][:, 1:]]
            if code is None: bad.append(name); continue
            if dim == 2: f4 = np.c_[f, -np.ones((len(f), 2), dtype=np.int64)]
            else: f4 = f[:, [0, 1, 2, 2]] if et == 2 else f
            bnd.append(np.c_[f4, np.full(len(f), code)])
            summary.append((name, code, len(f)))
    if bad:
        sys.exit("physical group name(s) not recognised as a boundary type: " + ", ".join(sorted(set(bad))) +
                 "\n  names must start with: " + ", ".join(k for k, _ in KEYS))
    if not bnd: sys.exit("no boundary elements found: define Physical Curves (2D) / Physical Surfaces (3D)")
    bnd = np.vstack(bnd)

    # -------------------------------------------- keep only nodes used by cells
    used = np.unique(cells); new = np.full(len(X), -1, dtype=np.int64); new[used] = np.arange(len(used))
    cells = new[cells] + 1
    bn = bnd[:, :4].copy(); m = bn >= 0; bn[m] = new[bn[m]]
    if (bn[m] < 0).any(): sys.exit("a boundary element uses a node that belongs to no cell")
    bn[m] += 1; bn[~m] = 0
    Xu = X[used][:, :dim]

    # periodic boundaries: UCNS3D pairs the faces by coordinates with a tolerance of 1e-13, so the nodes of
    # the two sides are made to coincide exactly (Gmsh's periodic meshes agree only to about 1e-12)
    pn = np.unique(bn[bnd[:, 4] == 5][:, :dim if dim == 3 else 2]) - 1
    pn = pn[pn >= 0]
    if len(pn):
        lo, hi = Xu.min(0), Xu.max(0); L = hi - lo; tol = 1e-8 * L.max()
        if np.abs(lo).max() > tol:
            sys.exit("periodic domain must have its lower corner at the origin (UCNS3D requirement); "
                     f"found lower corner {lo}")
        nfix = 0
        for d in range(dim):
            a = pn[np.abs(Xu[pn, d]) < tol]; b = pn[np.abs(Xu[pn, d] - hi[d]) < tol]
            if len(a) == 0 and len(b) == 0: continue
            if len(a) != len(b): sys.exit(f"periodic sides normal to {'xyz'[d]} have {len(a)} and {len(b)} nodes: not conformal")
            oth = [k for k in range(dim) if k != d]
            Xu[a, d] = 0.0; Xu[b, d] = hi[d]
            for s0 in range(0, len(b), 2000):                       # nearest node of side a for each node of side b
                bb = b[s0:s0 + 2000]
                dist = ((Xu[bb][:, None, oth] - Xu[a][None, :, oth]) ** 2).sum(-1)
                j = dist.argmin(1)
                if np.sqrt(dist[np.arange(len(bb)), j]).max() > 1e-6 * L.max():
                    sys.exit(f"periodic sides normal to {'xyz'[d]} do not match: use 'Periodic Curve/Surface' in the .geo file")
                Xu[bb[:, None], oth] = Xu[a[j][:, None], oth]; nfix += len(bb)
        print(f"  periodic: {nfix} node pairs made to coincide exactly")

    # check that the boundary is closed (every exterior face has a boundary element)
    if dim == 2:
        fc = np.vstack([cells[:, [k, (k + 1) % 4]] for k in range(4)]); fc = fc[fc[:, 0] != fc[:, 1]]
        nb_ext = (np.unique(np.sort(fc, 1), axis=0, return_counts=True)[1] == 1).sum()
    else:
        quads = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
        keys = []
        for q in quads:
            f = np.sort(cells[:, q], 1)
            nu = (np.diff(f, axis=1) != 0).sum(1) + 1
            f = f[nu >= 3]                                         # collapsed faces of tets/pyramids/prisms dropped
            g = f.copy(); g[:, 1:][f[:, 1:] == f[:, :-1]] = 0; g.sort(1)   # triangle -> (0, a, b, c)
            keys.append(g)
        keys = np.vstack(keys)
        nb_ext = (np.unique(keys, axis=0, return_counts=True)[1] == 1).sum()

    # ----------------------------------------------------------------- write
    os.makedirs(A.out, exist_ok=True)
    NN, NC, NB = len(Xu), len(cells), len(bnd)
    ids = lambda n: np.arange(1, n + 1, dtype=np.int64)[:, None]
    P = lambda f: os.path.join(A.out, f)
    if A.ascii:
        np.savetxt(P("GRID.vrt"), np.c_[ids(NN), Xu], fmt="     %8d" + "  %21.14e" * dim)
        np.savetxt(P("GRID.cel"), np.c_[ids(NC), cells], fmt="%10d")
        np.savetxt(P("GRID.bnd"), np.c_[ids(NB), bn, bnd[:, 4]], fmt="%12d")
    else:
        records(ids(NN), Xu).tofile(P("GRID.vrt"))
        records(np.c_[ids(NC), cells]).tofile(P("GRID.cel"))
        records(np.c_[ids(NB), bn, bnd[:, 4]]).tofile(P("GRID.bnd"))

    print(f"{A.msh}: {dim}D, {NN} nodes, {NC} cells (" + ", ".join(f"{n} {ENAME[t]}" for t, n in count.items()) + ")")
    print("  extent: " + "  ".join(f"{'xyz'[d]} [{Xu[:, d].min():.6g}, {Xu[:, d].max():.6g}]" for d in range(dim)))
    for name, code, n in summary:
        print(f"  boundary {name:24s} -> code {code} ({NAMES[code]:8s})  {n} faces")
    if nb_ext != NB:
        print(f"  WARNING: {nb_ext} exterior faces but {NB} boundary elements: some boundary has no physical group")
    print(f"  written {P('GRID.vrt')}, GRID.cel, GRID.bnd" + ("  (ASCII)" if A.ascii else ""))


if __name__ == "__main__":
    main()
