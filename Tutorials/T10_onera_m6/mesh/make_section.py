#!/usr/bin/env python3
"""
make_section.py -- ONERA "D" section table for m6.geo

The section is not typed in from a published table.  It is recovered from the wall nodes that the
old UCNS3D ONERA M6 grid has on the symmetry plane (42 points on the upper side, file
section_old_grid_nodes.txt, x/c and z/c normalised by the chord of that grid, whose trailing edge
is extended to a sharp point at 0.810491 m).  A cubic spline in the angle t, x = (1 - cos t)/2,
is passed through the points and their mirror image, so that the nose is round and symmetric.
The curve is then cut at the original blunt trailing edge (root chord 0.8059 m) and rescaled so
that x runs from 0 to 1.

Output: section.geo  (lists XS[], ZS[] of the upper side from the leading to the trailing edge,
and the indices of the points where the curve is split), included by m6.geo.
"""
import numpy as np
from scipy.interpolate import CubicSpline

d = np.loadtxt("section_old_grid_nodes.txt")
x, z = d[:, 0], d[:, 1]
x[0] = 0.0
c_sharp, c_blunt = 0.8104914840860116, 0.8059            # root chords [m]: old grid (closed TE), original wing
t = np.arccos(1.0 - 2.0 * x)                             # 0 at the leading edge, pi at the sharp trailing edge
tt = np.r_[-t[:0:-1], t]; zz = np.r_[-z[:0:-1], z]       # odd extension -> smooth round nose
s = CubicSpline(tt, zz)
xcut = c_blunt / c_sharp                                 # 0.99433 : position of the blunt trailing edge
XN, XM = 0.04, 0.50                                      # split points: end of the nose patch, mid-chord
tn, tm, te = [np.arccos(1 - 2 * v * xcut) for v in (XN, XM, 1.0)]
NN, NF, NR = 12, 24, 24                                  # spline intervals: half nose, front, rear
T = np.r_[np.linspace(0, tn, NN + 1), np.linspace(tn, tm, NF + 1)[1:], np.linspace(tm, te, NR + 1)[1:]]
X = (1 - np.cos(T)) / 2 / xcut; Z = s(T) / xcut
X[0] = 0; Z[0] = 0; X[-1] = 1.0
with open("section.geo", "w") as f:
    f.write("// ONERA D section (upper side, leading edge -> blunt trailing edge), written by make_section.py\n")
    f.write(f"iN = {NN}; iM = {NN + NF}; iT = {NN + NF + NR};   // indices: end of nose patch, mid-chord, trailing edge\n")
    f.write("XS[] = {" + ", ".join(f"{v:.9f}" for v in X) + "};\n")
    f.write("ZS[] = {" + ", ".join(f"{v:.9f}" for v in Z) + "};\n")
xx = np.linspace(0, np.pi, 4001); zf = s(xx)
print(f"points {len(X)}; t/c (blunt chord) = {2 * zf.max() / xcut:.4f} at x/c = {(1 - np.cos(xx[zf.argmax()])) / 2 / xcut:.3f}")
print(f"trailing-edge thickness / c = {2 * Z[-1]:.5f}  ({2 * Z[-1] * c_blunt * 1000:.2f} mm at the root)")
print(f"nose radius / c = {2 * s(0.0, 1) ** 2 / xcut:.4f}")
np.savetxt("section_upper.txt", np.c_[X, Z], fmt="%.9f", header="x/c z/c upper side of the section used by m6.geo")
