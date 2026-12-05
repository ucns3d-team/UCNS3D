#!/usr/bin/env python3
"""
Tutorial 7: what a wrong inflow state does.  Pressure and velocity along the channel (row of cells
near y = 0.0125, away from the bubble) for a correct run and for a run with the wrong sign of the
inflow velocity on line 18 of UCNS3D.DAT.

  python3 plot_inflow_check.py CORRECT.vtu WRONG.vtu -o inflow_check.png [--dat inflow_check.dat]
"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def load(fn):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    cc = vtk.vtkCellCenters(); cc.SetInputData(g); cc.Update()
    c = np.round(v2n(cc.GetOutput().GetPoints().GetData()).astype(float), 9)
    y = np.unique(c[:, 1]); row = c[:, 1] == y[len(y) // 8]
    o = np.argsort(c[row, 0])
    get = lambda n: v2n(g.GetCellData().GetArray(n))[row][o]
    return c[row, 0][o], get("pressure"), get("u"), float(v2n(g.GetFieldData().GetArray("TimeValue"))[0])

ap = argparse.ArgumentParser(); ap.add_argument("good"); ap.add_argument("bad"); ap.add_argument("-o", "--out", default="inflow_check.png")
ap.add_argument("--dat"); A = ap.parse_args()
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4)); out = []
for fn, lab, st in ((A.good, "correct: u = +114.49 on line 18", "b-"), (A.bad, "wrong: u = −114.49 on line 18", "r-")):
    x, p, u, t = load(fn); lab = f"{lab}  (t = {t*1e6:.0f} µs)"
    axs[0].plot(x, p / 1e3, st, lw=1.1, label=lab); axs[1].plot(x, u, st, lw=1.1, label=lab)
    out.append(np.c_[x, p, u]); print(f"{lab}: p {p.min():.0f}..{p.max():.0f} Pa, u {u.min():.2f}..{u.max():.2f} m/s")
axs[0].set_ylabel("pressure [kPa]"); axs[1].set_ylabel("u [m/s]")
for ax in axs: ax.set_xlabel("x [m]"); ax.set_xlim(-0.25, 0.0); ax.grid(lw=0.3); ax.legend(fontsize=7)
if A.dat:
    np.savetxt(A.dat, np.hstack(out), fmt="%.6e", header="correct: x p u   wrong: x p u   (row of cells near y = 0.0125)")
fig.tight_layout(); fig.savefig(A.out, dpi=160, bbox_inches="tight"); fig.savefig(os.path.splitext(A.out)[0] + ".pdf", bbox_inches="tight")
print("wrote", A.out, "and .pdf")
