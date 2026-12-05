#!/usr/bin/env python3
"""
Interface positions written by the solver for initial condition 405 (pos1.dat, pos2.dat, pos3.dat).

  python3 plot_interfaces.py RUN_DIR [RUN_DIR2 ...] -o interfaces.png [--labels a b] [--t0 60e-6]

The solver looks at the cells with helium volume fraction >= 0.4 (2D; > 0.1 in 3D) and writes
  pos1.dat  the most upstream such cell of the whole domain             -> upstream interface
  pos2.dat  the most upstream such cell near the axis (y ~ 0.05)        -> air jet on the axis
  pos3.dat  the most downstream such cell near the axis                 -> downstream interface
columns: time, x of the cell centre, then the primitive variables of that cell.
The positions are cell centres, so they move in steps of one cell.

A straight line is fitted over the time windows used in the literature for the mean interface
velocities (times counted from the moment the shock reaches the bubble, t0):
  upstream interface 10-52 us,  jet 140-240 us,  downstream interface 140-240 us.
"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("runs", nargs="+"); ap.add_argument("-o", "--out", default="interfaces.png")
ap.add_argument("--labels", nargs="+"); ap.add_argument("--t0", type=float, default=60e-6)
A = ap.parse_args()
labels = A.labels or [os.path.basename(os.path.normpath(r)) for r in A.runs]
WIN = {"pos1.dat": ("upstream interface", 10e-6, 52e-6), "pos2.dat": ("jet (axis)", 140e-6, 240e-6),
       "pos3.dat": ("downstream interface", 140e-6, 240e-6)}
fig, ax = plt.subplots(figsize=(6.4, 4.2)); ls = ["-", "--", ":"]; col = {"pos1.dat": "tab:blue", "pos2.dat": "tab:green", "pos3.dat": "tab:red"}
for k, (run, lab) in enumerate(zip(A.runs, labels)):
    for f, (name, a, b) in WIN.items():
        d = np.loadtxt(os.path.join(run, f), usecols=(0, 1)); t, x = d[:, 0] - A.t0, d[:, 1]
        ax.plot(t * 1e6, x, ls[k % 3], color=col[f], lw=1.1, label=f"{name}, {lab}")
        m = (t >= a) & (t <= b)
        v = np.polyfit(t[m], x[m], 1)[0] if m.sum() > 2 else np.nan
        print(f"{lab:12s} {name:22s} mean velocity over {a*1e6:.0f}-{b*1e6:.0f} us after impact: {v:7.1f} m/s  ({m.sum()} samples)")
ax.set_xlabel("time after the shock reaches the bubble [µs]"); ax.set_ylabel("x [m]"); ax.grid(lw=0.3); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(A.out, dpi=160, bbox_inches="tight"); fig.savefig(os.path.splitext(A.out)[0] + ".pdf", bbox_inches="tight")
print("wrote", A.out, "and .pdf")
