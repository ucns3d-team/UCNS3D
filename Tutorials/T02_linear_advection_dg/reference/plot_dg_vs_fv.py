#!/usr/bin/env python3
"""Tutorial 2: convergence and cost of DG (errors_summary.txt) against the finite-volume
results of Tutorial 1 (fv_errors_tutorial1.txt).

columns of both files: name N cells p scheme_id Linf L2 mean cpu_seconds wall_seconds [rk cfl iterations]

usage: python3 plot_dg_vs_fv.py [output_directory]
writes convergence_dg_fv.{png,pdf} and error_vs_walltime.{png,pdf} and prints the table of orders
"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1] if len(sys.argv) > 1 else "."


def load(fn):
    d = {}
    for l in open(os.path.join(here, fn)):
        if not l.strip() or l.startswith("#"): continue
        r = l.split()
        s = r[0].split("_")[0]                     # p2_32 -> p2 ; weno4 -> weno4
        d.setdefault(s, []).append((float(r[2]), float(r[6]), float(r[9]), int(r[3])))
    return {k: np.array(sorted(v)) for k, v in d.items()}


dg, fv = load("errors_summary.txt"), load("fv_errors_tutorial1.txt")
lab_dg = {"p1": "DG P1 (order 2)", "p2": "DG P2 (order 3)", "p3": "DG P3 (order 4)"}
lab_fv = {"muscl2": "FV MUSCL 2", "weno3": "FV WENO 3", "weno4": "FV WENO 4", "weno5": "FV WENO 5"}
col = {"p1": "tab:blue", "p2": "tab:orange", "p3": "tab:green",
       "muscl2": "tab:blue", "weno3": "tab:orange", "weno4": "tab:green", "weno5": "tab:red"}

print(f"{'scheme':8s} {'cells':>6s} {'DOF':>7s} {'L2':>11s} {'order':>6s} {'wall s':>8s}")
for name, d in list(dg.items()) + list(fv.items()):
    h = 1 / np.sqrt(d[:, 0]); e = d[:, 1]
    o = np.r_[np.nan, np.log(e[:-1] / e[1:]) / np.log(h[:-1] / h[1:])]
    for (c, l2, w, p), oo in zip(d, o):
        ndof = int(c * (p + 1) * (p + 2) / 2) if name in dg else int(c)
        print(f"{name:8s} {int(c):6d} {ndof:7d} {l2:11.3e} {oo:6.2f} {w:8.1f}")

# ---- convergence: L2 error against mesh size
fig, ax = plt.subplots(figsize=(5.6, 4.6))
for name, d in fv.items():
    ax.loglog(1 / np.sqrt(d[:, 0]), d[:, 1], "s--", color=col[name], mfc="none", lw=1, ms=5, label=lab_fv[name])
for name, d in dg.items():
    ax.loglog(1 / np.sqrt(d[:, 0]), d[:, 1], "o-", color=col[name], lw=1.6, ms=6, label=lab_dg[name])
ax.set_xlabel("h = 1 / sqrt(number of cells)"); ax.set_ylabel("L2 error at t = 1")
ax.grid(True, which="both", lw=0.3); ax.legend(fontsize=8, ncol=2)
ax.set_title("Same meshes: DG (solid) and finite volume (dashed)", fontsize=10)
for ext in ("png", "pdf"): fig.savefig(os.path.join(out, "convergence_dg_fv." + ext), dpi=160, bbox_inches="tight")

# ---- cost: L2 error against wall-clock time
fig, ax = plt.subplots(figsize=(5.6, 4.6))
for name, d in fv.items():
    ax.loglog(d[:, 2], d[:, 1], "s--", color=col[name], mfc="none", lw=1, ms=5, label=lab_fv[name])
for name, d in dg.items():
    ax.loglog(d[:, 2], d[:, 1], "o-", color=col[name], lw=1.6, ms=6, label=lab_dg[name])
ax.set_xlabel("wall-clock time of the run [s]  (2 MPI x 5 OpenMP)"); ax.set_ylabel("L2 error at t = 1")
ax.grid(True, which="both", lw=0.3); ax.legend(fontsize=8, ncol=2)
ax.set_title("Error against cost (610, 2398, 9520 cells along each line)", fontsize=10)
for ext in ("png", "pdf"): fig.savefig(os.path.join(out, "error_vs_walltime." + ext), dpi=160, bbox_inches="tight")
print("wrote convergence_dg_fv.{png,pdf} and error_vs_walltime.{png,pdf} in", out)
