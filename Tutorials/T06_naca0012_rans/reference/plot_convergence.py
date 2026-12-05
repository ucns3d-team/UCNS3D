#!/usr/bin/env python3
"""Residual and force histories of the steady RANS runs.
usage: python3 plot_convergence.py [dir_with_residual.dat_and_FORCE.dat] [out.png] [--restart ITER]
residual.dat: iteration, then the residuals of density, x-momentum, y-momentum, energy and the SA variable,
each divided by its largest value so far.   FORCE.dat: iteration, time, CL, CD."""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("dir", nargs="?", default=here); ap.add_argument("out", nargs="?", default="convergence.png")
ap.add_argument("--restart", type=int, nargs="*", default=[], help="iteration(s) at which the scheme was changed")
ap.add_argument("--cl", type=float, default=1.0909); ap.add_argument("--cd", type=float, default=0.01231)
a = ap.parse_args()
r = np.loadtxt(os.path.join(a.dir, "residual.dat")); f = np.loadtxt(os.path.join(a.dir, "FORCE.dat"))
fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.9))
for k, n in enumerate(["ρ", "ρu", "ρv", "ρE", "SA ν~"]):
    ax[0].semilogy(r[:, 0], r[:, k + 1], lw=0.9, label=n)
ax[0].set_xlabel("iteration"); ax[0].set_ylabel("normalised residual"); ax[0].legend(fontsize=7, ncol=2); ax[0].grid(lw=0.3, which="both")
ax[1].plot(f[:, 0], f[:, 2], "C0", lw=1); ax[1].axhline(a.cl, color="k", ls=":", lw=0.9, label=f"NASA TMR (CFL3D) {a.cl}")
ax[1].set_ylim(a.cl - 0.15, a.cl + 0.1); ax[1].set_xlabel("iteration"); ax[1].set_ylabel("CL"); ax[1].grid(lw=0.3); ax[1].legend(fontsize=7)
ax[2].plot(f[:, 0], f[:, 3], "C3", lw=1); ax[2].axhline(a.cd, color="k", ls=":", lw=0.9, label=f"NASA TMR (CFL3D) {a.cd}")
ax[2].set_ylim(a.cd - 0.004, a.cd + 0.012); ax[2].set_xlabel("iteration"); ax[2].set_ylabel("CD"); ax[2].grid(lw=0.3); ax[2].legend(fontsize=7)
for x in a.restart:
    for b in ax: b.axvline(x, color="0.5", ls="--", lw=0.8)
fig.tight_layout(); fig.savefig(a.out, dpi=160); fig.savefig(os.path.splitext(a.out)[0] + ".pdf")
print("wrote", a.out, "and the .pdf next to it")
