#!/usr/bin/env python3
"""
Tutorial 8: overlay the wall pressure and skin friction of several runs.
    python3 plot_compare.py OUT_BASENAME DELTA0_mm  label1=wall_a.dat[:alpha]  label2=wall_b.dat[:alpha] ...
If a ramp angle is given after the file name, the inviscid oblique-shock pressure level is drawn too.
Writes OUT_BASENAME.png and OUT_BASENAME.pdf.
"""
import sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from postprocess import oblique_shock

out, d0 = sys.argv[1], float(sys.argv[2]) * 1e-3
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9)); smax = 0
for k, item in enumerate(sys.argv[3:]):
    lab, fn = item.split("=", 1); alpha = None
    if ":" in fn: fn, alpha = fn.split(":"); alpha = float(alpha)
    w = np.loadtxt(fn); c = f"C{k}"; smax = max(smax, w[:, 1].max() / d0)
    ax[0].plot(w[:, 1] / d0, w[:, 2], c, lw=1.3, label=lab); ax[1].plot(w[:, 1] / d0, w[:, 3] * 1e3, c, lw=1.3, label=lab)
    if alpha is not None:
        pr = oblique_shock(2.85, alpha)[1]; ax[0].plot([0, 0, 20], [1, pr, pr], c, ls="--", lw=0.8)
ax[0].plot([], [], "k--", lw=0.8, label="inviscid oblique shock"); ax[0].set_ylabel("p_wall / p∞"); ax[0].legend(fontsize=8, loc="upper left")
ax[1].axhline(0, color="k", lw=0.6); ax[1].set_ylabel("cf × 10³"); ax[1].set_ylim(-1.0, 2.5); ax[1].legend(fontsize=8, loc="lower right")
for a in ax: a.set_xlim(-4.5, smax); a.set_xlabel("s / δ0  (distance along the surface from the corner)"); a.grid(lw=0.3)
fig.tight_layout(); fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=160); print("wrote", out + ".pdf/.png")
