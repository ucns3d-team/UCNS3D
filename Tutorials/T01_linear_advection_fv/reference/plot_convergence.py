#!/usr/bin/env python3
"""convergence plot from errors_summary.txt (columns: scheme N cells p scheme_id Linf L2 mean wall cpu)"""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, sys, os
fn = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "errors_summary.txt")
rows = [l.split() for l in open(fn) if l.strip()]
fig, ax = plt.subplots(figsize=(5.2, 4.2))
for s in dict.fromkeys(r[0] for r in rows):
    h = np.array([1 / np.sqrt(float(r[2])) for r in rows if r[0] == s]); e = np.array([float(r[6]) for r in rows if r[0] == s])
    o = np.log(e[:-1] / e[1:]) / np.log(h[:-1] / h[1:])
    ax.loglog(h, e, "o-", label=f"{s}  (order {o[-1]:.1f})"); print(s, "L2", e, "orders", np.round(o, 2))
ax.set_xlabel(r"$h = 1/\sqrt{N_{cells}}$"); ax.set_ylabel(r"$L_2$ error"); ax.grid(True, which="both", lw=0.3); ax.legend(fontsize=8)
out = sys.argv[2] if len(sys.argv) > 2 else "convergence.png"
fig.savefig(out, dpi=160, bbox_inches="tight"); fig.savefig(out[:-4] + ".pdf", bbox_inches="tight"); print("wrote", out)
