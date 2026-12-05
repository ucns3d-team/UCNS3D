#!/usr/bin/env python3
"""Tutorial 4: percentage of troubled cells (cells handed to the finite-volume WENO scheme) of the
hybrid DG-FV run, from troubled.dat (columns: time, percentage of cells).
usage: python3 plot_troubled.py [troubled.dat] [output_basename]   -> basename.png and basename.pdf"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
fn = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "troubled_dg_hybrid.dat")
out = sys.argv[2] if len(sys.argv) > 2 else "troubled_cells"
d = np.loadtxt(fn)
fig, ax = plt.subplots(figsize=(5.4, 3.4))
ax.plot(d[:, 0], d[:, 1], lw=1.5)
ax.set_xlabel("time"); ax.set_ylabel("troubled cells [% of all cells]"); ax.set_ylim(0, None); ax.set_xlim(0, d[-1, 0])
ax.grid(True, lw=0.3); ax.set_title("Hybrid DG P2 - WENO 3, 3,710 cells", fontsize=10)
for ext in ("png", "pdf"): fig.savefig(out + "." + ext, dpi=160, bbox_inches="tight")
print("wrote", out + ".png", out + ".pdf", " first %.2f %%  last %.2f %%" % (d[0, 1], d[-1, 1]))
