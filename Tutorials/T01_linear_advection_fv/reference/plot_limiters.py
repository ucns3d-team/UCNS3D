#!/usr/bin/env python3
"""Tutorial 1, MUSCL limiter study: error table and figures.

  one line of numbers for a run (final file compared with the initial file of the same run)
      python3 plot_limiters.py errors OUT_0.vtu OUT_last.vtu
  figures from limiter_study.txt and from a folder of runs
      python3 plot_limiters.py figures [runs_folder] [output_folder]

The runs folder holds one sub-folder per run, named ic<I>_s<S>_o<O>_l<L>_<N> with
  I = initial profile (2 sine, 1 square), S = scheme (1 linear, 2 MUSCL), O = order, L = limiter id,
  N = mesh (16, 32, 64); each with OUT_0.vtu and the final OUT_*.vtu.
Needs ../../tools/ucns3d_post.py (numpy, matplotlib, vtk).
"""
import glob, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from ucns3d_post import read_vtu

NAMES = {1: "Barth–Jespersen", 2: "Michalak–Ollivier-Gooch", 7: "Venkatakrishnan"}
COL = {1: "C0", 2: "C2", 7: "C3"}


def areas(d):
    P = d["points"]; T = np.array(d["polys"]); x = P[T, 0]; y = P[T, 1]
    return 0.5 * np.abs((x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0]))


def errors(f0, f1):
    a = read_vtu(f0); b = read_vtu(f1); ar = areas(a)
    e = b["cell"]["solution"] - a["cell"]["solution"]; v = b["cell"]["solution"]
    return len(v), np.sum(np.abs(e) * ar) / ar.sum(), np.sqrt(np.sum(e * e * ar) / ar.sum()), np.abs(e).max(), v.min(), v.max()


def last(folder):
    return sorted(glob.glob(os.path.join(folder, "OUT_*.vtu")), key=lambda s: int(s.split("_")[-1][:-4]))[-1]


def table(fn):
    """rows of limiter_study.txt -> dict[(ic, scheme, order, limiter, N)] = (cells, L1, L2, Linf, min, max)"""
    t = {}
    for l in open(fn):
        if l.startswith("#") or not l.strip(): continue
        c = l.split(); t[tuple(int(x) for x in c[:5])] = (int(c[5]),) + tuple(float(x) for x in c[6:11])
    return t


def fig_convergence(t, ic, col, ylabel, out):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.9), sharey=True)
    for ax, o in zip(axs, (2, 3)):
        def line(s, lim, **kw):
            k = [(ic, s, o, lim, N) for N in (16, 32, 64)]
            if all(x in t for x in k):
                ax.loglog([1 / np.sqrt(t[x][0]) for x in k], [t[x][col] for x in k], **kw)
        line(1, 1, color="k", marker="s", ms=4, label="no limiter (linear scheme)")
        for lim in (1, 2, 7):
            line(2, lim, color=COL[lim], marker="o", ms=4, label=f"{NAMES[lim]}, face points ({lim})")
            line(2, lim + 20, color=COL[lim], marker="^", ms=4, ls="--", label=f"{NAMES[lim]}, vertices ({lim + 20})")
        ax.set_title(f"MUSCL, order {o}", fontsize=10); ax.set_xlabel(r"$h = 1/\sqrt{N_{cells}}$"); ax.grid(True, which="both", lw=0.3)
    axs[0].set_ylabel(ylabel); axs[0].legend(fontsize=6.5, loc="lower right")
    fig.tight_layout(); fig.savefig(out + ".png", dpi=200); fig.savefig(out + ".pdf"); print("wrote", out + ".png/.pdf")


def cut(d, y0=0.5, n=1600):
    """cell values along the line y = y0 (piecewise constant)"""
    import matplotlib.tri as mtri
    P = d["points"]; tr = mtri.Triangulation(P[:, 0], P[:, 1], np.array(d["polys"]))
    x = np.linspace(1e-6, 1 - 1e-6, n); i = tr.get_trifinder()(x, np.full(n, y0))
    return x, np.where(i >= 0, d["cell"]["solution"][np.maximum(i, 0)], np.nan)


def fig_cuts(runs, ic, N, out):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(9.2, 6.4), sharex=True, sharey=True)
    ex = None
    for r, o in enumerate((2, 3)):
        for c, (shift, where) in enumerate(((0, "face quadrature points"), (20, "cell vertices"))):
            ax = axs[r, c]
            f0 = os.path.join(runs, f"ic{ic}_s1_o{o}_l1_{N}", "OUT_0.vtu")
            if ex is None and os.path.exists(f0): ex = cut(read_vtu(f0))
            if ex is not None: ax.plot(*ex, color="0.6", lw=2.2, label="exact (initial cell values)")
            d = os.path.join(runs, f"ic{ic}_s1_o{o}_l1_{N}")
            if os.path.isdir(d): ax.plot(*cut(read_vtu(last(d))), color="k", lw=0.7, label="no limiter")
            for lim in (1, 2, 7):
                d = os.path.join(runs, f"ic{ic}_s2_o{o}_l{lim + shift}_{N}")
                if os.path.isdir(d): ax.plot(*cut(read_vtu(last(d))), color=COL[lim], lw=0.9, label=f"{NAMES[lim]} ({lim + shift})")
            ax.set_title(f"MUSCL order {o}, limiter at the {where}", fontsize=9); ax.grid(True, lw=0.3); ax.legend(fontsize=7)
            if r == 1: ax.set_xlabel("x  (along y = 0.5)")
            if c == 0: ax.set_ylabel("u")
    fig.tight_layout(); fig.savefig(out + ".png", dpi=200); fig.savefig(out + ".pdf"); print("wrote", out + ".png/.pdf")


def fig_fields(runs, ic, N, out, vmin, vmax):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    cases = [("no limiter", 1, 1), ("Barth–Jespersen, face points (1)", 2, 1), ("Venkatakrishnan, face points (7)", 2, 7),
             ("initial condition", 0, 0), ("Barth–Jespersen, vertices (21)", 2, 21), ("Venkatakrishnan, vertices (27)", 2, 27)]
    fig, axs = plt.subplots(2, 3, figsize=(9.6, 6.5))
    for ax, (lab, s, lim) in zip(axs.flat, cases):
        d = os.path.join(runs, f"ic{ic}_s{s}_o2_l{lim}_{N}") if s else os.path.join(runs, f"ic{ic}_s1_o2_l1_{N}")
        f = os.path.join(d, "OUT_0.vtu") if not s else last(d)
        g = read_vtu(f); v = g["cell"]["solution"]
        pc = PolyCollection([g["points"][p, :2] for p in g["polys"]], array=v, cmap="RdYlBu_r", edgecolors="face", linewidths=0.2)
        pc.set_clim(vmin, vmax); pc.set_rasterized(True); ax.add_collection(pc)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"{lab}\nmin {v.min():+.3f}, max {v.max():.3f}", fontsize=8)
    fig.subplots_adjust(wspace=0.05, hspace=0.16, right=0.9)
    fig.colorbar(pc, cax=fig.add_axes([0.915, 0.2, 0.014, 0.6]), label="u")
    fig.savefig(out + ".png", dpi=300, bbox_inches="tight"); print("wrote", out + ".png")


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "errors":
        print(*errors(sys.argv[2], sys.argv[3]))
    elif len(sys.argv) >= 2 and sys.argv[1] == "figures":
        import matplotlib; matplotlib.use("Agg")
        runs = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "..", "results", "limiters")
        out = sys.argv[3] if len(sys.argv) > 3 else "."
        t = table(os.path.join(HERE, "limiter_study.txt"))
        fig_convergence(t, 2, 2, r"$L_2$ error, sine wave", os.path.join(out, "limiters_sine_convergence"))
        fig_convergence(t, 1, 1, r"$L_1$ error, square profile", os.path.join(out, "limiters_square_convergence"))
        fig_cuts(runs, 2, 32, os.path.join(out, "limiters_sine_cut"))
        fig_cuts(runs, 1, 64, os.path.join(out, "limiters_square_cut"))
        fig_fields(runs, 1, 64, os.path.join(out, "limiters_square_fields"), -0.1, 1.1)
    else:
        sys.exit(__doc__)
