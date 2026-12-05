#!/usr/bin/env python3
"""
plot_results.py -- post-processing of the ONERA M6 tutorial run.

    python3 plot_results.py RUN_DIRECTORY [output_directory]

Reads   residual.dat, FORCE.dat, the last SURF_*.vtu and the grid (GRID.*) of the run directory.
Writes  convergence.png/.pdf    residuals and force coefficients against the iteration number
        cp_surface.png          pressure coefficient on the upper and lower side of the wing (plan view)
        cp_sections.png/.pdf    -Cp against x/c at six span stations
        yplus.png               y+ of the first cell centre on the wall
        cp_section_*.dat, forces_final.txt, yplus_summary.txt   the numbers behind the figures

Experimental points (Schmitt & Charpin, AGARD AR-138) are drawn if the files cp1u.ex ... cp6l.ex of
the NASA NPARC validation archive are found in the folder "exp" next to this script
(columns: x/c, -Cp).  They are not distributed with the tutorial.
"""
import sys, os, glob
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from ucns3d_post import read_native

run = sys.argv[1] if len(sys.argv) > 1 else "../case"
out = sys.argv[2] if len(sys.argv) > 2 else "."

# ---- case data (must agree with UCNS3D.DAT and m6.geo)
MACH, GAMMA, RE, LREF = 0.8395, 1.4, 11.72e6, 0.64607
SREF = 0.7532                                   # reference area of the half wing [m2]
B_SPAN, C_ROOT, TAPER, TAN_LE = 1.1963, 0.8059, 0.5625, np.tan(np.radians(30.0))
P_INF, Q_INF = 1.0 / GAMMA, 0.5 * MACH ** 2     # rho = 1, speed of sound = 1
ETAS = [0.20, 0.44, 0.65, 0.80, 0.90, 0.95]


def save(fig, name, pdf=True):
    # line plots: 160 dpi PNG + vector PDF; surface maps (PNG only): 300 dpi, about 2700 pixels wide
    fig.savefig(os.path.join(out, name + ".png"), dpi=160 if pdf else 300, bbox_inches="tight", pil_kwargs={"optimize": True})
    if pdf: fig.savefig(os.path.join(out, name + ".pdf"), bbox_inches="tight")
    plt.close(fig); print("wrote", name)


# ------------------------------------------------------------------ convergence
F = np.loadtxt(os.path.join(run, "FORCE.dat")); R = np.loadtxt(os.path.join(run, "residual.dat"))
cl, cd = F[:, 2] / SREF, F[:, 3] / SREF         # FORCE.dat holds 2 F / (rho U^2): divide by the reference area
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
for k, nm in enumerate(["ρ", "ρu", "ρv", "ρw", "ρE", "SA ν̃"]):
    if R.shape[1] > k + 1: ax[0].semilogy(R[:, 0], R[:, k + 1], label=nm, lw=1)
ax[0].set_xlabel("iteration"); ax[0].set_ylabel("residual / first residual"); ax[0].legend(fontsize=8, ncol=2); ax[0].grid(True, which="both", lw=0.3)
n0 = max(1, len(F) // 10)
ax[1].plot(F[:, 0], cl, lw=1); ax[1].set_xlabel("iteration"); ax[1].set_ylabel("CL"); ax[1].grid(True, lw=0.3)
ax[1].set_ylim(cl[n0:].min() - 0.01, cl[n0:].max() + 0.01)
ax[2].plot(F[:, 0], cd, lw=1); ax[2].set_xlabel("iteration"); ax[2].set_ylabel("CD"); ax[2].grid(True, lw=0.3)
ax[2].set_ylim(max(0.0, cd[n0:].min() - 0.002), min(cd[n0:].max() + 0.002, 0.06))
fig.tight_layout(); save(fig, "convergence")
last = F[:, 0] >= F[-1, 0] - 0.1 * (F[-1, 0] - F[0, 0])       # last 10 % of the iterations
with open(os.path.join(out, "forces_final.txt"), "w") as f:
    f.write(f"# reference area {SREF} m2; FORCE.dat columns 3 and 4 divided by it\n")
    f.write(f"iterations {int(F[-1, 0])}\nCL last {cl[-1]:.5f}   mean of last 10% {cl[last].mean():.5f}   min/max of last 10% {cl[last].min():.5f} {cl[last].max():.5f}\n")
    f.write(f"CD last {cd[-1]:.5f}   mean of last 10% {cd[last].mean():.5f}   min/max of last 10% {cd[last].min():.5f} {cd[last].max():.5f}\n")
    f.write("residual / first residual at the end: " + " ".join(f"{v:.3e}" for v in R[-1, 1:]) + "\n")
print(open(os.path.join(out, "forces_final.txt")).read())

# ------------------------------------------------------------------ surface solution
fn = sorted(glob.glob(os.path.join(run, "SURF_*.vtu")), key=lambda s: int(s.split("_")[-1].split(".")[0]))[-1]
print("surface file", fn)
r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
pts = v2n(g.GetPoints().GetData()).astype(float)
ca = g.GetCells(); conn = v2n(ca.GetConnectivityArray()); off = v2n(ca.GetOffsetsArray())
polys = [conn[off[i]:off[i + 1]] for i in range(len(off) - 1)]
cdat = g.GetCellData(); S = {cdat.GetArrayName(i): v2n(cdat.GetArray(i)) for i in range(cdat.GetNumberOfArrays())}
cp = (S["pressure"] - P_INF) / Q_INF
cen = np.array([pts[p].mean(0) for p in polys])
nrm = np.array([np.cross(pts[p[1]] - pts[p[0]], pts[p[2]] - pts[p[0]]) for p in polys])
nrm /= np.linalg.norm(nrm, axis=1)[:, None]
flat_tip = np.abs(nrm[:, 1]) > 0.9
upper = (cen[:, 2] > 0) & ~flat_tip; lower = (cen[:, 2] < 0) & ~flat_tip

fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.2), sharey=True)
for a, m, ttl in ((axs[0], upper, "upper side"), (axs[1], lower, "lower side")):
    pc = PolyCollection([pts[polys[i]][:, [1, 0]] for i in np.where(m)[0]], array=cp[m], cmap="turbo", edgecolors="face", linewidths=0.1)
    pc.set_clim(-1.2, 0.6); a.add_collection(pc)
    a.set_xlim(-0.02, 1.22); a.set_ylim(1.17, -0.03); a.set_aspect("equal"); a.set_xlabel("y [m]"); a.set_title("Cp, " + ttl)
    for e in ETAS: a.plot([e * B_SPAN] * 2, [e * B_SPAN * TAN_LE, e * B_SPAN * TAN_LE + C_ROOT * (1 - (1 - TAPER) * e)], "k:", lw=0.6)
axs[0].set_ylabel("x [m]  (flow from top to bottom)")
fig.colorbar(pc, ax=axs, shrink=0.8, label="Cp")
save(fig, "cp_surface", pdf=False)

# ------------------------------------------------------------------ Cp sections
def section(eta):
    """cut the surface with the plane y = eta*b; returns x/c, z/c, Cp of the cut segments (mid-points)"""
    y = eta * B_SPAN
    pl = vtk.vtkPlane(); pl.SetOrigin(0, y, 0); pl.SetNormal(0, 1, 0)
    c = vtk.vtkCutter(); c.SetCutFunction(pl); c.SetInputData(g); c.Update(); o = c.GetOutput()
    P = v2n(o.GetPoints().GetData()); L = v2n(o.GetLines().GetConnectivityArray()).reshape(-1, 2)
    p = v2n(o.GetCellData().GetArray("pressure"))
    mid = 0.5 * (P[L[:, 0]] + P[L[:, 1]])
    chord = C_ROOT * (1 - (1 - TAPER) * eta); xle = y * TAN_LE
    return (mid[:, 0] - xle) / chord, mid[:, 2] / chord, (p - P_INF) / Q_INF


def experiment(k, side):
    fn = os.path.join(here, "exp", f"cp{k}{side}.ex")
    if not os.path.exists(fn): return None
    d = np.loadtxt(fn); return d[:, 0], d[:, 1]            # x/c, -Cp


fig, axs = plt.subplots(2, 3, figsize=(13, 7.4), sharex=True, sharey=True)
have_exp = False
for k, (eta, a) in enumerate(zip(ETAS, axs.ravel())):
    x, z, c = section(eta)
    for m, col, nm in ((z > 0, "C3", "upper"), (z <= 0, "C0", "lower")):
        o = np.argsort(x[m]); a.plot(x[m][o], -c[m][o], "-", color=col, lw=1.2, label=f"UCNS3D, {nm} side")
        e = experiment(k + 1, nm[0])
        if e is not None:
            have_exp = True
            a.plot(e[0], e[1], "o" if nm == "upper" else "s", mfc="none", color="k", ms=4, label=f"experiment, {nm} side")
    o = np.argsort(x)
    np.savetxt(os.path.join(out, f"cp_section_{int(round(eta * 100)):02d}.dat"), np.c_[x, z, c][o], fmt="%.6f",
               header=f"eta = y/b = {eta}:  x/c  z/c  Cp   (z/c > 0 upper side)")
    a.set_title(f"y/b = {eta:.2f}"); a.grid(True, lw=0.3); a.set_xlim(-0.02, 1.02)
for a in axs[1]: a.set_xlabel("x/c")
for a in axs[:, 0]: a.set_ylabel("−Cp")
axs[0, 0].set_ylim(-0.9, 1.5); axs[0, 0].legend(fontsize=8)
fig.tight_layout(); save(fig, "cp_sections")
print("experimental points drawn:", have_exp)

# ------------------------------------------------------------------ y+ of the first cell centre
if "ssx" in S:
    sys.path.insert(0, os.path.join(here, "..", "mesh"))
    from check_mesh import wall_heights
    X, C, B = read_native(run)
    fc, h = wall_heights(X, C, B)
    from scipy.spatial import cKDTree
    d, j = cKDTree(fc).query(cen)
    h = h[j]
    cf = np.sqrt(S["ssx"] ** 2 + S["ssy"] ** 2 + S["ssz"] ** 2)       # |wall shear stress| / (0.5 rho_inf U_inf^2)
    # y+ = y u_tau / nu_wall with y = h/2, tau_w = cf q_inf, viscosity taken constant (free-stream value)
    yp = 0.5 * h * np.sqrt(0.5 * cf * S["density"]) * RE / LREF
    w = ~flat_tip
    txt = (f"first cell height: median {np.median(h):.2e} m\n"
           f"y+ of the first cell centre (wing without the flat tip, {w.sum()} faces): mean {yp[w].mean():.2f}  median {np.median(yp[w]):.2f}  "
           f"95% below {np.percentile(yp[w], 95):.2f}  max {yp[w].max():.2f}\n"
           f"skin friction coefficient |cf|: mean {cf[w].mean():.5f}\n")
    open(os.path.join(out, "yplus_summary.txt"), "w").write(txt); print(txt)
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.2), sharey=True)
    for a, m, ttl in ((axs[0], upper, "upper side"), (axs[1], lower, "lower side")):
        pc = PolyCollection([pts[polys[i]][:, [1, 0]] for i in np.where(m)[0]], array=yp[m], cmap="viridis", edgecolors="face", linewidths=0.1)
        pc.set_clim(0, np.ceil(np.percentile(yp[w], 99))); a.add_collection(pc)
        a.set_xlim(-0.02, 1.22); a.set_ylim(1.17, -0.03); a.set_aspect("equal"); a.set_xlabel("y [m]"); a.set_title("y+ of the first cell centre, " + ttl)
    axs[0].set_ylabel("x [m]")
    fig.colorbar(pc, ax=axs, shrink=0.8, label="y+")
    save(fig, "yplus", pdf=False)
