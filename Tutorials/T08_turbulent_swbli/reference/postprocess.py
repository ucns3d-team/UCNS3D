#!/usr/bin/env python3
"""
Tutorial 8 post-processing: compression ramp, wall distributions and pictures.

    python3 postprocess.py RUN_DIR [--alpha 20] [--L 2.4] [--out OUT_DIR] [--tag name] [--cfscale 1]

RUN_DIR must hold GRID.*, UCNS3D.DAT, residual.dat and the last OUT_*.vtu / SURF_*.vtu.
Writes   wall_<tag>.dat      x, s, p/p_inf, cf, y+ (one row per wall face)
         profile_<tag>.dat   boundary-layer profile at the reference station x = L - 0.1 m
         summary_<tag>.txt   boundary-layer thickness, separation / reattachment, pressure levels
         and the PNG figures used in the README.
Needs numpy, scipy, matplotlib, vtk and ../../tools/ucns3d_post.py.
"""
import argparse, glob, os, sys, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
import ucns3d_post as up

GAM, RGAS = 1.4, 287.0528740
trapz = lambda f, x: float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))


def save(fig, base):
    """line plots are written twice: vector PDF (for the LaTeX guide) and PNG (for README.md)"""
    fig.savefig(base + ".pdf"); fig.savefig(base + ".png", dpi=160); plt.close(fig); print("wrote", base + ".pdf/.png")


def oblique_shock(M, theta_deg, g=GAM):
    """weak-solution shock angle [deg], pressure ratio and downstream Mach number"""
    from scipy.optimize import brentq
    t = math.radians(theta_deg)
    f = lambda b: 2 / math.tan(b) * (M * M * math.sin(b) ** 2 - 1) / (M * M * (g + math.cos(2 * b)) + 2) - math.tan(t)
    b = brentq(f, math.asin(1 / M) + 1e-6, math.radians(60))
    mn = M * math.sin(b)
    pr = 1 + 2 * g / (g + 1) * (mn * mn - 1)
    mn2 = math.sqrt((1 + 0.5 * (g - 1) * mn * mn) / (g * mn * mn - 0.5 * (g - 1)))
    return math.degrees(b), pr, mn2 / math.sin(b - t)


def last(run, pat):
    f = glob.glob(os.path.join(run, pat))
    f = [x for x in f if os.path.basename(x).split("_")[1].split(".")[0].isdigit()]
    return max(f, key=lambda x: int(os.path.basename(x).split("_")[1].split(".")[0]))


def freestream(run):
    L = open(os.path.join(run, "UCNS3D.DAT")).read().split("\n")
    rho, u, v, w, p = [float(x) for x in L[17].split()[:5]]
    g, pr, re, cl = [float(x) for x in L[23].split()[:4]]
    return dict(rho=rho, u=u, p=p, T=p / (rho * RGAS), mu=rho * u * cl / re, M=u / math.sqrt(g * p / rho))


def sutherland(T, fs):
    s = 110.0
    return fs["mu"] * (T / fs["T"]) ** 1.5 * (fs["T"] + s) / (T + s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run"); ap.add_argument("--alpha", type=float, default=20.0); ap.add_argument("--L", type=float, default=2.4)
    ap.add_argument("--out", default="."); ap.add_argument("--tag", default=None); ap.add_argument("--delta0", type=float, default=None)
    ap.add_argument("--nofig", action="store_true")
    ap.add_argument("--cfscale", type=float, default=1.0, help="factor applied to ssx, ssy (see the README, WENO restart)")
    a = ap.parse_args()
    tag = a.tag or f"{a.alpha:g}"
    os.makedirs(a.out, exist_ok=True)
    fs = freestream(a.run); q = 0.5 * fs["rho"] * fs["u"] ** 2
    al = math.radians(a.alpha); tx, ty = math.cos(al), math.sin(al)
    beta, pr_inv, m2 = oblique_shock(fs["M"], a.alpha)

    # ---------------------------------------------------------------- volume solution
    fo = last(a.run, "OUT_*.vtu"); d = up.read_vtu(fo); c = d["cell"]
    print("volume file", fo, "variables:", ", ".join(c))
    xc = up.cell_centres(d)[:, :2]
    rho = up.get_var(d, "density"); u = up.get_var(d, "u"); v = up.get_var(d, "v"); p = up.get_var(d, "pressure")
    T = p / (rho * RGAS); mach = np.hypot(u, v) / np.sqrt(GAM * p / rho)

    # ---------------------------------------------------------------- wall (surface file)
    fsu = last(a.run, "SURF_*.vtu"); s = up.read_vtu(fsu); sc = s["cell"]
    print("surface file", fsu, "variables:", ", ".join(sc))
    xs = np.array([s["points"][pp].mean(0) for pp in s["polys"]])[:, :2]
    o = np.argsort(xs[:, 0]); xs = xs[o]
    pw = up.get_var(s, "pressure")[o]; ssx = a.cfscale * up.get_var(s, "ssx")[o]; ssy = a.cfscale * up.get_var(s, "ssy")[o]
    rw = up.get_var(s, "density")[o]
    onramp = xs[:, 0] > a.L
    cf = np.where(onramp, ssx * tx + ssy * ty, ssx)          # wall shear along the surface / q_inf
    sarc = np.where(onramp, (xs[:, 0] - a.L) / tx, xs[:, 0] - a.L)   # distance along the surface from the corner
    # y+ of the first cell centre: wall distance of the nearest cell centre
    from scipy.spatial import cKDTree
    _, idx = cKDTree(xc).query(xs)
    dn = np.where(onramp, (xc[idx, 1] - xs[:, 1]) * tx - (xc[idx, 0] - xs[:, 0]) * ty, xc[idx, 1] - xs[:, 1])
    Tw = pw / (rw * RGAS); muw = sutherland(Tw, fs)
    utau = np.sqrt(np.abs(cf) * q / rw); yplus = rw * utau * dn / muw
    np.savetxt(os.path.join(a.out, f"wall_{tag}.dat"), np.c_[xs[:, 0], sarc, pw / fs["p"], cf, yplus, Tw],
               header=f"alpha={a.alpha} deg, L={a.L} m; columns: x[m]  s[m] (along the surface from the corner)  p/p_inf  cf  y+  T_wallcell[K]", fmt="%.8e")

    # ---------------------------------------------------------------- boundary layer at the reference station
    xref = a.L - 0.1
    col = np.abs(xc[:, 0] - xc[np.argmin(np.abs(xc[:, 0] - xref)), 0]) < 1e-9
    yy = xc[col, 1]; oo = np.argsort(yy); yy = yy[oo]
    uu = u[col][oo]; rr = rho[col][oo]; TT = T[col][oo]
    ue = uu[yy < 0.1].max(); i99 = np.argmax(uu >= 0.99 * ue)
    d99 = np.interp(0.99 * ue, uu[i99 - 1:i99 + 1], yy[i99 - 1:i99 + 1])
    m = yy <= 1.5 * d99; re_ = rr[np.argmin(np.abs(yy - 1.5 * d99))]
    f = rr[m] * uu[m] / (re_ * ue)
    dstar = trapz(1 - f, yy[m]) + (1 - f[0]) * yy[0]; theta = trapz(f * (1 - uu[m] / ue), yy[m])
    iref = np.argmin(np.abs(xs[:, 0] - xref))
    np.savetxt(os.path.join(a.out, f"profile_{tag}.dat"), np.c_[yy, uu, rr, TT],
               header=f"profile at x={xc[col, 0][0]:.5f} m; columns: y[m] u[m/s] density[kg/m3] T[K]", fmt="%.8e")
    d0 = a.delta0 or d99

    # ---------------------------------------------------------------- separation / reattachment
    near = (xs[:, 0] > a.L - 0.2) & (xs[:, 0] < xs[:, 0].max() - 0.003)
    sn = sarc[near]; cn = cf[near]; zc = []
    for i in range(len(sn) - 1):
        if cn[i] * cn[i + 1] < 0:
            zc.append((sn[i] - cn[i] * (sn[i + 1] - sn[i]) / (cn[i + 1] - cn[i]), "separation" if cn[i] > 0 else "reattachment"))
    lines = [f"case alpha = {a.alpha:g} deg, plate length L = {a.L:g} m, files {os.path.basename(fo)} / {os.path.basename(fsu)}",
             f"free stream: M = {fs['M']:.4f}, T = {fs['T']:.2f} K, p = {fs['p']:.1f} Pa, rho = {fs['rho']:.5f} kg/m3, U = {fs['u']:.2f} m/s, mu = {fs['mu']:.4e} Pa s, Re/m = {fs['rho'] * fs['u'] / fs['mu']:.4e}",
             f"inviscid oblique shock: shock angle = {beta:.2f} deg, p2/p1 = {pr_inv:.4f}, M2 = {m2:.4f}",
             f"reference station x = {xc[col, 0][0]:.4f} m (s = {xc[col, 0][0] - a.L:.4f} m): delta99 = {d99 * 1e3:.3f} mm, delta* = {dstar * 1e3:.3f} mm, theta = {theta * 1e3:.3f} mm, "
             f"Re_theta = {fs['rho'] * fs['u'] * theta / fs['mu']:.4e}, cf = {cf[iref]:.5e}, p_wall/p_inf = {pw[iref] / fs['p']:.4f}, T_wall cell = {Tw[iref]:.1f} K",
             f"y+ of the first cell centre: max {yplus[xs[:, 0] > 0.01].max():.3f}, mean {yplus.mean():.3f}; at reference station {yplus[iref]:.3f}",
             f"wall pressure: max p/p_inf = {(pw / fs['p']).max():.4f}, at the last 5 mm of the ramp = {(pw / fs['p'])[xs[:, 0] > xs[:, 0].max() - 0.005].mean():.4f}",
             f"minimum cf near the corner = {cn.min():.5e} at s = {sn[np.argmin(cn)] * 1e3:.2f} mm"]
    if zc:
        for z, name in zc: lines.append(f"{name} at s = {z * 1e3:.2f} mm  (s/delta0 = {z / d0:.3f}, delta0 = {d0 * 1e3:.2f} mm)")
        if len(zc) >= 2: lines.append(f"separation length = {(zc[-1][0] - zc[0][0]) * 1e3:.2f} mm  ({(zc[-1][0] - zc[0][0]) / d0:.3f} delta0)")
    else:
        lines.append("no sign change of cf near the corner: the boundary layer stays attached")
    # upstream influence: first point where the wall pressure exceeds the undisturbed level by 5 %
    iu = np.argmax((pw / pw[iref] > 1.05) & (xs[:, 0] > xref))
    lines.append(f"upstream influence (p_wall 5 % above the undisturbed value) starts at s = {sarc[iu] * 1e3:.2f} mm (s/delta0 = {sarc[iu] / d0:.3f})")
    open(os.path.join(a.out, f"summary_{tag}.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
    if a.nofig: return

    # ---------------------------------------------------------------- figures
    X0, X1 = a.L - 0.12, xs[:, 0].max(); Y1 = 0.20
    dd = dict(d); dd["points"] = d["points"].copy()
    kw = dict(xlim=(X0, X1), ylim=(0, Y1), figsize=(8.0, 5.0))
    up.contour(dd, mach, os.path.join(a.out, f"mach_{tag}.png"), lines=0, cmap="turbo", label="Mach number", vmin=0, vmax=fs["M"], **kw)
    up.contour(dd, p / fs["p"], os.path.join(a.out, f"pressure_{tag}.png"), lines=21, cmap="viridis", label="p / p∞", **kw)
    sch = up.schlieren(dd, rho)
    up.contour(dd, sch, os.path.join(a.out, f"schlieren_{tag}.png"), cmap="gray", label=None, cbar=False, **kw)

    # close-up of the corner: streamwise velocity and the u = 0 line (edge of the reversed flow)
    import matplotlib.tri as mtri
    from matplotlib.collections import PolyCollection
    s0, s1 = (zc[0][0], zc[-1][0]) if len(zc) >= 2 else (-d0, d0)
    bx = (a.L + s0 - 0.5 * d0, a.L + s1 * tx + 0.5 * d0); by = (0, max(0.3 * d0, 1.25 * (s1 * ty + 0.004)))
    fig, ax = plt.subplots(figsize=(8.0, 4.3))
    sel = [i for i, pp in enumerate(d["polys"]) if bx[0] - 0.01 < xc[i, 0] < bx[1] + 0.01 and xc[i, 1] < by[1] + 0.01]
    pc = PolyCollection([d["points"][d["polys"][i], :2] for i in sel], array=u[sel] / fs["u"], cmap="RdBu_r", edgecolors="face", linewidths=0.1)
    pc.set_clim(-0.3, 0.3); ax.add_collection(pc); fig.colorbar(pc, ax=ax, label="u / U∞ (colour range limited to ±0.3)", shrink=0.8, pad=0.02)
    tri, _ = up.triangles(d); un = up.to_points(d, u)
    ax.tricontour(mtri.Triangulation(d["points"][:, 0], d["points"][:, 1], tri), un, levels=[0.0], colors="k", linewidths=1.2)
    ax.set_xlim(*bx); ax.set_ylim(*by); ax.set_aspect("auto"); ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.set_title("corner close-up (axes not to scale): black line = zero streamwise velocity", fontsize=9)
    fig.savefig(os.path.join(a.out, f"bubble_{tag}.png"), dpi=400, bbox_inches="tight", pil_kwargs={"optimize": True}); plt.close(fig)

    # incoming boundary layer in wall units (van Driest transformed velocity) against the log law
    rw0, Tw0 = rr[0], TT[0]; ut = math.sqrt(abs(cf[iref]) * q / rw0); muw0 = sutherland(Tw0, fs)
    uvd = np.concatenate([[uu[0] * 1.0], uu[0] + np.cumsum(np.sqrt(0.5 * (rr[1:] + rr[:-1]) / rw0) * np.diff(uu))])
    yp = yy * ut * rw0 / muw0; mm = yy < 1.3 * d99
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    ax.semilogx(yp[mm], uvd[mm] / ut, "b-", lw=1.4, label="UCNS3D (van Driest transformed)")
    ypl = np.logspace(1.3, 3.5, 20); ax.semilogx(ypl, np.log(ypl) / 0.41 + 5.0, "k--", lw=1.0, label="log law, κ = 0.41, C = 5.0")
    ypv = np.logspace(-0.5, 1.1, 20); ax.semilogx(ypv, ypv, "k:", lw=1.0, label="u+ = y+")
    ax.set_xlabel("y+"); ax.set_ylabel("u+ (van Driest)"); ax.set_ylim(0, 35); ax.grid(lw=0.3, which="both"); ax.legend(fontsize=8)
    ax.set_title(f"boundary layer at x = {xc[col, 0][0]:.3f} m", fontsize=9)
    fig.tight_layout(); save(fig, os.path.join(a.out, f"profile_{tag}"))

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    ax[0].plot(sarc / d0, pw / fs["p"], "b-", lw=1.4, label="UCNS3D, Spalart–Allmaras")
    ax[0].plot([-6, 0, 0, 8], [1, 1, pr_inv, pr_inv], "k--", lw=1.0, label=f"inviscid oblique shock ({pr_inv:.3f})")
    ax[0].set_ylabel("p_wall / p∞"); ax[0].legend(fontsize=8, loc="lower right")
    ax[1].plot(sarc / d0, cf * 1e3, "b-", lw=1.4); ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set_ylabel("cf × 10³"); ax[1].set_ylim(min(-1.0, cf.min() * 1.2e3), 2.5)
    for z, name in zc: ax[1].axvline(z / d0, color="r", lw=0.7, ls=":")
    for x_ in ax: x_.set_xlim(-4.5, sarc.max() / d0); x_.set_xlabel("s / δ0  (distance along the surface from the corner)"); x_.grid(lw=0.3)
    fig.tight_layout(); save(fig, os.path.join(a.out, f"wall_{tag}"))

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
    ax[0].plot(xs[:, 0], cf * 1e3, "b-"); ax[0].set_ylim(-0.5, 4); ax[0].set_xlabel("x [m]"); ax[0].set_ylabel("cf × 10³"); ax[0].grid(lw=0.3)
    ax[0].set_title("skin friction along the whole wall", fontsize=9)
    ax[1].semilogy(xs[:, 0], np.maximum(yplus, 1e-4), "b-"); ax[1].set_xlabel("x [m]"); ax[1].set_ylabel("y+ of the first cell centre"); ax[1].grid(lw=0.3, which="both")
    fig.tight_layout(); save(fig, os.path.join(a.out, f"plate_{tag}"))

    r = np.loadtxt(os.path.join(a.run, "residual.dat"))
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    lab = ["density", "x-momentum", "y-momentum", "energy", "SA variable"]
    for k in range(2, r.shape[1]): ax.semilogy(r[:, 0], np.abs(r[:, k]), lw=1.0, label=lab[k - 2] if k - 2 < len(lab) else f"col {k}")
    ax.set_xlabel("iteration"); ax.set_ylabel("normalised residual"); ax.grid(lw=0.3, which="both"); ax.legend(fontsize=8)
    fig.tight_layout(); save(fig, os.path.join(a.out, f"residual_{tag}"))


if __name__ == "__main__":
    main()
