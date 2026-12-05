#!/usr/bin/env python3
"""
tgv_post.py -- post-processing for the Taylor-Green vortex tutorial (needs numpy, matplotlib, vtk)

  python3 tgv_post.py energy  out_base  label=energy_file [label=energy_file ...]
        kinetic energy and dissipation rate against time (out_base.png and out_base.pdf)
  python3 tgv_post.py numdiss out_base  label=energy_file [...]
        measured dissipation -dK/dt against the resolved viscous part 2 nu * enstrophy
  python3 tgv_post.py slices  out.png   [label=]OUT_a.vtu [label=]OUT_b.vtu ...
        vorticity magnitude on the plane x = pi (one panel per file)
  python3 tgv_post.py iso     out.png   OUT_a.vtu [Q-level]
        off-screen 3D picture: iso-surface of the Q-criterion coloured by velocity magnitude
  python3 tgv_post.py table   label=energy_file [...]
        peak dissipation, its time and K at a few times (plain text)

energy.dat (written by UCNS3D for initial profile 95, subsonic branch):
        time,  K/K0,  -dK/dt,  enstrophy/enstrophy0        (the DG solver writes the first three only)
The hexahedral mesh of the tutorial is a uniform N^3 block, so the cell data are simply sorted
into an (N, N, N) array and differentiated with periodic central differences.
"""
import sys, os
import numpy as np

NU = 1.0 / 1600.0          # viscosity: rho U L / Re with rho = U = L = 1
ENS0 = 3.0 / 8.0           # exact initial enstrophy  <rho |omega|^2 / 2>  of the Taylor-Green vortex
# Reference values for Re = 1600 from the pseudo-spectral DNS (512^3) of
# van Rees, Leonard, Pullin, Koumoutsakos, J. Comput. Phys. 230 (2011) 2794-2805:
DNS_PEAK_T, DNS_PEAK_EPS = 8.98, 0.01293


def load(fn):
    a = np.loadtxt(fn)
    return a[np.isfinite(a).all(axis=1)]


def smooth_rate(t, k):
    """-dK/dt from the K column over windows of about 0.1 time units (the 3rd column is a
    step-to-step difference of a 7-digit number and is noisy when the time step is small)"""
    tt = np.arange(0.05, t[-1] - 0.049, 0.1)
    kk = np.interp(np.r_[tt - 0.05, tt[-1] + 0.05], t, k)
    return tt, -(kk[1:] - kk[:-1]) / 0.1 * 0.125


def pairs(args):
    return [(a.split("=", 1)[0], a.split("=", 1)[1]) for a in args]


def savefig2(fig, base):
    base = os.path.splitext(base)[0]
    fig.savefig(base + ".png", dpi=160, bbox_inches="tight"); fig.savefig(base + ".pdf", bbox_inches="tight")
    print("wrote", base + ".png", base + ".pdf")


def cmd_energy(out, runs):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0))
    for lab, fn in runs:
        a = load(fn); tt, ee = smooth_rate(a[:, 0], a[:, 1])
        ax[0].plot(a[:, 0], a[:, 1], label=lab); ax[1].plot(tt, ee)
    ax[1].plot([DNS_PEAK_T], [DNS_PEAK_EPS], "k*", ms=12, label="DNS peak (van Rees et al. 2011)")
    ax[0].set_xlabel("t"); ax[0].set_ylabel("K / K0"); ax[1].set_xlabel("t"); ax[1].set_ylabel("-dK/dt")
    for x in ax: x.grid(True, lw=0.3)
    ax[0].legend(fontsize=7.5, loc="lower left"); ax[1].legend(fontsize=7.5, loc="lower right")
    ax[0].set_ylim(0, 1.1); ax[1].set_ylim(0, 0.02); fig.tight_layout()
    savefig2(fig, out)


def cmd_numdiss(out, runs):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    for i, (lab, fn) in enumerate(runs):
        a = load(fn); tt, ee = smooth_rate(a[:, 0], a[:, 1]); c = f"C{i}"
        ax.plot(tt, ee, c, label=f"{lab}: -dK/dt")
        if a.shape[1] > 3:
            ax.plot(a[:, 0], 2 * NU * ENS0 * a[:, 3], c + "--", label=f"{lab}: 2ν × enstrophy")
    ax.plot([DNS_PEAK_T], [DNS_PEAK_EPS], "k*", ms=12, label="DNS peak")
    ax.set_xlabel("t"); ax.set_ylabel("dissipation rate"); ax.grid(True, lw=0.3); ax.set_ylim(0, 0.02)
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    savefig2(fig, out)


def cmd_table(runs):
    print(f"# DNS reference (van Rees et al. 2011): peak -dK/dt = {DNS_PEAK_EPS} at t = {DNS_PEAK_T}")
    print("# label  steps  t_end  eps(first step)  peak_eps  t_peak  K/K0(t=5)  K/K0(t=10)  2nu*enstrophy at t_peak")
    for lab, fn in runs:
        a = load(fn); t, k = a[:, 0], a[:, 1]; tt, ee = smooth_rate(t, k); j = ee.argmax()
        ens = 2 * NU * ENS0 * np.interp(tt[j], t, a[:, 3]) if a.shape[1] > 3 else float("nan")
        kk = [np.interp(x, t, k) if t[-1] >= x - 1e-6 else float("nan") for x in (5.0, 10.0)]
        print(f"{lab:14s} {len(t):6d} {t[-1]:7.3f} {a[0, 2]:.4e} {ee[j]:.5f} {tt[j]:5.2f} {kk[0]:.4f} {kk[1]:.4f} {ens:.5f}")


# ------------------------------------------------------------------ fields
def structured(fn):
    """cell data of a uniform N^3 hexahedral mesh -> dict of (N,N,N) arrays indexed [ix, iy, iz], spacing h, time"""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy as v2n
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    cc = vtk.vtkCellCenters(); cc.SetInputData(g); cc.Update(); xc = v2n(cc.GetOutput().GetPoints().GetData())
    n = round(g.GetNumberOfCells() ** (1 / 3)); assert n ** 3 == g.GetNumberOfCells(), "not an N^3 mesh"
    h = 2 * np.pi / n
    idx = np.floor(xc / h).astype(int).clip(0, n - 1)
    cd = g.GetCellData(); out = {}
    for i in range(cd.GetNumberOfArrays()):
        a = np.zeros((n, n, n)); a[idx[:, 0], idx[:, 1], idx[:, 2]] = v2n(cd.GetArray(i)); out[cd.GetArrayName(i)] = a
    fd = g.GetFieldData()
    t = float(v2n(fd.GetArray("TimeValue"))[0]) if fd.GetArray("TimeValue") else float("nan")
    return out, h, t


def grad(f, h):
    return [(np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h) for ax in range(3)]


def derived(d, h):
    """vorticity magnitude, Q-criterion, velocity magnitude"""
    ux, uy, uz = grad(d["u"], h); vx, vy, vz = grad(d["v"], h); wx, wy, wz = grad(d["w"], h)
    om = np.sqrt((wy - vz) ** 2 + (uz - wx) ** 2 + (vx - uy) ** 2)
    q = -0.5 * (ux ** 2 + vy ** 2 + wz ** 2) - (uy * vx + uz * wx + vz * wy)
    return om, q, np.sqrt(d["u"] ** 2 + d["v"] ** 2 + d["w"] ** 2)


SLICE_DPI = 220       # resolution of the slice picture (4 panels: about 2900 pixels wide)
ISO_SCALE = 3         # the 3D picture is rendered at 900 x 800 pixels times this factor


def cmd_slices(out, files):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    n = len(files); fig, ax = plt.subplots(1, n, figsize=(3.3 * n, 3.6), squeeze=False)
    for a, fn in zip(ax[0], files):
        lab = ""
        if "=" in fn and not os.path.exists(fn): lab, fn = fn.split("=", 1); lab += ",  "
        d, h, t = structured(fn); om, q, vm = derived(d, h); N = om.shape[0]
        im = a.imshow(om[N // 2].T, origin="lower", extent=[0, 2 * np.pi] * 2, cmap="inferno", interpolation="nearest")
        a.set_title(f"{lab}t = {t:.2f},  max |ω| = {om.max():.1f}", fontsize=8.5); a.set_xlabel("y"); a.set_ylabel("z")
        fig.colorbar(im, ax=a, shrink=0.75, pad=0.03)
    fig.tight_layout(); fig.savefig(out, dpi=SLICE_DPI, bbox_inches="tight", pil_kwargs={"optimize": True}); print("wrote", out)


def cmd_iso(out, fn, level=None):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk as n2v
    vtk.vtkObject.GlobalWarningDisplayOff()
    d, h, t = structured(fn); om, q, vm = derived(d, h); N = q.shape[0]
    level = 0.5 if level is None else float(level); S = ISO_SCALE
    img = vtk.vtkImageData(); img.SetDimensions(N, N, N); img.SetSpacing(h, h, h); img.SetOrigin(h / 2, h / 2, h / 2)
    for name, a in (("Q", q), ("velmag", vm)):
        arr = n2v(np.ascontiguousarray(a.transpose(2, 1, 0)).ravel(), deep=True); arr.SetName(name); img.GetPointData().AddArray(arr)
    img.GetPointData().SetActiveScalars("Q")
    c = vtk.vtkContourFilter(); c.SetInputData(img); c.SetValue(0, level); c.Update()
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(c.GetOutputPort()); m.SetScalarModeToUsePointFieldData()
    m.SelectColorArray("velmag"); m.SetScalarRange(0.0, 1.0)
    lut = vtk.vtkLookupTable(); lut.SetHueRange(0.667, 0.0); lut.Build(); m.SetLookupTable(lut)
    a = vtk.vtkActor(); a.SetMapper(m)
    ol = vtk.vtkOutlineSource(); ol.SetBounds(0, 2 * np.pi, 0, 2 * np.pi, 0, 2 * np.pi)
    om_ = vtk.vtkPolyDataMapper(); om_.SetInputConnection(ol.GetOutputPort()); oa = vtk.vtkActor(); oa.SetMapper(om_)
    oa.GetProperty().SetColor(0, 0, 0); oa.GetProperty().SetLineWidth(S)
    bar = vtk.vtkScalarBarActor(); bar.SetLookupTable(lut); bar.SetTitle("velocity"); bar.SetNumberOfLabels(3); bar.UnconstrainedFontSizeOn()
    for tp in (bar.GetTitleTextProperty(), bar.GetLabelTextProperty()): tp.SetFontSize(18 * S); tp.ShadowOff(); tp.ItalicOff(); tp.BoldOff()
    bar.SetWidth(0.07); bar.SetHeight(0.4); bar.SetPosition(0.9, 0.3)
    bar.GetTitleTextProperty().SetColor(0, 0, 0); bar.GetLabelTextProperty().SetColor(0, 0, 0)
    txt = vtk.vtkTextActor(); txt.SetInput(f"Q = {level:g},  t = {t:.2f}"); txt.GetTextProperty().SetColor(0, 0, 0)
    txt.GetTextProperty().SetFontSize(22 * S); txt.SetPosition(15 * S, 15 * S)
    r = vtk.vtkRenderer(); r.SetBackground(1, 1, 1)
    for x in (a, oa): r.AddActor(x)
    r.AddViewProp(bar); r.AddViewProp(txt)
    w = vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.AddRenderer(r); w.SetSize(900 * S, 800 * S)
    cam = r.GetActiveCamera(); cam.SetPosition(17, -13, 11); cam.SetFocalPoint(np.pi, np.pi, np.pi); cam.SetViewUp(0, 0, 1)
    r.ResetCamera(); cam.Zoom(1.0); w.Render()
    f = vtk.vtkWindowToImageFilter(); f.SetInput(w); f.Update()
    p = vtk.vtkPNGWriter(); p.SetFileName(out); p.SetInputConnection(f.GetOutputPort()); p.Write()
    try:                                   # smaller file, same pixels
        from PIL import Image; Image.open(out).save(out, optimize=True)
    except ImportError: pass
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    c = sys.argv[1]
    if c == "energy": cmd_energy(sys.argv[2], pairs(sys.argv[3:]))
    elif c == "numdiss": cmd_numdiss(sys.argv[2], pairs(sys.argv[3:]))
    elif c == "table": cmd_table(pairs(sys.argv[2:]))
    elif c == "slices": cmd_slices(sys.argv[2], sys.argv[3:])
    elif c == "iso": cmd_iso(sys.argv[2], *sys.argv[3:5])
    else: sys.exit(__doc__)
