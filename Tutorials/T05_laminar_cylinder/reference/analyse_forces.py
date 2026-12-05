#!/usr/bin/env python3
"""Mean drag, lift amplitude and Strouhal number from a UCNS3D FORCE.dat (columns: iteration, time, CL, CD).

usage: python3 analyse_forces.py [FORCE.dat] [figure.png] [--periods 8] [--U 0.2] [--D 1.0]

FORCE.dat holds 2 F / (rho U^2) per unit span, i.e. the coefficients for a reference length of 1.
They are divided here by D, which changes nothing for the D = 1 cylinder of the tutorial.
The last `periods` shedding cycles (between upward zero crossings of CL - mean) are analysed.
"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("force", nargs="?", default=os.path.join(here, "FORCE.dat"))
ap.add_argument("out", nargs="?", default="forces.png")
ap.add_argument("--periods", type=int, default=8)
ap.add_argument("--U", type=float, default=0.2)
ap.add_argument("--D", type=float, default=1.0)
a = ap.parse_args()

d = np.loadtxt(a.force)
t, cl, cd = d[:, 1], d[:, 2] / a.D, d[:, 3] / a.D
ts = t * a.U / a.D                                   # non-dimensional time t U / D

# upward zero crossings of the lift in the second half of the record
h = len(t) // 2
c = cl - cl[h:].mean()
k = np.where((c[:-1] < 0) & (c[1:] >= 0))[0]
tz = t[k] - c[k] * (t[k + 1] - t[k]) / (c[k + 1] - c[k])     # linear interpolation of the crossing time
if len(tz) < 3:
    sys.exit("no periodic lift signal found - run longer")
n = min(a.periods, len(tz) - 1)
t0, t1 = tz[-n - 1], tz[-1]
m = (t >= t0) & (t <= t1)
T = (t1 - t0) / n
St = a.D / (T * a.U)
def tmean(y, x):                                     # time average (trapezoidal rule)
    return np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)) / (x[-1] - x[0])


cdm = tmean(cd[m], t[m]); clm = tmean(cl[m], t[m])
print(f"analysed {n} periods, t = {t0:.1f} to {t1:.1f}  (t U/D = {t0*a.U/a.D:.1f} to {t1*a.U/a.D:.1f})")
print(f"period T            = {T:.3f}   ({T/np.median(np.diff(t)):.0f} time steps)")
print(f"Strouhal number     = {St:.4f}")
print(f"mean CD             = {cdm:.4f}")
print(f"CD amplitude        = {0.5*(cd[m].max()-cd[m].min()):.4f}")
print(f"mean CL             = {clm:.4f}")
print(f"CL amplitude        = {0.5*(cl[m].max()-cl[m].min()):.4f}")
print(f"CL rms              = {np.sqrt(np.mean((cl[m]-clm)**2)):.4f}")

fig, ax = plt.subplots(2, 1, figsize=(7.5, 5.2), sharex=False)
ax[0].plot(ts, cd, "C3", lw=0.9, label="CD"); ax[0].plot(ts, cl, "C0", lw=0.9, label="CL")
ax[0].axvspan(t0 * a.U / a.D, t1 * a.U / a.D, color="0.9", zorder=0)
ax[0].set_ylim(-0.6, 1.8); ax[0].set_xlabel("t U / D"); ax[0].set_ylabel("force coefficient")
ax[0].grid(lw=0.3); ax[0].legend(loc="center left", ncol=2, fontsize=8)
ax[0].set_title("whole run (grey: interval used for the averages)", fontsize=9)
z = ts >= ts[-1] - 5.5 * T * a.U / a.D
ax[1].plot(ts[z], cl[z], "C0", lw=1.1, label="CL")
ax[1].set_xlabel("t U / D"); ax[1].set_ylabel("CL", color="C0"); ax[1].grid(lw=0.3)
b = ax[1].twinx(); b.plot(ts[z], cd[z], "C3", lw=1.1); b.set_ylabel("CD", color="C3")
ax[1].set_title(f"last cycles:  St = {St:.4f},  mean CD = {cdm:.3f},  CL amplitude = {0.5*(cl[m].max()-cl[m].min()):.3f}", fontsize=9)
fig.tight_layout()
fig.savefig(a.out, dpi=160); fig.savefig(os.path.splitext(a.out)[0] + ".pdf")      # PNG for the web page, PDF (vector) for print
print("wrote", a.out, "and the .pdf next to it")
