"""Compare ASPECT's `stefan' mesh deformation plugin with the analytical
solution for a conductive ice shell thickening by basal freezing.

Usage: python3 plot_stefan.py [output-dir ...]
With no arguments, uses output-stefan_ice_shell*/ in this directory.
Writes stefan_ice_shell.png and prints the thickness and heat flux errors.
"""
import glob
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.special import erf

# Parameters, as in stefan_ice_shell.prm
k, rho, cp, L = 2.25, 917.0, 2000.0, 3.34e5
Ts, Tm = 100.0, 273.0
width = 2474.15128368121
year = 365.2425 * 86400.0

kappa = k / (rho * cp)
St = cp * (Tm - Ts) / L
lam = brentq(lambda l: l * np.exp(l * l) * erf(l) - St / np.sqrt(np.pi), 1e-3, 3, xtol=1e-15)


def h_exact(t_yr):
    return 2 * lam * np.sqrt(kappa * t_yr * year)


def q_base_exact(t_yr):
    """Heat flux conducted upward from the base (W/m^2)."""
    return k * (Tm - Ts) * np.exp(-lam**2) / (erf(lam) * np.sqrt(np.pi * kappa * t_yr * year))


def q_top_exact(t_yr):
    return k * (Tm - Ts) / (erf(lam) * np.sqrt(np.pi * kappa * t_yr * year))


def load(d):
    s = np.loadtxt(f"{d}/statistics", comments="#")
    with open(f"{d}/statistics") as f:
        cols = {line.split(":", 1)[1].strip(): int(line[1:].split(":")[0]) - 1
                for line in f if line.startswith("#")}
    t = s[:, cols["Time (years)"]]
    h = s[:, cols["Model domain volume (m^2)"]] / width
    qb = -s[:, [c for n, c in cols.items() if '"bottom"' in n][0]] / width
    qt = s[:, [c for n, c in cols.items() if '"top"' in n][0]] / width
    dt = s[1, cols["Time step size (years)"]]
    ncell = int(s[0, cols["Number of mesh cells"]])
    return t, h, qb, qt, dt, ncell


dirs = sys.argv[1:] or sorted(glob.glob("output-stefan_ice_shell*"))
# skip logs of failed runs and other files
dirs = [d.rstrip("/") for d in dirs if os.path.isfile(os.path.join(d, "statistics"))]

fig, ax = plt.subplots(1, 4, figsize=(20, 4.8), constrained_layout=True)
conv = {}
tt = np.linspace(4e5, 6.4e6, 400)
ax[0].plot(tt / 1e6, h_exact(tt) / 1e3, "k-", lw=3, alpha=0.3, label="analytical")
ax[2].plot(tt / 1e6, q_base_exact(tt) * 1e3, "k-", lw=3, alpha=0.3, label="analytical, base")
ax[2].plot(tt / 1e6, q_top_exact(tt) * 1e3, "k--", lw=3, alpha=0.3, label="analytical, top")

print(f"lambda = {lam:.6f}, St = {St:.4f}, kappa = {kappa:.4e}")
print(f"{'run':40s} {'cells':>6s} {'dt (yr)':>8s} {'h err end (m)':>14s} {'max |h err| (m)':>16s} {'rel':>9s} {'q_base err end':>15s}")
for d in dirs:
    t, h, qb, qt, dt, ncell = load(d)
    he = h_exact(t)
    err = h - he
    tag = d.rstrip("/").replace("output-stefan_ice_shell", "").strip("_") or "default"
    label = f"{tag} ({ncell} cells)"
    method = tag.rsplit("_r", 1)[0]
    conv.setdefault((method, ncell), []).append((dt, abs(err[-1])))
    ax[0].plot(t / 1e6, h / 1e3, label=label)
    ax[1].plot(t / 1e6, err, label=label)
    ax[2].plot(t[1:] / 1e6, qb[1:] * 1e3, lw=0.8)
    qerr = (qb[-1] - q_base_exact(t[-1])) / q_base_exact(t[-1])
    print(f"{d:40s} {ncell:6d} {dt:8g} {err[-1]:14.2f} {np.abs(err).max():16.2f} "
          f"{err[-1] / he[-1]:9.2e} {qerr:15.2e}")

ax[0].set(xlabel="time (Myr)", ylabel="shell thickness h (km)",
          title=r"$h = 2\lambda\sqrt{\kappa t}$, $\lambda$ = %.4f" % lam)
ax[1].set(xlabel="time (Myr)", ylabel="h(ASPECT) - h(analytical) (m)", title="thickness error")
ax[1].axhline(0, color="k", lw=0.5)
ax[2].set(xlabel="time (Myr)", ylabel="heat flux (mW/m$^2$)", title="conductive heat flux")
for (method, ncell), pts in sorted(conv.items()):
    if len(pts) > 1:
        pts = np.array(sorted(pts))
        ax[3].loglog(pts[:, 0], pts[:, 1], "o-", label=f"{method}, {ncell} cells")
dts = np.array([2.5e3, 4e4])
ax[3].loglog(dts, 1.0 * dts / 2.5e3, "k:", lw=1, label="first order")
ax[3].loglog(dts, 0.1 * (dts / 2.5e3)**2, "k--", lw=1, label="second order")
ax[3].set(xlabel="time step (yr)", ylabel="|h error| at 6.4 Myr (m)", title="time step convergence")
for a in ax:
    a.legend(fontsize=6)
fig.savefig("stefan_ice_shell.png", dpi=120)
