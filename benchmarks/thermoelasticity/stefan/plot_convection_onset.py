"""Plot the onset of convection in a thickening ice shell
(stefan_convection_onset.prm): shell thickness compared with the conductive
Stefan solution, Rayleigh number, RMS velocity and heat fluxes.

Usage: python3 plot_convection_onset.py [output-dir]
Writes stefan_convection_onset.png.
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.special import erf

# Parameters, as in stefan_convection_onset.prm
k, rho, cp, L = 2.25, 917.0, 2000.0, 3.34e5
Ts, Tm = 100.0, 273.0
g, alpha, eta = 1.3, 1e-4, 1e17
width = 44600.0
year = 365.2425 * 86400.0

kappa = k / (rho * cp)
St = cp * (Tm - Ts) / L
lam = brentq(lambda l: l * np.exp(l * l) * erf(l) - St / np.sqrt(np.pi), 1e-3, 3, xtol=1e-15)
Ra_cr = 27 * np.pi**4 / 4


def rayleigh(h):
    return rho * g * alpha * (Tm - Ts) * h**3 / (kappa * eta)


def h_conductive(t_yr):
    return 2 * lam * np.sqrt(kappa * t_yr * year)


d = sys.argv[1] if len(sys.argv) > 1 else "output-stefan_convection_onset"
with open(f"{d}/statistics") as f:
    cols = {line.split(":", 1)[1].strip(): int(line[1:].split(":")[0]) - 1
            for line in f if line.startswith("#")}


def to_float(token):
    try:
        return float(token)
    except ValueError:
        return np.nan  # e.g. the name of a visualization file


with open(f"{d}/statistics") as f:
    rows = [[to_float(x) for x in line.split()] for line in f if not line.startswith("#") and line.strip()]
ncol = max(len(r) for r in rows)
s = np.array([r + [np.nan] * (ncol - len(r)) for r in rows])


def col(substring):
    return s[:, [c for n, c in cols.items() if substring in n][0]]


t = col("Time (years)")
h = col("Model domain volume") / width
vrms = col("RMS velocity")  # m/yr
qb = -col('"bottom"') / width
qt = col('"top"') / width
Ra = rayleigh(h)

h_cr = (Ra_cr * kappa * eta / (rho * g * alpha * (Tm - Ts)))**(1 / 3)
t_cr = (h_cr / (2 * lam))**2 / kappa / year
print(f"critical thickness {h_cr / 1e3:.2f} km, reached by the conductive shell at {t_cr / 1e6:.2f} Myr")
i_onset = np.argmax(vrms > 10 * vrms[np.argmin(np.abs(t - t_cr))]) if np.any(vrms > 0) else None
print(f"end: t = {t[-1] / 1e6:.2f} Myr, h = {h[-1] / 1e3:.2f} km "
      f"(conductive {h_conductive(t[-1]) / 1e3:.2f} km), Ra = {Ra[-1]:.0f}, "
      f"Ra/Ra_cr = {Ra[-1] / Ra_cr:.2f}, vrms = {vrms[-1]:.3g} m/yr, "
      f"Nu (top flux / conductive) = {qt[-1] * h[-1] / (k * (Tm - Ts)):.2f}")

fig, ax = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True, sharex=True)
tm = t / 1e6
ax[0, 0].plot(tm, h / 1e3, label="ASPECT")
ax[0, 0].plot(tm, h_conductive(t) / 1e3, "k--", lw=1, label="conductive Stefan solution")
ax[0, 0].axhline(h_cr / 1e3, color="gray", lw=0.8, ls=":", label=r"$h$ at Ra = Ra$_{cr}$")
ax[0, 0].set(ylabel="shell thickness (km)")

ax[0, 1].semilogy(tm, Ra / Ra_cr)
ax[0, 1].axhline(1, color="gray", lw=0.8, ls=":")
ax[0, 1].set(ylabel=r"Ra / Ra$_{cr}$ (Ra$_{cr}$ = 657.5)")

ax[1, 0].semilogy(tm, np.maximum(vrms, 1e-20))
ax[1, 0].set(xlabel="time (Myr)", ylabel="RMS velocity (m/yr)")

ax[1, 1].plot(tm[1:], qt[1:] * 1e3, label="surface")
ax[1, 1].plot(tm[1:], qb[1:] * 1e3, label="base (into the ice)")
ax[1, 1].plot(tm, k * (Tm - Ts) / h * 1e3, "k--", lw=1, label="linear conductive profile")
ax[1, 1].set(xlabel="time (Myr)", ylabel="heat flux (mW/m$^2$)")

for a in ax.flat:
    a.axvline(t_cr / 1e6, color="gray", lw=0.8, ls=":")
    if a.get_legend_handles_labels()[0]:
        a.legend(fontsize=8)
fig.savefig("stefan_convection_onset.png", dpi=120)
