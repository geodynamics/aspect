#!/usr/bin/env python3
"""Plot the flow law curves computed by ASPECT for figures 2, 4 and 7 of
Goldsby and Kohlstedt (2001), J. Geophys. Res. 106(B6), 11017-11030.

Run goldsby_kohlstedt_curves.prm first. This script then

1. compares the strain rates computed by ASPECT with an independent
   implementation of eq. 3 of the paper, written below directly in the units
   of Tables 5 and 6 (differential stress in MPa), and prints the largest
   relative difference;
2. prints the largest errors of the inversion of the flow law and of the
   visco plastic material model that ASPECT recorded;
3. plots the curves with the axes of the figures of the paper. If the path
   to a PDF of the paper is given with --paper, the curves are drawn on top
   of the scanned figures (this needs pdftoppm and an unencrypted PDF).

Usage:
  python3 plot_goldsby_kohlstedt_curves.py [--output-dir DIR] [--paper PDF]
"""

import argparse
import os
import subprocess
import tempfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Independent implementation of eq. 3 of Goldsby and Kohlstedt (2001) at zero
# pressure, in the units of their Tables 5 and 6. Stress is the differential
# stress in MPa, strain rate is the axial strain rate in 1/s, grain size is
# in m.
R = 8.314462618  # J/mol/K


def strain_rate_paper(sigma_mpa, T, d, with_diffusion=True):
    sigma_mpa = np.asarray(sigma_mpa, dtype=float)
    T = np.asarray(T, dtype=float)

    # Diffusional flow, eq. 4 and Table 6, in SI units (stress in Pa).
    Vm = 1.97e-5            # m^3/mol
    D0v, Qv = 9.10e-4, 59.4e3
    delta = 2 * 4.52e-10    # grain boundary width = 2 b
    D0b, Qb = 6e-4, 49e3    # D0b from section 5.6 (not in Table 6)
    Dv = D0v * np.exp(-Qv / (R * T))
    Db = D0b * np.exp(-Qb / (R * T))
    e_diff = 42 * Vm * (sigma_mpa * 1e6) / (R * T * d**2) * (Dv + np.pi * delta / d * Db)
    e_diff = e_diff * with_diffusion

    # Dislocation creep, Table 5 (Q above 258 K is 180 kJ/mol, see text).
    warm = T >= 258
    A = np.where(warm, 6.0e28, 4.0e5)     # MPa^-4 s^-1
    Q = np.where(warm, 180e3, 60e3)
    e_disl = A * sigma_mpa**4.0 * np.exp(-Q / (R * T))

    # GBS-accommodated basal slip ("GBS" in eq. 3), Table 5.
    warm = T >= 255
    A = np.where(warm, 3.0e26, 3.9e-3)    # MPa^-1.8 m^1.4 s^-1
    Q = np.where(warm, 192e3, 49e3)
    e_gbs = A * sigma_mpa**1.8 / d**1.4 * np.exp(-Q / (R * T))

    # Basal slip-accommodated GBS ("basal" in eq. 3), Table 5.
    e_basal = 5.5e7 * sigma_mpa**2.4 * np.exp(-60e3 / (R * T))   # MPa^-2.4 s^-1

    return e_diff + 1.0 / (1.0 / e_basal + 1.0 / e_gbs) + e_disl


# ---------------------------------------------------------------------------
def read_table(filename):
    """Return a dict: (figure name, with diffusion) -> structured array of
    the table rows."""
    names = ["stress", "strain_rate", "temperature", "grain_size", "viscosity", "inversion_error", "mm_difference"]
    rows = {}
    with open(filename) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            rows.setdefault((fields[0], fields[1] == "1"), []).append([float(x) for x in fields[2:]])
    return {k: np.rec.fromarrays(np.array(v).T, names=names) for k, v in rows.items()}


def curves(table):
    """Split the rows of one figure into curves of constant T and d."""
    keys = []
    for T, d in zip(table.temperature, table.grain_size):
        if (T, d) not in keys:
            keys.append((T, d))
    return [(T, d, table[(table.temperature == T) & (table.grain_size == d)]) for T, d in keys]


# Frames of the figures in the scanned paper: page, and pixel coordinates of
# the frame at 200 dpi (left, right, top, bottom) with the axis limits they
# correspond to (log10 of stress in MPa, or 1000/T, and log10 of strain rate).
PANELS = {
    "fig2a": dict(page=5, frame=(334, 826, 286, 964), x=(-1.5, 1.5), y=(-10, -2)),
    "fig2b": dict(page=5, frame=(1034, 1515, 286, 946), x=(-0.8, 1.5), y=(-8, -5)),
    "fig4": dict(page=7, frame=(324, 809, 284, 929), x=(2.8, 5.5), y=(-10, -4)),
    "fig7a": dict(page=11, frame=(320, 802, 280, 964), x=(-4, 2), y=(-12, 0)),
    "fig7b": dict(page=11, frame=(1031, 1515, 285, 970), x=(-4, 2), y=(-12, 0)),
    "fig7c": dict(page=11, frame=(657, 1141, 1197, 1882), x=(-4, 2), y=(-12, 0)),
}

TITLES = {
    "fig2a": "Fig. 2a: 236 K",
    "fig2b": "Fig. 2b: d = 4 µm",
    "fig4": "Fig. 4: d = 73 µm, σ = 0.54 MPa",
    "fig7a": "Fig. 7a",
    "fig7b": "Fig. 7b",
    "fig7c": "Fig. 7c",
}


def render_pages(pdf, pages, workdir):
    images = {}
    for p in pages:
        prefix = os.path.join(workdir, "page%d" % p)
        subprocess.run(["pdftoppm", "-f", str(p), "-l", str(p), "-r", "200", "-gray", pdf, prefix],
                       check=True)
        candidates = [f for f in os.listdir(workdir) if f.startswith("page%d-" % p)]
        images[p] = plt.imread(os.path.join(workdir, candidates[0]))
    return images


def draw_panel(ax, name, stress_tables, temperature_tables, page_images):
    panel = PANELS[name]
    x0, x1 = panel["x"]
    y0, y1 = panel["y"]

    if page_images is not None:
        # Place the scan so that its frame coincides with the axis limits.
        img = page_images[panel["page"]]
        px0, px1, py0, py1 = panel["frame"]
        H, W = img.shape[:2]
        sx = (x1 - x0) / (px1 - px0)
        sy = (y1 - y0) / (py1 - py0)
        extent = (x0 - px0 * sx, x0 + (W - px0) * sx, y1 - (H - py0) * sy, y1 + py0 * sy)
        ax.imshow(img, cmap="gray", extent=extent, aspect="auto", vmin=0, vmax=img.max(),
                  interpolation="antialiased")

    # Full flow law in red, flow law without diffusional flow in blue.
    styles = {True: dict(color="tab:red", lw=1.2, ls="-"),
              False: dict(color="tab:blue", lw=1.2, ls="--")}
    for with_diffusion in (True, False):
        label = "ASPECT, eq. 3" if with_diffusion else "ASPECT, eq. 3 without diffusion"
        if name == "fig4":
            c = temperature_tables[(name, with_diffusion)]
            ax.plot(1000.0 / c.temperature, np.log10(c.strain_rate), label=label,
                    **styles[with_diffusion])
        else:
            for i, (T, d, c) in enumerate(curves(stress_tables[(name, with_diffusion)])):
                ax.plot(np.log10(c.stress), np.log10(c.strain_rate), label=label if i == 0 else None,
                        **styles[with_diffusion])
    ax.set_xlabel("1000/T (1/K)" if name == "fig4" else "log10 σ (MPa)")
    ax.set_ylabel("log10 strain rate (1/s)")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_title(TITLES[name], fontsize=10)
    ax.legend(fontsize=7, loc="lower right", framealpha=0.9)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", default="output-goldsby_kohlstedt_curves",
                        help="output directory of goldsby_kohlstedt_curves.prm")
    parser.add_argument("--paper", help="unencrypted PDF of Goldsby and Kohlstedt (2001), "
                        "to draw the curves on top of its figures")
    parser.add_argument("--figure", default="goldsby_kohlstedt_curves.png", help="name of the plot file")
    args = parser.parse_args()

    stress_tables = read_table(os.path.join(args.output_dir, "goldsby_kohlstedt_stress_curves.txt"))
    temperature_tables = read_table(os.path.join(args.output_dir, "goldsby_kohlstedt_temperature_curves.txt"))

    # 1. and 2.: numerical checks.
    print("%-6s %-5s %12s %12s %12s" % ("figure", "diff", "vs paper", "inversion", "material"))
    for tables in (stress_tables, temperature_tables):
        for (name, with_diffusion), t in tables.items():
            reference = strain_rate_paper(t.stress, t.temperature, t.grain_size, with_diffusion)
            difference = np.max(np.abs(t.strain_rate - reference) / reference)
            mm = t.mm_difference[~np.isnan(t.mm_difference)]
            print("%-6s %-5s %12.3e %12.3e %12s" % (name, with_diffusion, difference, t.inversion_error.max(),
                                                   "%.3e" % mm.max() if mm.size else "-"))
    print("diff:      whether diffusional flow is included")
    print("vs paper:  largest relative difference of the strain rate from eq. 3 of the paper")
    print("inversion: largest relative error of the stress after inverting the flow law")
    print("material:  largest relative difference of the visco plastic viscosity (only for the")
    print("           curves with the grain size of the input file)")

    # 3.: plots.
    page_images = None
    if args.paper:
        workdir = tempfile.mkdtemp()
        page_images = render_pages(args.paper, sorted({p["page"] for p in PANELS.values()}), workdir)

    fig, axes = plt.subplots(2, 3, figsize=(13, 9))
    for ax, name in zip(axes.flat, ["fig2a", "fig2b", "fig4", "fig7a", "fig7b", "fig7c"]):
        draw_panel(ax, name, stress_tables, temperature_tables, page_images)
    fig.tight_layout()
    fig.savefig(args.figure, dpi=150)
    print("wrote", args.figure)


if __name__ == "__main__":
    main()
