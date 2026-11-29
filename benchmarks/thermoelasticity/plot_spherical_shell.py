#!/usr/bin/env python3
"""Plot ASPECT's thermoelastic hollow-sphere results against the analytical
solution of Timoshenko and Goodier (1970).

Usage:
  python3 plot_spherical_shell.py [--output figure.png] label=point_values.txt [label=point_values.txt ...]

Each argument gives a label for the legend and the path of a point values
file written by spherical_shell.prm, for example
  python3 plot_spherical_shell.py "refinement 2=out-r2/point_values.txt" "refinement 3=out-r3/point_values.txt"
"""

import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import compare_spherical_shell as css


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('runs', nargs='+', help='label=path/to/point_values.txt')
    parser.add_argument('--output', default='spherical_shell.png')
    args = parser.parse_args()

    r_exact = np.linspace(css.a, css.b, 201)
    sr_exact, st_exact = css.timoshenko_goodier_stresses(r_exact, css.steady_temperature_change)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), constrained_layout=True)
    ax_T, ax_r, ax_t = axes

    ax_T.plot(r_exact, css.steady_temperature_change(r_exact), 'k-', lw=1.5, label='analytical')
    ax_r.plot(r_exact, sr_exact / 1e6, 'k-', lw=1.5, label='Timoshenko & Goodier')
    ax_t.plot(r_exact, st_exact / 1e6, 'k-', lw=1.5, label='Timoshenko & Goodier')

    markers = ['o', 's', '^', 'D', 'v']
    for k, run in enumerate(args.runs):
        label, filename = run.split('=', 1)
        time, r, T, sigma_r, sigma_t = css.aspect_stresses(filename)
        order = np.argsort(r)
        style = dict(marker=markers[k % len(markers)], ls='none', ms=5, mfc='none', label=f'ASPECT, {label}')
        ax_T.plot(r[order], T[order] - css.T0, **style)
        ax_r.plot(r[order], sigma_r[order] / 1e6, **style)
        ax_t.plot(r[order], sigma_t[order] / 1e6, **style)

    ax_T.set_ylabel(r'$T - T_0$ (K)')
    ax_T.set_title('Temperature change (steady state)')
    ax_r.set_ylabel(r'$\sigma_{rr}$ (MPa)')
    ax_r.set_title('Radial stress')
    ax_t.set_ylabel(r'$\sigma_{\theta\theta}$ (MPa)')
    ax_t.set_title('Tangential stress')
    for ax in axes:
        ax.set_xlabel('r (m)')
        ax.set_xlim(css.a, css.b)
        ax.axhline(0, color='0.8', lw=0.8, zorder=0)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, frameon=False)

    fig.suptitle(f'Thermoelastic hollow sphere, a = {css.a} m, b = {css.b} m, '
                 f'E = {css.E/1e9:.0f} GPa, nu = {css.nu:.2f}, outer surface heated by {css.dT:.0f} K '
                 '(tension positive)', fontsize=10)
    fig.savefig(args.output, dpi=150)
    print(f'wrote {args.output}')


if __name__ == '__main__':
    main()
