#!/usr/bin/env python3
"""Plot L2 errors against mesh size for the thermoelastic hollow sphere.

Usage: python3 plot_convergence.py [--output convergence.png] output-convergence-r2 output-convergence-r3 ...

Each argument is an output directory of spherical_shell_convergence.prm whose
name ends in the refinement level (r<level>). The script reads the errors of
the `thermoelastic shell errors' postprocessor from the last line of the
statistics file, prints a table with observed convergence rates, and plots the
errors against the radial cell size h = (b - a) / 2^level.
"""

import argparse
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

a, b = 0.5, 1.0

COLUMNS = [
    ('Relative L2 error stress', r'stress tensor $\sigma$'),
    ('Relative L2 error radial stress', r'radial stress $\sigma_{rr}$'),
    ('Relative L2 error tangential stress', r'tangential stress $\sigma_{\theta\theta}$'),
    ('Relative L2 error pressure', r'pressure $p$'),
    ('Relative L2 error temperature change', r'temperature change $T - T_0$'),
]


def read_last_statistics(filename):
    names = {}
    last = None
    with open(filename) as f:
        for line in f:
            if line.startswith('#'):
                m = re.match(r'#\s*(\d+):\s*(.*)', line)
                if m:
                    names[m.group(2).strip()] = int(m.group(1)) - 1
            elif line.strip():
                last = line.split()
    return {name: float(last[i]) for name, i in names.items() if i < len(last)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('directories', nargs='+')
    parser.add_argument('--output', default='convergence.png')
    args = parser.parse_args()

    runs = []
    for d in args.directories:
        level = int(re.search(r'r(\d+)/?$', d).group(1))
        runs.append((level, read_last_statistics(f'{d}/statistics')))
    runs.sort()
    levels = np.array([lev for lev, _ in runs])
    h = (b - a) / 2.0**levels

    print(f"{'level':>5} {'h':>9} " + ' '.join(f'{c[0].replace("Relative L2 error ", ""):>22}' for c in COLUMNS))
    errors = {c[0]: np.array([s[c[0]] for _, s in runs]) for c in COLUMNS}
    for k, lev in enumerate(levels):
        row = f'{lev:5d} {h[k]:9.5f} '
        for name, _ in COLUMNS:
            e = errors[name]
            rate = '' if k == 0 else f' ({np.log(e[k-1]/e[k])/np.log(2):4.2f})'
            row += f'{e[k]:14.4e}{rate:>8} '
        print(row)
    print('observed rates between successive levels are given in parentheses')

    fig, ax = plt.subplots(figsize=(6.5, 5), constrained_layout=True)
    markers = ['o', 's', '^', 'v', 'D']
    for (name, label), m in zip(COLUMNS, markers):
        ax.loglog(h, errors[name], marker=m, label=label)

    # reference slopes: h^2 anchored above the stress errors, h^3 below the temperature errors
    e0 = errors['Relative L2 error radial stress'][0]
    ax.loglog(h, e0 * (h / h[0])**2 * 1.6, color='0.4', ls='--', lw=1, label='$h^2$')
    eT = errors['Relative L2 error temperature change'][0]
    ax.loglog(h, eT * (h / h[0])**3 / 1.6, color='0.4', ls=':', lw=1, label='$h^3$')

    ax.set_xlabel(r'radial cell size $h$ (m)')
    ax.set_ylabel('relative L2 error')
    fig.suptitle('Thermoelastic hollow sphere: convergence to the\nTimoshenko & Goodier steady-state solution', fontsize=10)
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(fontsize=8, frameon=False)
    ax.invert_xaxis()
    secax = ax.secondary_xaxis('top', functions=(lambda x: np.log2((b - a) / x), lambda r: (b - a) / 2.0**r))
    secax.set_xticks(levels)
    secax.set_xticklabels([str(lev) for lev in levels])
    secax.minorticks_off()
    secax.set_xlabel('global refinement level')
    fig.savefig(args.output, dpi=150)
    print(f'wrote {args.output}')


if __name__ == '__main__':
    main()
