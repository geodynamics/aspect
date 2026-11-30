#!/usr/bin/env python3
"""Plot the cooling ice shell model in the format of Nimmo (2004), Figure 1.

Usage: python3 plot_cooling_ice_shell.py [--output cooling_ice_shell.png] [--reference cooling_ice_shell_1d.txt] output-cooling_ice_shell/point_values.txt

The script reads the `point values' output of cooling_ice_shell.prm, which
samples the solution along the x axis (the radial direction at the center of
the model column) at every time step, and plots
  (a) the tangential stress and the temperature as a function of depth at the
      times shown by Nimmo, and
  (b) the tangential stress at the surface and at 1, 2, 3 and 5 km depth as a
      function of time, together with the largest extensional and
      compressional stresses at any depth.
If a reference solution from cooling_ice_shell_1d.py is given, it is drawn
as thin black dotted lines. Stresses are positive in extension. The elastic tangential strain on the
second axis is (1 - nu) sigma_t / E (Nimmo, 2004, equation 6).

The elastic stress fields are updated at the beginning of each time step
using the velocity of the previous time step, so the stress fields written at
a time step hold the deviatoric stress of the previous time step. The script
therefore combines the pressure at one output time with the stress fields of
the following output.
"""

import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Rs = 1.5e6
E = 5e9
nu = 0.3
year = 365.2422 * 24 * 3600
profile_times = [0.8, 1.6, 3.2, 6.4, 12, 24, 46, 90]   # Myr
series_depths = [0.0, 1.0, 2.0, 3.0, 5.0]               # km


def read_point_values(filename):
    names = []
    rows = []
    with open(filename) as f:
        for line in f:
            if line.startswith('#'):
                names = [name.strip('<>') for name in line[1:].split()]
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    data = np.array(rows)
    n_points = np.sum(data[:, 0] == data[0, 0])
    n_times = len(data) // n_points
    times = data[::n_points, 0]
    columns = {name: data[:, i].reshape(n_times, n_points) for i, name in enumerate(names)}
    return times, columns


def tangential_stress(filename):
    """Return times (Myr), depths (km), temperature and sigma_t (MPa) as
    arrays of shape (n_times, n_points)."""
    times, c = read_point_values(filename)
    depth = (Rs - c['evaluation_point_x'][0]) / 1e3
    # pressure at output n, deviatoric stress from output n+1 (see above)
    sigma_t = (-c['pressure'][:-1] + c['ve_stress_yy'][1:]) / 1e6
    return times[:-1] / 1e6, depth, c['temperature'][:-1], sigma_t


def read_reference(filename):
    """Return times (Myr), depths (km) and sigma_t (MPa) of the 1d model."""
    data = np.loadtxt(filename)
    n_points = np.sum(data[:, 0] == data[0, 0])
    n_times = len(data) // n_points
    data = data[:n_times * n_points].reshape(n_times, n_points, -1)
    return data[:, 0, 0] / 1e6, data[0, :, 1] / 1e3, data[:, :, 4] / 1e6


def interpolate_in_time(times, values, t):
    k = np.searchsorted(times, t)
    k = min(max(k, 1), len(times) - 1)
    w = (t - times[k - 1]) / (times[k] - times[k - 1])
    return (1 - w) * values[k - 1] + w * values[k]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('point_values')
    parser.add_argument('--output', default='cooling_ice_shell.png')
    parser.add_argument('--reference', default=None)
    args = parser.parse_args()

    times, depth, T, sigma_t = tangential_stress(args.point_values)
    ref = read_reference(args.reference) if args.reference else None
    strain = lambda s: (1 - nu) * s * 1e6 / E * 100   # percent

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(6.5, 9), constrained_layout=True)

    # (a) profiles
    shallow = depth <= 20.0
    tx = ax.twinx()
    cmap = plt.get_cmap('viridis')
    for k, t in enumerate(profile_times):
        if t > times[-1]:
            continue
        color = cmap(k / (len(profile_times) - 1))
        ax.plot(depth[shallow], interpolate_in_time(times, sigma_t, t)[shallow], color=color, label=f'{t:g} Myr')
        tx.plot(depth[shallow], interpolate_in_time(times, T, t)[shallow], color=color, ls='--', lw=0.8)
        if ref is not None:
            ax.plot(ref[1], interpolate_in_time(ref[0], ref[2], t), 'k:', lw=0.8)
    if ref is not None:
        ax.plot([], [], 'k:', lw=0.8, label='1d reference')
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xlim(0, 20)
    ymin = min(-20.0, 5 * np.floor(sigma_t[:, depth <= 20.0].min() / 5))
    ax.set_ylim(ymin, 7)
    tx.set_ylim(100, 180)
    ax.set_xlabel('depth (km)')
    ax.set_ylabel('tangential stress (MPa)')
    tx.set_ylabel('temperature (K), dashed')
    ax.legend(fontsize=8, frameon=False, loc='lower right', title='time', title_fontsize=8)
    sx = ax.secondary_yaxis(-0.18, functions=(strain, lambda e: e / 100 * E / (1 - nu) / 1e6))
    sx.set_ylabel('elastic tangential strain (%)')
    ax.set_title('(a) tangential stress profiles', fontsize=10, loc='left')

    # (b) time series
    for d in series_depths:
        j = np.argmin(np.abs(depth - d))
        label = 'surface' if d == 0 else f'{d:g} km'
        bx.plot(times, sigma_t[:, j], label=label)
        if ref is not None:
            jr = np.argmin(np.abs(ref[1] - d))
            bx.plot(ref[0], ref[2][:, jr], 'k:', lw=0.8)
    bx.plot(times, sigma_t.max(axis=1), '+', color='0.5', ms=2, zorder=0, label='maximum and minimum')
    bx.plot(times, sigma_t.min(axis=1), '+', color='0.5', ms=2, zorder=0)
    if ref is not None:
        bx.plot([], [], 'k:', lw=0.8, label='1d reference')
    bx.axhline(0, color='k', lw=0.6)
    bx.set_xlim(0, 100)
    bx.set_ylim(ymin, 7)
    bx.set_xlabel('time (Myr)')
    bx.set_ylabel('tangential stress (MPa)')
    bx.legend(fontsize=8, frameon=False, loc='center right')
    sbx = bx.secondary_yaxis(-0.18, functions=(strain, lambda e: e / 100 * E / (1 - nu) / 1e6))
    sbx.set_ylabel('elastic tangential strain (%)')
    thickness = lambda t: 2 * 0.65 * np.sqrt(1e-6 * np.maximum(t, 0) * 1e6 * year) / 1e3
    top = bx.secondary_xaxis('top', functions=(thickness, lambda h: (h * 1e3 / 1.3)**2 / 1e-6 / year / 1e6))
    top.set_xticks([20, 30, 40, 50, 60, 70])
    top.set_xlabel('shell thickness (km)')
    bx.set_title('(b) tangential stress at fixed depths', fontsize=10, loc='left')

    fig.suptitle('Cooling ice shell, thermal contraction effect (cf. Nimmo, 2004, Fig. 1)', fontsize=10)
    fig.savefig(args.output, dpi=150)
    print(f'wrote {args.output}')

    print('time (Myr)  surface  1 km  2 km  3 km  5 km  max  min  (MPa)')
    for t in [0.8, 1.6, 3.2, 6.4, 12, 24, 46, 90, times[-1]]:
        if t > times[-1]:
            continue
        s = interpolate_in_time(times, sigma_t, t)
        vals = [s[np.argmin(np.abs(depth - d))] for d in series_depths]
        print(f'{t:8.2f} ' + ' '.join(f'{v:7.2f}' for v in vals) + f' {s.max():7.2f} {s.min():7.2f}')


if __name__ == '__main__':
    main()
