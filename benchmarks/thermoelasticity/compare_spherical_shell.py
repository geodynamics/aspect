#!/usr/bin/env python3
"""Compare ASPECT thermoelastic stresses in a hollow sphere with the
analytical solution of Timoshenko and Goodier (1970, Theory of Elasticity,
section 151).

Usage: python3 compare_spherical_shell.py [output-spherical_shell/point_values.txt]

The script reads the last time in the point values file, which contains the
solution along the ray in direction (1,1,1)/sqrt(3), computes the radial and
tangential stresses sigma = -p I + tau (tension positive) from the pressure and
the deviatoric stress fields ve_stress_*, and compares them with the analytical
stresses for the steady-state temperature
    T(r) - T0 = dT (1/a - 1/r) / (1/a - 1/b).
It also compares the analytical stresses evaluated with ASPECT's own
temperature profile, which separates errors in the mechanics from errors in
the temperature.
"""

import sys
import numpy as np

# Parameters, matching spherical_shell.prm
a, b = 0.5, 1.0
T0, dT = 1000.0, 100.0
G = 3e10
K = 1.0 / 2e-11
alpha_volumetric = 3e-5
alpha_linear = alpha_volumetric / 3.0
E = 9.0 * K * G / (3.0 * K + G)
nu = (3.0 * K - 2.0 * G) / (2.0 * (3.0 * K + G))


def steady_temperature_change(r):
    return dT * (1.0 / a - 1.0 / r) / (1.0 / a - 1.0 / b)


def integral_T_r2(T_of_r, r_lo, r_hi, n=2001):
    """Integral of T(r) r^2 dr from r_lo to r_hi by Simpson's rule."""
    if r_hi <= r_lo:
        return 0.0
    r = np.linspace(r_lo, r_hi, n)
    f = T_of_r(r) * r**2
    h = (r_hi - r_lo) / (n - 1)
    return h / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-1:2].sum())


def timoshenko_goodier_stresses(r, T_of_r):
    """Radial and tangential stresses in a hollow sphere a < r < b with
    traction-free surfaces and temperature change T(r) (tension positive)."""
    I_ab = integral_T_r2(T_of_r, a, b)
    c = alpha_linear * E / (1.0 - nu)
    sigma_r = np.empty_like(r)
    sigma_t = np.empty_like(r)
    for i, ri in enumerate(r):
        I_ar = integral_T_r2(T_of_r, a, ri)
        sigma_r[i] = 2.0 * c * ((ri**3 - a**3) / ((b**3 - a**3) * ri**3) * I_ab - I_ar / ri**3)
        sigma_t[i] = 2.0 * c * ((2.0 * ri**3 + a**3) / (2.0 * (b**3 - a**3) * ri**3) * I_ab
                          + I_ar / (2.0 * ri**3) - 0.5 * T_of_r(np.array([ri]))[0])
    return sigma_r, sigma_t


def check_analytical_solution():
    """Check that the closed-form stresses satisfy radial equilibrium
    d(sigma_r)/dr + 2 (sigma_r - sigma_t) / r = 0 and the boundary conditions."""
    r = np.linspace(a, b, 401)
    sr, st = timoshenko_goodier_stresses(r, steady_temperature_change)
    residual = np.gradient(sr, r) + 2.0 * (sr - st) / r
    scale = np.abs(st).max() / (b - a)
    assert np.abs(residual[2:-2]).max() < 1e-3 * scale, "equilibrium check failed"
    assert abs(sr[0]) < 1e-6 * np.abs(st).max() and abs(sr[-1]) < 1e-6 * np.abs(st).max(), \
        "traction-free boundary check failed"


def read_point_values(filename):
    names = []
    rows = []
    with open(filename) as f:
        for line in f:
            if line.startswith('#'):
                # the header line looks like "# <time> <evaluation_point_x> ..."
                names = [name.strip('<>') for name in line[1:].split()]
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    data = np.array(rows)
    last_time = data[:, 0].max()
    data = data[data[:, 0] == last_time]
    return last_time, {name: data[:, i] for i, name in enumerate(names)}


def aspect_stresses(filename):
    """Return time, r, temperature, sigma_r and sigma_t (tension positive)
    along the evaluation ray at the last output time in filename."""
    time, cols = read_point_values(filename)
    x, y, z = cols['evaluation_point_x'], cols['evaluation_point_y'], cols['evaluation_point_z']
    r = np.sqrt(x**2 + y**2 + z**2)
    p = cols['pressure']
    T = cols['temperature']
    n = np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)   # radial direction
    t = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)  # a tangential direction

    sigma_r = np.empty_like(r)
    sigma_t = np.empty_like(r)
    for i in range(len(r)):
        tau = np.array([[cols['ve_stress_xx'][i], cols['ve_stress_xy'][i], cols['ve_stress_xz'][i]],
                        [cols['ve_stress_xy'][i], cols['ve_stress_yy'][i], cols['ve_stress_yz'][i]],
                        [cols['ve_stress_xz'][i], cols['ve_stress_yz'][i], cols['ve_stress_zz'][i]]])
        sigma = -p[i] * np.eye(3) + tau
        sigma_r[i] = n @ sigma @ n
        sigma_t[i] = t @ sigma @ t

    return time, r, T, sigma_r, sigma_t


def main():
    filename = sys.argv[1] if len(sys.argv) > 1 else 'output-spherical_shell/point_values.txt'
    check_analytical_solution()

    time, r, T, sigma_r, sigma_t = aspect_stresses(filename)
    sr_exact, st_exact = timoshenko_goodier_stresses(r, steady_temperature_change)

    # Analytical stresses for ASPECT's own temperature profile (interpolated).
    order = np.argsort(r)
    def aspect_temperature_change(rr):
        return np.interp(rr, r[order], T[order] - T0)
    sr_own, st_own = timoshenko_goodier_stresses(r, aspect_temperature_change)

    scale = np.abs(st_exact).max()
    print(f"time = {time:g} s, E = {E:.4g} Pa, nu = {nu:.4g}, stress scale = {scale:.4g} Pa")
    print(f"{'r':>7} {'dT':>9} {'dT_exact':>9} {'sig_r':>11} {'sig_r_ex':>11} "
          f"{'sig_t':>11} {'sig_t_ex':>11} {'sig_t_ownT':>11}")
    for i in order:
        print(f"{r[i]:7.4f} {T[i]-T0:9.4f} {steady_temperature_change(r[i]):9.4f} "
              f"{sigma_r[i]:11.4e} {sr_exact[i]:11.4e} {sigma_t[i]:11.4e} {st_exact[i]:11.4e} {st_own[i]:11.4e}")
    print(f"max |sigma_r - exact| / scale = {np.abs(sigma_r - sr_exact).max() / scale:.3e}")
    print(f"max |sigma_t - exact| / scale = {np.abs(sigma_t - st_exact).max() / scale:.3e}")
    print(f"max |T - T_exact| / dT        = {np.abs(T - T0 - steady_temperature_change(r)).max() / dT:.3e}")


if __name__ == '__main__':
    main()
