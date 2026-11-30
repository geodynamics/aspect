#!/usr/bin/env python3
"""Independent 1d reference solution for cooling_ice_shell.prm.

Usage: python3 cooling_ice_shell_1d.py [--elements 2000] [--dt-factor 0.04] [--max-dt 5e5] [--output cooling_ice_shell_1d.txt]

Solves the same problem as cooling_ice_shell.prm for a spherically symmetric
shell with linear finite elements for the radial displacement:
  - quasi-static equilibrium d(sigma_r)/dr + 2 (sigma_r - sigma_t) / r = 0
    with sigma_r = 0 at the surface and at the base of the model,
  - an elastic volumetric response with the thermal expansion,
    p^n = p^(n-1) - (d eps_v - alpha_v dT) / kappa,
  - a Maxwell deviatoric response discretized as in ASPECT's viscoelastic
    rheology (Moresi et al., 2003),
    tau^n = eta_eff (2 de/dt + tau^(n-1) / (G dt)), eta_eff = eta G dt / (eta + G dt),
  - the prescribed Stefan temperature and the temperature-dependent viscosity
    of cooling_ice_shell.prm.
By default this model neglects the advective term u . grad T in the mass
balance, which ASPECT includes; --advection includes it.

The output file has one block per time step with the columns
time (yr), depth (m), temperature (K), sigma_r (Pa), sigma_t (Pa), evaluated at
the element midpoints.
"""

import argparse
import math
import numpy as np
from scipy.linalg import solve_banded

year = 365.2422 * 24 * 3600
R_gas = 8.3144621

Rs = 1.5e6
H = 50e3
Ts, Tb = 100.0, 270.0
lambda1 = 0.65
kappa_T = 1e-6
E, nu = 5e9, 0.3
G = E / (2 * (1 + nu))
K = E / (3 * (1 - 2 * nu))
alpha_v = 3e-4
mu_b, Q = 1e15, 40e3
t0 = (2.4e3 / (2 * lambda1))**2 / kappa_T / year       # yr, shell thickness 2.4 km


def stefan_temperature(y, t_years):
    s = 2 * math.sqrt(kappa_T * t_years * year)
    eta = y / s
    T = Ts + (Tb - Ts) * np.vectorize(math.erf)(np.minimum(eta, lambda1)) / math.erf(lambda1)
    return np.where(eta >= lambda1, Tb, T)


def viscosity(T, reference_viscosity=mu_b):
    return reference_viscosity * np.exp(Q * (Tb - T) / (R_gas * Tb * T))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--elements', type=int, default=2000)
    parser.add_argument('--dt-factor', type=float, default=0.04)
    parser.add_argument('--max-dt', type=float, default=5e5)
    parser.add_argument('--end-time', type=float, default=100e6)
    parser.add_argument('--output', default='cooling_ice_shell_1d.txt')
    parser.add_argument('--reference-viscosity', type=float, default=mu_b,
                        help='viscosity at the melting temperature (Pa s)')
    parser.add_argument('--elastic-above-trel', action='store_true',
                        help='instead of the viscosity law, use an elastic material colder than 180 K '
                             'and a fully relaxed material above (the limit of Nimmo, 2004)')
    parser.add_argument('--advection', action='store_true',
                        help='include the advective term alpha u . grad T in the mass balance, as ASPECT does')
    args = parser.parse_args()

    n_el = args.elements
    nodes = np.linspace(Rs - H, Rs, n_el + 1)
    # one-point (midpoint) quadrature on each element; using more points
    # leads to volumetric locking where the material is viscously relaxed
    # and responds only through its bulk modulus
    gp = np.array([0.0])
    left, h = nodes[:-1], np.diff(nodes)
    r = (left[:, None] + 0.5 * h[:, None] * (1 + gp[None, :]))   # (n_el, n_qp)
    w = h[:, None] * r**2                                         # weights incl. r^2
    N = np.stack([0.5 * (1 - gp), 0.5 * (1 + gp)])              # (2 shape fns, n_qp)
    dN = np.stack([-1 / h, 1 / h], axis=1)                        # (n_el, 2 shape fns)
    depth = Rs - r

    T_old = stefan_temperature(depth, t0)
    p = np.zeros_like(r)
    s_r = np.zeros_like(r)       # deviatoric stress, s_t = -s_r / 2
    t = t0

    out = open(args.output, 'w')
    out.write('# time(yr) depth(m) temperature(K) sigma_r(Pa) sigma_t(Pa)\n')
    while t < args.end_time * (1 - 1e-12):
        dt = min(args.dt_factor * t, args.max_dt, args.end_time - t)
        t += dt
        T = stefan_temperature(depth, t)
        dT = T - T_old
        eta = viscosity(T, args.reference_viscosity)
        if args.elastic_above_trel:
            eta = np.where(T < 180.0, 1e40, 1e5)
        dts = dt * year
        eta_eff = eta * G * dts / (eta + G * dts)
        a = 2 * eta_eff / dts
        chi = eta_eff / (G * dts)
        # stress = history + D * (d eps_r, d eps_t)
        h_r = -p - K * alpha_v * dT + chi * s_r
        h_t = -p - K * alpha_v * dT - chi * s_r / 2
        D_rr, D_rt, D_tr, D_tt = K + 2 * a / 3, 2 * (K - a / 3), K - a / 3, 2 * K + a / 3
        # optional advective term: d eps_v = alpha_v (dT + du dT/dr) + ..., which
        # adds the isotropic stress -K alpha_v (dT/dr) du
        if args.advection:
            dTdr = -(stefan_temperature(depth + 0.5, t) - stefan_temperature(depth - 0.5, t))
        else:
            dTdr = np.zeros_like(r)
        c_adv = -K * alpha_v * dTdr

        # assemble the banded (tridiagonal) system
        ab = np.zeros((3, n_el + 1))
        rhs = np.zeros(n_el + 1)
        for q in range(len(gp)):
            Br = dN                                  # d eps_r / d u_node, (n_el, 2)
            Bt = N[:, q][None, :] / r[:, q:q + 1]    # d eps_t / d u_node
            wq = w[:, q:q + 1]
            # weak form: int (sigma_r d eps_r + 2 sigma_t d eps_t) r^2 dr = 0
            for i in range(2):
                for j in range(2):
                    kij = wq[:, 0] * (Br[:, i] * (D_rr[:, q] * Br[:, j] + D_rt[:, q] * Bt[:, j])
                                      + 2 * Bt[:, i] * (D_tr[:, q] * Br[:, j] + D_tt[:, q] * Bt[:, j])
                                      + (Br[:, i] + 2 * Bt[:, i]) * c_adv[:, q] * N[j, q])
                    rows = np.arange(n_el) + i
                    cols = np.arange(n_el) + j
                    np.add.at(ab, (1 + rows - cols, cols), kij)
                rhs_i = -wq[:, 0] * (Br[:, i] * h_r[:, q] + 2 * Bt[:, i] * h_t[:, q])
                np.add.at(rhs, np.arange(n_el) + i, rhs_i)
        du = solve_banded((1, 1), ab, rhs)

        de_r = du[:-1, None] * dN[:, 0:1] + du[1:, None] * dN[:, 1:2]
        de_t = (du[:-1, None] * N[0][None, :] + du[1:, None] * N[1][None, :]) / r
        de_v = de_r + 2 * de_t
        du_q = du[:-1, None] * N[0][None, :] + du[1:, None] * N[1][None, :]
        p = p - K * (de_v - alpha_v * dT) - c_adv * du_q
        s_r = a * (de_r - de_v / 3) + chi * s_r
        sigma_r = -p + s_r
        sigma_t = -p - s_r / 2
        T_old = T

        order = np.argsort(depth.ravel())
        for k in order:
            out.write(f'{t:.6e} {depth.ravel()[k]:.3f} {T.ravel()[k]:.6f} {sigma_r.ravel()[k]:.6e} {sigma_t.ravel()[k]:.6e}\n')
        out.write('\n')
    out.close()
    print(f'wrote {args.output}')


if __name__ == '__main__':
    main()
