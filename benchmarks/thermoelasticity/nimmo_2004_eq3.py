#!/usr/bin/env python3
"""Reimplementation of the thermal contraction model of Nimmo (2004), eq. (3).

Usage: python3 nimmo_2004_eq3.py [--elastic-sign -1|1] [--no-clamp] [--reference-viscosity 1e15] [--output nimmo_2004_eq3.txt]

Nimmo (2004), Stresses generated in cooling viscoelastic ice shells:
Application to Europa, J. Geophys. Res. 109, E12001, computes the radial
stress in the elastic part of a thickening ice shell from (his eq. 3)

  (1 - nu)/(2E) d(sigma_r)/dt =
      - int_Ri^r 1/(12 mu) d(sigma_r)/dr dr
      + s [ 1/r^3 int_Ri^r r^2 d(alpha)/dt dr
            - (r^3 - Ri^3)/(r^3 Phi) 1/Rs^3 int_Ri^Rs r^2 d(alpha)/dt dr ]
      + (r^3 - Ri^3)/(r^3 Phi) int_Ri^Rs 1/(12 mu) d(sigma_r)/dr dr,

with Phi = (Rs^3 - Ri^3)/Rs^3, alpha = alpha_l (T - T_initial), and the
tangential stress sigma_t = sigma_r + r/2 d(sigma_r)/dr (eq. 5). The base of
the elastic shell Ri(t) is the 180 K isotherm. The paper prints the elastic
terms with s = +1. The elastic hollow-sphere solution of Timoshenko and
Goodier (1970, section 151, tension positive), to which eq. (3) is said to
reduce for a large viscosity, has s = -1; choose with --elastic-sign.

The numerical method follows Nimmo's Appendix B: explicit time stepping on
61 equally spaced points between Ri and Rs, regridded at every temperature
update, temperature updates every min(0.1 dz^2/kappa, 1000 yr), stress
updates every min(0.5 mu/E, 0.1 x temperature time step), and sigma_r set
to zero whenever a step would make it negative (disable with --no-clamp).

The output has one block per output time with the columns
time (yr), depth (m), temperature (K), sigma_r (Pa), sigma_t (Pa).
"""

import argparse
import math
import numpy as np
from scipy.special import erf, erfinv

year = 365.2422 * 24 * 3600
R_gas = 8.3144621
Rs = 1.5e6
Ts, Tb, Trel = 100.0, 270.0, 180.0
lambda1 = 0.65
kappa = 1e-6
E, nu = 5e9, 0.3
alpha_l = 1e-4
Q = 40e3
t0 = (2.4e3 / (2 * lambda1))**2 / kappa / year      # yr
erfl = math.erf(lambda1)


def temperature(y, t):
    eta = y / (2 * np.sqrt(kappa * t * year))
    T = Ts + (Tb - Ts) * erf(np.minimum(eta, lambda1)) / erfl
    return np.where(eta >= lambda1, Tb, T)


def dTdt(y, t):
    """Nimmo's eq. (7), in K/s; zero below the freezing front."""
    ts = t * year
    rate = -(Tb - Ts) / erfl * np.exp(-y**2 / (4 * kappa * ts)) * y / (2 * np.sqrt(math.pi * kappa * ts**3))
    return np.where(y / (2 * np.sqrt(kappa * ts)) >= lambda1, 0.0, rate)


def relaxation_depth(t):
    """Depth of the Trel isotherm."""
    return 2 * math.sqrt(kappa * t * year) * erfinv((Trel - Ts) / (Tb - Ts) * erfl)


def cumulative_integral(f, r):
    out = np.zeros_like(f)
    out[1:] = np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(r))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--elastic-sign', type=float, default=-1.0)
    parser.add_argument('--no-clamp', action='store_true')
    parser.add_argument('--reference-viscosity', type=float, default=1e15)
    parser.add_argument('--points', type=int, default=61)
    parser.add_argument('--end-time', type=float, default=100e6)
    parser.add_argument('--output-times', default='0.8e6,1.6e6,3.2e6,6.4e6,12e6,24e6,46e6,90e6,100e6')
    parser.add_argument('--output', default='nimmo_2004_eq3.txt')
    args = parser.parse_args()

    mu_b = args.reference_viscosity
    s = args.elastic_sign
    output_times = sorted(float(x) for x in args.output_times.split(','))
    series_every = 0.25e6       # yr, additional output for time series

    t = t0
    Ri = Rs - relaxation_depth(t)
    r = np.linspace(Ri, Rs, args.points)
    sigma_r = np.zeros_like(r)
    out = open(args.output, 'w')
    out.write('# time(yr) depth(m) temperature(K) sigma_r(Pa) sigma_t(Pa)\n')
    next_series = series_every

    def write(t, r, sigma_r):
        y = Rs - r
        sigma_t = sigma_r + 0.5 * r * np.gradient(sigma_r, r)
        T = temperature(y, t)
        for k in np.argsort(y):
            out.write(f'{t:.6e} {y[k]:.3f} {T[k]:.6f} {sigma_r[k]:.6e} {sigma_t[k]:.6e}\n')
        out.write('\n')

    while t < args.end_time * (1 - 1e-12):
        # temperature (and grid) update interval
        dz = (Rs - Ri) / (args.points - 1)
        dt_T = min(0.1 * dz**2 / kappa / year, 1000.0, args.end_time - t)
        targets = [x for x in output_times + [next_series] if x > t + 1e-6]
        dt_T = min(dt_T, min(targets) - t) if targets else dt_T
        t_end = t + dt_T

        while t < t_end * (1 - 1e-14):
            y = Rs - r
            T = temperature(y, t)
            mu = mu_b * np.exp(Q * (Tb - T) / (R_gas * Tb * T))
            dt = min(0.5 * mu.min() / E / year, 0.1 * dt_T, t_end - t)
            dalpha = alpha_l * dTdt(y, t)                 # 1/s
            Phi = (Rs**3 - Ri**3) / Rs**3
            w = (r**3 - Ri**3) / (r**3 * Phi)
            visc = cumulative_integral(np.gradient(sigma_r, r) / (12 * mu), r)
            elas = cumulative_integral(r**2 * dalpha, r)
            rhs = (-visc + w * visc[-1]
                   + s * (elas / r**3 - w * elas[-1] / Rs**3))
            dsigma = 2 * E / (1 - nu) * rhs * dt * year
            sigma_r = sigma_r + dsigma
            if not args.no_clamp:
                sigma_r = np.maximum(sigma_r, 0.0)
            t += dt

        # regrid onto the new elastic shell; below the old base the stress is relaxed
        Ri_new = Rs - relaxation_depth(t)
        r_new = np.linspace(Ri_new, Rs, args.points)
        sigma_r = np.interp(r_new, r, sigma_r, left=0.0)
        sigma_r[0] = 0.0
        r, Ri = r_new, Ri_new

        if any(abs(t - x) < 1e-3 for x in output_times) or t >= next_series - 1e-3:
            write(t, r, sigma_r)
            if t >= next_series - 1e-3:
                next_series += series_every
    out.close()
    print(f'wrote {args.output}')


if __name__ == '__main__':
    main()
