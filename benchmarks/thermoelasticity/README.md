# Thermoelasticity benchmarks

These benchmarks test the `thermoelastic compression` option for
`Formulation/Mass conservation`, which solves

    div u = -kappa Dp/Dt + alpha DT/Dt

with the local pressure derivative treated implicitly. That treatment gives
the pressure an elastic (bulk) memory.

- `heated_box.prm`: a closed 2d box with free-slip walls, heated uniformly
  with no conduction. The walls cannot move, so the pressure must rise as
  `p - p0 = (alpha/kappa) (T - T0)`. With the parameters in the file, the
  expected pressure at `t = 10 s` is `3e7 Pa` and the temperature is `1010 K`.
  The `pressure statistics` postprocessor output can be compared directly.

- `spherical_shell.prm`: one octant of an elastic hollow sphere
  (`a = 0.5 m`, `b = 1 m`) whose outer surface is heated by 100 K. The inner
  surface stays at the initial temperature, and both surfaces are traction
  free. At steady state the radial and tangential stresses are compared with
  the analytical solution of Timoshenko and Goodier (1970), *Theory of
  Elasticity*, section 151. The comparison uses the `point values` output
  along the ray `(1,1,1)/sqrt(3)`:

      python3 compare_spherical_shell.py output-spherical_shell/point_values.txt

  To plot one or more runs against the analytical solution:

      python3 plot_spherical_shell.py "refinement 2=output-spherical_shell/point_values.txt"

- `spherical_shell_convergence.prm`: the same hollow sphere, run to steady
  state at `t = 1 s`. The `thermoelastic shell errors` postprocessor in
  `plugin/` integrates the L2 errors of the temperature, the stress tensor,
  its radial and tangential components, and the pressure against the exact
  solution. Build the plugin and run levels 2-5 (adjust `MAX_PROCS` to the
  number of physical cores), then plot:

      cd plugin && cmake -DAspect_DIR=<path to ASPECT build> . && make && cd ..
      MAX_PROCS=16 ./run_convergence.sh <path to aspect> 2 3 4 5
      python3 plot_convergence.py output-convergence-r2 output-convergence-r3 output-convergence-r4 output-convergence-r5

  With Q2 velocities and Q1 pressure, the stress and pressure errors
  converge at second order and the temperature (Q2) at third order.

  In both shell setups, shear elasticity comes from the `viscoelastic` material model with a very
  large viscosity. The compressibility and thermal expansion come from
  `simple compressible`, combined with the `compositing` material model.

- `cooling_ice_shell.prm`: the thermal contraction effect in a cooling,
  thickening viscoelastic ice shell on an ocean, after Nimmo (2004),
  *Stresses generated in cooling viscoelastic ice shells: Application to
  Europa*, J. Geophys. Res. 109, E12001, Figure 1. The temperature is
  prescribed by the Stefan solution, and the viscosity
  `mu_b exp(Q (Tb - T) / (R Tb T))` is the diffusion creep law of the
  `visco plastic` model. The problem is spherically symmetric, so the model
  is a thin radial column (a 0.02 x 0.02 degree, 50 km deep `chunk`) with
  free-slip side walls. The elastic stress fields are `static`, so they are
  updated by the viscoelastic rheology but not advected: the shell
  contracts radially by up to kilometers, and advecting the stresses through
  the fixed mesh would shift them relative to the prescribed temperature.
  The model runs to 100 Myr in a few minutes on one core.

  `cooling_ice_shell_1d.py` computes an independent reference solution of the
  same equations for a spherically symmetric shell (linear finite elements
  for the radial displacement, the same Maxwell discretization as ASPECT).
  To plot the ASPECT results in the format of Nimmo's Figure 1 together with
  the reference:

      python3 cooling_ice_shell_1d.py --advection
      python3 plot_cooling_ice_shell.py --reference cooling_ice_shell_1d.txt output-cooling_ice_shell/point_values.txt

  ASPECT agrees with the reference solution to within 3-5% of the largest
  stress (the largest differences are at the surface). Both
  reproduce the subsurface extension of Nimmo's Figure 1 (a maximum of
  4-6 MPa that moves from 1 to 4 km depth over 100 Myr, and the change from
  extension to compression at 1 km depth), but they give about twice as much
  compression at the surface (-44 to -46 MPa instead of -20 MPa after
  100 Myr), and
  in this model the near-surface stresses depend on the reference viscosity,
  which Nimmo reports they do not.
