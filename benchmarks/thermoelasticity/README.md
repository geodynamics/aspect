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
