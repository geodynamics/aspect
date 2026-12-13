```{tags}
category:benchmark
feature:2d
feature:cartesian
feature:material-model
```

(sec:benchmarks:goldsby-kohlstedt)=
# Goldsby-Kohlstedt flow law for ice

This benchmark checks the `goldsby kohlstedt` viscous flow law of the visco
plastic material model against the flow law of {cite:t}`goldsby:kohlstedt:2001`.
It computes the curves of strain rate as a function of stress (their
Figures 2 and 7) and as a function of temperature (their Figure 4) with the
default parameters of the flow law, which are those of their Tables 5 and 6.

The model in `goldsby_kohlstedt_curves.prm` is a trivial sheared box. All the
work is done by the postprocessor `goldsby kohlstedt curves` in the
subdirectory `plugin/`. For each curve, it creates the Goldsby-Kohlstedt
rheology of ASPECT with the grain size of the curve, computes the axial strain
rate for a range of differential stresses or temperatures, and then inverts
the flow law to recover the viscosity. Each curve is computed twice: with all
four mechanisms of eq. 3 of the paper, and without diffusional flow. For the
curves with the grain size set in the parameter file, the postprocessor also
evaluates the visco plastic material model of the simulation and compares its
viscosity with that of the flow law. Since the visco plastic model uses the
`Reference strain rate` in the first nonlinear iteration of the first time
step, the parameter file computes two nonlinear iterations, and the
postprocessor runs in the second.

To build the plugin and run the benchmark:
```
cd plugin
cmake -D Aspect_DIR=path/to/aspect/build/dir/ .
make
cd ..
mpirun -np 1 path/to/aspect goldsby_kohlstedt_curves.prm
python3 plot_goldsby_kohlstedt_curves.py
```

The postprocessor writes the largest error of the inversion of the flow law
and the largest difference from the material model to the screen and to the
statistics file. Both should be close to round-off, about $10^{-12}$ and
$10^{-16}$. The Python script compares the strain rates with an independent
implementation of the flow law, written in the units of the paper, and prints
the largest relative differences. They are about $5 \times 10^{-6}$, which is
the difference between the gas constant used in ASPECT and its current value.
The script then plots the curves with the axes of the figures of the paper. If
the path to a PDF of the paper is given with `--paper`, the curves are drawn
on top of the figures of the paper.

The curves without diffusional flow match Figures 2a, 2b and 4 of the paper.
In Figure 2a, the curves with diffusional flow do not match the curves of the
paper at low stress, which suggests that diffusional flow was not included in
that figure. The curves of Figure 7 match the paper to within a factor of
about 2 to 3 in strain rate, and the curves of the paper lie between those
with and without diffusional flow.
