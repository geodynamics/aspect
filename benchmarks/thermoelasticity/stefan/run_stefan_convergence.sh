#!/bin/bash
# Run the Stefan benchmark at several time step sizes and mesh
# refinements, with each heat flux method and front time stepping scheme,
# then compare them with the analytical solution.
# Usage: ./run_stefan_convergence.sh [path/to/aspect]
# Runs that fail (the explicit scheme is unstable for long time steps)
# are reported and skipped.
ASPECT=${1:-../../../build/aspect-release}
NP=${NP:-4}

# run <refinement> <time step (yr)> <cbf|grad> <bdf2|be|fe>
run () {
  local ref=$1 dt=$2 flux=$3 stepping=$4
  local out=output-stefan_ice_shell_${flux}_${stepping}_r${ref}_dt${dt}
  local flux_method="consistent boundary flux"
  [ $flux = grad ] && flux_method="temperature gradient"
  local front_stepping="BDF2"
  [ $stepping = be ] && front_stepping="backward Euler"
  [ $stepping = fe ] && front_stepping="forward Euler"

  # Open MPI does not reliably pass stdin to rank 0, so write the
  # parameter file out instead of piping it into aspect.
  local prm=$out.prm
  { cat stefan_ice_shell.prm
    echo "set Output directory = $out"
    echo "set Maximum time step = $dt"
    echo "subsection Mesh refinement"
    echo "  set Initial global refinement = $ref"
    echo "end"
    echo "subsection Mesh deformation"
    echo "  subsection Stefan"
    echo "    set Heat flux method = $flux_method"
    echo "    set Front time stepping = $front_stepping"
    echo "  end"
    echo "end"
  } > $prm
  if mpirun -np $NP $ASPECT $prm > $out.log 2>&1; then
    echo "done: $out"
    rm $out.log
  else
    echo "FAILED: $out (see $out.log)"
    rm -rf $out
  fi
  rm $prm
}

# time step convergence for each scheme on a fixed mesh
for dt in 40000 20000 10000 5000 2500; do
  run 4 $dt cbf bdf2
  run 4 $dt cbf be
  run 4 $dt cbf fe
  run 4 $dt grad fe
done
# mesh convergence with the default methods
run 3 2500 cbf bdf2

python3 plot_stefan.py output-stefan_ice_shell_*
