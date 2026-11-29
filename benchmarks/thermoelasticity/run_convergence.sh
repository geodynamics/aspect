#!/bin/bash
# Run the thermoelastic hollow sphere convergence study.
#
# Usage: ./run_convergence.sh <path to aspect executable> [refinement levels...]
# Example: ./run_convergence.sh ../../build/aspect-release 2 3 4 5
#
# Run this from benchmarks/thermoelasticity after building the plugin in
# plugin/. Each level writes to output-convergence-r<level>/ and the number of
# MPI processes grows with the mesh size (capped by MAX_PROCS, default 32).

set -e
ASPECT=${1:?path to aspect executable}
shift
LEVELS=${@:-2 3 4 5}
MAX_PROCS=${MAX_PROCS:-32}

for R in $LEVELS; do
  case $R in
    1|2) NP=4 ;;
    3) NP=8 ;;
    *) NP=$MAX_PROCS ;;
  esac
  [ $NP -gt $MAX_PROCS ] && NP=$MAX_PROCS
  PRM=convergence-r$R.prm
  cat > $PRM <<EOF
include spherical_shell_convergence.prm
set Output directory = output-convergence-r$R
subsection Mesh refinement
  set Initial global refinement = $R
end
EOF
  echo "=== refinement $R on $NP processes, started $(date)"
  mpirun -np $NP $ASPECT $PRM > log-convergence-r$R.txt 2>&1
  echo "=== refinement $R finished $(date)"
  grep "Relative L2 errors" log-convergence-r$R.txt | tail -1
done
