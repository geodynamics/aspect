# Using multithreading

In most cases using as many MPI processes as possible is the optimal
parallelization strategy for ASPECT models, but
if you are limited by the amount of MPI communication it can be beneficial to
use multiple threads per MPI process. While not utilized by our linear
solvers, this parallelization can speed up the assembly of the system
matrices, e.g. by around 10-15% if you utilize unused logical cores, or nearly
linearly if you use otherwise unused physical cores. This can also reduce the
performance cost if you are memory limited and need to run your model on less
than the available number of cores per node on a cluster to increase the
available memory per core. Running with for example two threads per process
will offset some of the performance loss you will see in these situations.

Multithreading is controlled by the command line option `-j` or `--threads`,
placed before the parameter file name. Without this option, ASPECT uses one
computational thread per MPI process, i.e. multithreading is disabled.

To limit the number of computational threads per MPI process, supply a positive
integer, for example `-j 2`. The forms `-j2`, `--threads 2`, and `--threads=2`
are equivalent. For example,

```{code-block} bash
mpirun -np 2 ./aspect -j 2 model.prm
```

starts two MPI processes, each using up to two computational threads. This
limit does not include auxiliary threads created by MPI or independent library
thread pools. The environment variable `DEAL_II_NUM_THREADS`, if set, provides
an additional upper bound: the smaller of the command line value and the
environment variable is used.

ASPECT does not check whether an explicitly requested thread count fits the
available CPUs. Allocate sufficient CPUs per MPI process and configure process
binding through your MPI launcher or scheduler. For example, with Open MPI,

```{code-block} bash
mpirun -np 2 --map-by slot:PE=2 --bind-to core ./aspect -j 2 model.prm
```

assigns two cores to each of the two MPI processes. With Slurm, the corresponding
request is `srun --ntasks=2 --cpus-per-task=2 ./aspect -j 2 model.prm`, provided
the job allocation supplies these resources.

Omitting the number, as in `./aspect -j model.prm`, retains automatic thread
selection. In this case deal.II determines the thread limit based on the number
of CPUs and MPI processes on each node, also respecting `DEAL_II_NUM_THREADS`.
For example, two MPI processes on a machine with eight logical CPUs receive a
limit of four threads each. Actual concurrency can also be restricted by process
binding and the threading backend.
