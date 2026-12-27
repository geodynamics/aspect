
# Obtaining ASPECT and initial configuration

The development version of ASPECT can be
downloaded by executing the command

     git clone https://github.com/geodynamics/aspect.git

If `$DEAL_II_DIR` points to your deal.II
installation, you can configure ASPECT by
running

     mkdir build; cd build; cmake ..

in the ASPECT directory created by the
`git clone` command above. If you did not set `$DEAL_II_DIR` you have to
supply cmake with the location:

     cmake -DDEAL_II_DIR=/home/username/deal-installed/ ..

This will create an "out-of-source" build, where the build
directory is different from the source directory, which is the
only supported option. (We do not support in-source builds where the source
and build directory are identical).

## Experimental GPU support

ASPECT can use Trilinos Tpetra with its default memory space on a GPU. This
support is experimental and does not move the entire simulation to the GPU.
It requires deal.II 9.9 or newer and a compatible Trilinos installation built
with Tpetra and a GPU-enabled Kokkos backend (for example by enabling GPU
support using candi). Build deal.II against that Trilinos installation using a
compatible compiler and GPU toolkit. The GPU architecture selected when
building the dependencies must match the target hardware.

For example, with a CUDA-enabled Trilinos installation, use its
`nvcc_wrapper` compiler and make sure `nvcc` is on `PATH`. From the ASPECT
source directory, configure a fresh build directory with:

```sh
cmake \
  -DDEAL_II_DIR=/path/to/deal.II \
  -DCMAKE_CXX_COMPILER=/path/to/trilinos/bin/nvcc_wrapper \
  -DASPECT_USE_TPETRA=ON \
  -DASPECT_USE_TPETRA_GPU=ON ..
```
