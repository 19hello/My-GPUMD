# NEP_GPU LAMMPS Interface

This directory packages the `nep/gpu` LAMMPS bridge in the same layout used by
NEP_CPU's `interface/lammps` package.

## Pair styles

- `pair_style nep/gpu`: CUDA bridge that uses LAMMPS MPI/domain decomposition
  and executes the NEP descriptor/force kernels on one GPU per MPI rank.

## Files

- `USER-NEP-GPU.cmake`: LAMMPS CMake package hook.
- `USER-NEP-GPU/Install.sh`: classic LAMMPS package install script.
- `USER-NEP-GPU/pair_nep_gpu.*`: LAMMPS GPU pair style.
- `USER-NEP-GPU/nep_gpu.*`: lightweight NEP model/parser used by the pair
  style.
- `USER-NEP-GPU/nep_gpu_backend.*`: CUDA backend for `nep/gpu`.
- `USER-NEP-GPU/utilities/nep_utilities.cuh`: NEP CUDA device helper routines.

## CMake build

Copy or symlink this package into a LAMMPS source tree:

```bash
cp -r interface/lammps/USER-NEP-GPU /path/to/lammps/src/
cp interface/lammps/USER-NEP-GPU.cmake /path/to/lammps/cmake/Modules/Packages/
```

Recent LAMMPS CMake builds keep the package list in `cmake/CMakeLists.txt`.
If `PKG_USER-NEP-GPU` is reported as unused or the package list still shows
`<None>`, add `USER-NEP-GPU` to the `STANDARD_PACKAGES` list in that file.

Configure without the CUDA backend:

```bash
cmake -S /path/to/lammps/cmake -B build-lammps-nep \
  -D PKG_USER-NEP-GPU=ON
```

This still registers `pair_style nep/gpu`, but using it will fail at runtime
with a clear message until `NEP_GPU_CUDA=ON` is enabled.

Configure with the CUDA backend:

```bash
cmake -S /path/to/lammps/cmake -B build-lammps-nep-gpu \
  -D PKG_USER-NEP-GPU=ON \
  -D NEP_GPU_CUDA=ON \
  -D CMAKE_CUDA_ARCHITECTURES=80
```

Use the right CUDA architecture for the GPU: V100=`70`, A100=`80`, H100=`90`.

## Classic make build

From `lammps/src`:

```bash
make yes-USER-NEP-GPU
```

The classic make path still needs a machine makefile that knows how to compile
`nep_gpu_backend.cu` if `pair_style nep/gpu` is required.

## LAMMPS input

```lammps
pair_style  nep/gpu
pair_coeff  * * nep.txt C
```

Run one MPI rank per GPU for the GPU style.
