# GPUMD NEP LAMMPS Interface

This directory packages the GPUMD NEP LAMMPS bridge in the same layout used by
NEP_CPU's `interface/lammps` package.

## Pair styles

- `pair_style nep/gpumd`: CPU bridge using the GPUMD-derived `NEP3` parser and
  LAMMPS full neighbor lists.
- `pair_style nep/gpumd/gpu`: CUDA bridge that uses LAMMPS MPI/domain
  decomposition and executes the NEP descriptor/force kernels on one GPU per
  MPI rank.

## Files

- `USER-GPUMD-NEP.cmake`: LAMMPS CMake package hook.
- `USER-GPUMD-NEP/Install.sh`: classic LAMMPS package install script.
- `USER-GPUMD-NEP/pair_nep_gpumd.*`: CPU pair style.
- `USER-GPUMD-NEP/pair_nep_gpumd_gpu.*`: GPU pair style.
- `USER-GPUMD-NEP/nep_gpumd.*`: lightweight GPUMD NEP model/parser used by
  both pair styles.
- `USER-GPUMD-NEP/nep_gpumd_gpu.*`: CUDA backend for `nep/gpumd/gpu`.
- `USER-GPUMD-NEP/utilities/nep_utilities.cuh`: GPUMD device helper routines.

## CMake build

Copy or symlink this package into a LAMMPS source tree:

```bash
cp -r interface/lammps/USER-GPUMD-NEP /path/to/lammps/src/
cp interface/lammps/USER-GPUMD-NEP.cmake /path/to/lammps/cmake/Modules/Packages/
```

Configure the CPU bridge only:

```bash
cmake -S /path/to/lammps/cmake -B build-lammps-nep \
  -D PKG_USER-GPUMD-NEP=ON
```

Configure with the CUDA backend:

```bash
cmake -S /path/to/lammps/cmake -B build-lammps-nep-gpu \
  -D PKG_USER-GPUMD-NEP=ON \
  -D GPUMD_NEP_GPU=ON \
  -D CMAKE_CUDA_ARCHITECTURES=80
```

Use the right CUDA architecture for the GPU: V100=`70`, A100=`80`, H100=`90`.

## Classic make build

From `lammps/src`:

```bash
make yes-USER-GPUMD-NEP
```

The classic make path still needs a machine makefile that knows how to compile
`nep_gpumd_gpu.cu` if `pair_style nep/gpumd/gpu` is required.

## LAMMPS input

```lammps
pair_style  nep/gpumd/gpu
pair_coeff  * * nep.txt C
```

For CPU:

```lammps
pair_style  nep/gpumd
pair_coeff  * * nep.txt C
```

Run one MPI rank per GPU for the GPU style.
