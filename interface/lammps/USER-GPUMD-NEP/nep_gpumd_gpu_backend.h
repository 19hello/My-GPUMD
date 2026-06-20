/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - GPUMD/NEP GPU backend interface
------------------------------------------------------------------------- */

#ifndef LMP_NEP_GPUMD_GPU_BACKEND_H
#define LMP_NEP_GPUMD_GPU_BACKEND_H

class NEP3;

struct NEPGPUMDGPUModel;

struct NEPGPUMDGPUResult {
  double *potential;
  double *force;
  double *virial;
};

int nep_gpumd_gpu_select_device(int local_rank, int *device_id, char *message, int message_size);
NEPGPUMDGPUModel *nep_gpumd_gpu_create(const NEP3 *nep, char *message, int message_size);
void nep_gpumd_gpu_destroy(NEPGPUMDGPUModel *model);
int nep_gpumd_gpu_compute(NEPGPUMDGPUModel *model, int nlocal, int nall, int max_radial,
                          int max_angular, const int *type, const double *x,
                          const double *y, const double *z, const int *nn_radial,
                          const int *nl_radial, const int *nn_angular,
                          const int *nl_angular, NEPGPUMDGPUResult result, char *message,
                          int message_size);

#endif
