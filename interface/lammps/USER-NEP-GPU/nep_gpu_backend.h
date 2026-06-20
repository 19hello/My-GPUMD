/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - NEP_GPU GPU backend interface
------------------------------------------------------------------------- */

#ifndef LMP_NEP_GPU_BACKEND_H
#define LMP_NEP_GPU_BACKEND_H

class NEP3;

struct NEPGPUModel;

struct NEPGPUResult {
  double *potential;
  double *force;
  double *virial;
};

int nep_gpu_select_device(int local_rank, int *device_id, char *message, int message_size);
NEPGPUModel *nep_gpu_create(const NEP3 *nep, char *message, int message_size);
void nep_gpu_destroy(NEPGPUModel *model);
int nep_gpu_compute(NEPGPUModel *model, int nlocal, int nall, int max_radial,
                          int max_angular, const int *type, const double *x,
                          const double *y, const double *z, const int *nn_radial,
                          const int *nl_radial, const int *nn_angular,
                          const int *nl_angular, NEPGPUResult result, char *message,
                          int message_size);

#endif
