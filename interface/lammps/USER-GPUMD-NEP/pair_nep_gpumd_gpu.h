/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   GPUMD/NEP GPU bridge pair style
------------------------------------------------------------------------- */

#ifdef PAIR_CLASS
// clang-format off
PairStyle(nep/gpumd/gpu,PairNEPGPUMDGPU);
// clang-format on
#else

#ifndef LMP_PAIR_NEP_GPUMD_GPU_H
#define LMP_PAIR_NEP_GPUMD_GPU_H

#include "pair.h"

#include <vector>

class NEP3;
struct NEPGPUMDGPUModel;

namespace LAMMPS_NS {

class PairNEPGPUMDGPU : public Pair {
 public:
  PairNEPGPUMDGPU(class LAMMPS *);
  ~PairNEPGPUMDGPU() override;

  void compute(int, int) override;
  void settings(int, char **) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;

 private:
  NEP3 *nep = nullptr;
  NEPGPUMDGPUModel *gpu_model = nullptr;
  int *type_map = nullptr;
  char **elements = nullptr;
  char *potential_file = nullptr;
  double cutoff = 0.0;
  int device_id = -1;

  std::vector<int> mapped_type;
  std::vector<double> x_soa;
  std::vector<double> y_soa;
  std::vector<double> z_soa;
  std::vector<int> nn_radial;
  std::vector<int> nn_angular;
  std::vector<int> nl_radial;
  std::vector<int> nl_angular;
  std::vector<double> gpu_potential;
  std::vector<double> gpu_force;
  std::vector<double> gpu_virial;

  void allocate();
  void clear_model();
  void bind_device();
  void build_gpu_inputs(int &max_radial, int &max_angular);
  void fail_if_backend_error(int status, const char *where, const char *message);
};

}    // namespace LAMMPS_NS

#endif
#endif
