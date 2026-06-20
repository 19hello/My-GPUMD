/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   GPUMD/NEP CPU bridge pair style
------------------------------------------------------------------------- */

#ifdef PAIR_CLASS
// clang-format off
PairStyle(nep/gpumd,PairNEPGPUMD);
// clang-format on
#else

#ifndef LMP_PAIR_NEP_GPUMD_H
#define LMP_PAIR_NEP_GPUMD_H

#include "pair.h"

#include <vector>

class NEP3;

namespace LAMMPS_NS {

class PairNEPGPUMD : public Pair {
 public:
  PairNEPGPUMD(class LAMMPS *);
  ~PairNEPGPUMD() override;

  void compute(int, int) override;
  void settings(int, char **) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;

 private:
  NEP3 *nep = nullptr;
  int *type_map = nullptr;
  char **elements = nullptr;
  char *potential_file = nullptr;
  double cutoff = 0.0;

  std::vector<int> clean_numneigh;
  std::vector<int *> clean_firstneigh;
  std::vector<int> clean_neighbors;

  void allocate();
  void clear_model();
  void build_clean_neighbor_list();
};

}    // namespace LAMMPS_NS

#endif
#endif
