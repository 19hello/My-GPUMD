/* ----------------------------------------------------------------------
   LAMMPS - GPUMD/NEP GPU bridge pair style
------------------------------------------------------------------------- */

#include "pair_nep_gpumd_gpu.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "nep_gpumd.h"
#include "nep_gpumd_gpu_backend.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <mpi.h>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

#ifndef LAMMPS_GPUMD_NEP_GPU
int nep_gpumd_gpu_select_device(int, int *, char *message, int message_size)
{
  snprintf(message, message_size, "LAMMPS was built without -D GPUMD_NEP_GPU=on");
  return 1;
}

NEPGPUMDGPUModel *nep_gpumd_gpu_create(const NEP3 *, char *message, int message_size)
{
  snprintf(message, message_size, "LAMMPS was built without -D GPUMD_NEP_GPU=on");
  return nullptr;
}

void nep_gpumd_gpu_destroy(NEPGPUMDGPUModel *) {}

int nep_gpumd_gpu_compute(NEPGPUMDGPUModel *, int, int, int, int, const int *, const double *,
                          const double *, const double *, const int *, const int *, const int *,
                          const int *, NEPGPUMDGPUResult, char *message, int message_size)
{
  snprintf(message, message_size, "LAMMPS was built without -D GPUMD_NEP_GPU=on");
  return 1;
}
#endif

/* ---------------------------------------------------------------------- */

PairNEPGPUMDGPU::PairNEPGPUMDGPU(LAMMPS *lmp) : Pair(lmp)
{
  restartinfo = 0;
  manybody_flag = 1;
  one_coeff = 1;
  centroidstressflag = CENTROID_AVAIL;
}

/* ---------------------------------------------------------------------- */

PairNEPGPUMDGPU::~PairNEPGPUMDGPU()
{
  if (copymode) return;

  clear_model();

  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
  }
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::clear_model()
{
  nep_gpumd_gpu_destroy(gpu_model);
  gpu_model = nullptr;

  delete nep;
  nep = nullptr;

  delete[] type_map;
  type_map = nullptr;

  if (elements) {
    for (int i = 0; i < atom->ntypes; ++i) delete[] elements[i];
    delete[] elements;
    elements = nullptr;
  }

  delete[] potential_file;
  potential_file = nullptr;
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::fail_if_backend_error(int status, const char *where, const char *message)
{
  if (status) error->all(FLERR, "{}: {}", where, message);
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::bind_device()
{
  MPI_Comm node_comm;
  MPI_Comm_split_type(world, MPI_COMM_TYPE_SHARED, comm->me, MPI_INFO_NULL, &node_comm);
  int local_rank = 0;
  MPI_Comm_rank(node_comm, &local_rank);
  MPI_Comm_free(&node_comm);

  char message[512] = "";
  fail_if_backend_error(nep_gpumd_gpu_select_device(local_rank, &device_id, message, sizeof(message)),
                        "Cannot select GPU for nep/gpumd/gpu", message);
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::compute(int eflag, int vflag)
{
  ev_init(eflag, vflag);

  if (vflag_atom)
    error->all(FLERR,
               "Pair style nep/gpumd/gpu supports centroid per-atom virial only; use compute "
               "centroid/stress/atom instead of compute stress/atom");

  int max_radial = 0;
  int max_angular = 0;
  build_gpu_inputs(max_radial, max_angular);

  const int nlocal = atom->nlocal;
  const int nall = atom->nlocal + atom->nghost;
  gpu_potential.assign(nlocal, 0.0);
  gpu_force.assign(3 * nlocal, 0.0);
  gpu_virial.assign(9 * nlocal, 0.0);

  NEPGPUMDGPUResult result;
  result.potential = gpu_potential.data();
  result.force = gpu_force.data();
  result.virial = gpu_virial.data();

  char message[512] = "";
  fail_if_backend_error(nep_gpumd_gpu_compute(gpu_model, nlocal, nall, max_radial, max_angular,
                                              mapped_type.data(), x_soa.data(), y_soa.data(),
                                              z_soa.data(), nn_radial.data(), nl_radial.data(),
                                              nn_angular.data(), nl_angular.data(), result, message,
                                              sizeof(message)),
                        "GPU NEP compute failed", message);

  double total_potential = 0.0;
  double total_virial[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  for (int i = 0; i < nlocal; ++i) {
    atom->f[i][0] += gpu_force[i];
    atom->f[i][1] += gpu_force[nlocal + i];
    atom->f[i][2] += gpu_force[2 * nlocal + i];

    if (eflag_atom) eatom[i] += gpu_potential[i];
    total_potential += gpu_potential[i];

    total_virial[0] += gpu_virial[i + 0 * nlocal];
    total_virial[1] += gpu_virial[i + 1 * nlocal];
    total_virial[2] += gpu_virial[i + 2 * nlocal];
    total_virial[3] += gpu_virial[i + 3 * nlocal];
    total_virial[4] += gpu_virial[i + 4 * nlocal];
    total_virial[5] += gpu_virial[i + 5 * nlocal];

    if (cvflag_atom) {
      for (int k = 0; k < 9; ++k) cvatom[i][k] += gpu_virial[i + k * nlocal];
    }
  }

  if (eflag_global) eng_vdwl += total_potential;
  if (vflag_global) {
    for (int i = 0; i < 6; ++i) virial[i] += total_virial[i];
  }
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::build_gpu_inputs(int &max_radial, int &max_angular)
{
  const int nlocal = atom->nlocal;
  const int nall = atom->nlocal + atom->nghost;

  mapped_type.resize(nall);
  x_soa.resize(nall);
  y_soa.resize(nall);
  z_soa.resize(nall);
  for (int i = 0; i < nall; ++i) {
    mapped_type[i] = type_map[atom->type[i]];
    if (mapped_type[i] < 0) error->one(FLERR, "Atom type is mapped to NULL in nep/gpumd/gpu");
    x_soa[i] = atom->x[i][0];
    y_soa[i] = atom->x[i][1];
    z_soa[i] = atom->x[i][2];
  }

  std::vector<std::vector<int>> radial(nall);
  std::vector<std::vector<int>> angular(nall);
  std::vector<int> seen(nall, 0);
  const double rc_radial_sq = nep->paramb.rc_radial * nep->paramb.rc_radial;
  const double rc_angular_sq = nep->paramb.rc_angular * nep->paramb.rc_angular;

  const int list_count = list->inum + list->gnum;
  for (int ii = 0; ii < list_count; ++ii) {
    const int i = list->ilist[ii];
    if (i >= nall) continue;
    seen[i] = 1;
    int *jlist = list->firstneigh[i];
    const int jnum = list->numneigh[i];
    for (int jj = 0; jj < jnum; ++jj) {
      const int j = jlist[jj] & NEIGHMASK;
      if (j < 0 || j >= nall) error->one(FLERR, "Invalid neighbor index in nep/gpumd/gpu");
      const double dx = x_soa[j] - x_soa[i];
      const double dy = y_soa[j] - y_soa[i];
      const double dz = z_soa[j] - z_soa[i];
      const double rsq = dx * dx + dy * dy + dz * dz;
      if (rsq < rc_radial_sq) radial[i].push_back(j);
      if (rsq < rc_angular_sq) angular[i].push_back(j);
    }
  }

  for (int i = 0; i < nall; ++i) {
    if (!seen[i])
      error->all(FLERR, "Pair style nep/gpumd/gpu requires a ghost neighbor list for all atoms");
    std::sort(radial[i].begin(), radial[i].end());
    std::sort(angular[i].begin(), angular[i].end());
    radial[i].erase(std::unique(radial[i].begin(), radial[i].end()), radial[i].end());
    angular[i].erase(std::unique(angular[i].begin(), angular[i].end()), angular[i].end());
    max_radial = std::max(max_radial, static_cast<int>(radial[i].size()));
    max_angular = std::max(max_angular, static_cast<int>(angular[i].size()));
  }

  max_radial = std::max(max_radial, 1);
  max_angular = std::max(max_angular, 1);
  nn_radial.assign(nall, 0);
  nn_angular.assign(nall, 0);
  nl_radial.assign(nall * max_radial, 0);
  nl_angular.assign(nall * max_angular, 0);

  for (int i = 0; i < nall; ++i) {
    nn_radial[i] = radial[i].size();
    nn_angular[i] = angular[i].size();
    for (int k = 0; k < nn_radial[i]; ++k) nl_radial[i + k * nall] = radial[i][k];
    for (int k = 0; k < nn_angular[i]; ++k) nl_angular[i + k * nall] = angular[i][k];
  }

  if (nlocal == 0 && comm->me == 0)
    error->warning(FLERR, "Rank 0 owns no atoms in nep/gpumd/gpu; check weak-scaling partitioning");
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::settings(int narg, char **)
{
  if (narg != 0) error->all(FLERR, "Illegal pair_style command");
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::coeff(int narg, char **arg)
{
  if (narg != atom->ntypes + 3)
    error->all(FLERR, "Incorrect args for pair coefficients");

  if (strcmp(arg[0], "*") != 0 || strcmp(arg[1], "*") != 0)
    error->all(FLERR, "Pair style nep/gpumd/gpu requires pair_coeff * *");

  if (!allocated) allocate();

  clear_model();
  bind_device();

  const int ntypes = atom->ntypes;
  potential_file = new char[strlen(arg[2]) + 1];
  strcpy(potential_file, arg[2]);

  type_map = new int[ntypes + 1];
  elements = new char *[ntypes];
  for (int i = 0; i < ntypes; ++i) elements[i] = nullptr;
  type_map[0] = -1;
  for (int i = 1; i <= ntypes; ++i) {
    if (strcmp(arg[i + 2], "NULL") == 0) {
      type_map[i] = -1;
    } else {
      type_map[i] = i - 1;
      elements[i - 1] = new char[strlen(arg[i + 2]) + 1];
      strcpy(elements[i - 1], arg[i + 2]);
    }
  }

  nep = new NEP3();
  nep->init_from_file(potential_file, comm->me == 0);
  nep->update_type_map(ntypes, type_map, elements);

  if (nep->paramb.model_type != 0)
    error->all(FLERR, "Pair style nep/gpumd/gpu currently supports potential models only");
  if (nep->paramb.use_typewise_cutoff)
    error->all(FLERR, "Pair style nep/gpumd/gpu does not yet support typewise_cutoff NEP models");
  if (nep->zbl.enabled)
    error->all(FLERR, "Pair style nep/gpumd/gpu does not yet support zbl-enabled NEP models");

  cutoff = std::max(nep->paramb.rc_radial, nep->paramb.rc_angular);

  char message[512] = "";
  gpu_model = nep_gpumd_gpu_create(nep, message, sizeof(message));
  if (!gpu_model) error->all(FLERR, "Cannot create GPU NEP model: {}", message);

  int count = 0;
  for (int i = 1; i <= ntypes; ++i) {
    for (int j = i; j <= ntypes; ++j) {
      if (type_map[i] >= 0 && type_map[j] >= 0) {
        setflag[i][j] = setflag[j][i] = 1;
        cutsq[i][j] = cutsq[j][i] = cutoff * cutoff;
        ++count;
      } else {
        setflag[i][j] = setflag[j][i] = 0;
        cutsq[i][j] = cutsq[j][i] = 0.0;
      }
    }
  }

  if (count == 0) error->all(FLERR, "Incorrect args for pair coefficients");
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::init_style()
{
  if (!nep || !gpu_model) error->all(FLERR, "Pair coefficients for nep/gpumd/gpu are not set");

  if (force->newton_pair == 0)
    error->all(FLERR, "Pair style nep/gpumd/gpu requires newton pair on");

  comm->cutghostuser = std::max(comm->cutghostuser, 2.0 * cutoff);
  neighbor->add_request(this, NeighConst::REQ_FULL | NeighConst::REQ_GHOST);
}

/* ---------------------------------------------------------------------- */

double PairNEPGPUMDGPU::init_one(int i, int j)
{
  if (setflag[i][j] == 0) error->all(FLERR, "All pair coeffs are not set");

  return cutoff;
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMDGPU::allocate()
{
  allocated = 1;
  const int n = atom->ntypes;
  memory->create(setflag, n + 1, n + 1, "pair:setflag");
  memory->create(cutsq, n + 1, n + 1, "pair:cutsq");
}
