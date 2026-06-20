/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   GPUMD/NEP CPU bridge pair style
------------------------------------------------------------------------- */

#include "pair_nep_gpumd.h"

#include "atom.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "nep_gpumd.h"

#include <algorithm>
#include <cstring>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

PairNEPGPUMD::PairNEPGPUMD(LAMMPS *lmp) : Pair(lmp)
{
  restartinfo = 0;
  manybody_flag = 1;
  one_coeff = 1;
  centroidstressflag = CENTROID_AVAIL;
}

/* ---------------------------------------------------------------------- */

PairNEPGPUMD::~PairNEPGPUMD()
{
  if (copymode) return;

  clear_model();

  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
  }
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMD::clear_model()
{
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

void PairNEPGPUMD::compute(int eflag, int vflag)
{
  ev_init(eflag, vflag);

  if (vflag_atom)
    error->all(FLERR,
               "Pair style nep/gpumd supports centroid per-atom virial only; use compute "
               "centroid/stress/atom instead of compute stress/atom");

  double total_potential = 0.0;
  double total_virial[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  build_clean_neighbor_list();

  nep->compute_for_lammps(atom->nlocal, list->inum, list->ilist, clean_numneigh.data(),
                          clean_firstneigh.data(), atom->type, type_map, atom->x,
                          total_potential, total_virial, eflag_atom ? eatom : nullptr, atom->f,
                          cvflag_atom ? cvatom : nullptr);

  if (eflag_global) eng_vdwl += total_potential;
  if (vflag_global) {
    for (int i = 0; i < 6; ++i) virial[i] += total_virial[i];
  }
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMD::build_clean_neighbor_list()
{
  const int nall = atom->nlocal + atom->nghost;
  if (static_cast<int>(clean_numneigh.size()) < nall) {
    clean_numneigh.resize(nall, 0);
    clean_firstneigh.resize(nall, nullptr);
  } else {
    std::fill(clean_numneigh.begin(), clean_numneigh.begin() + nall, 0);
    std::fill(clean_firstneigh.begin(), clean_firstneigh.begin() + nall, nullptr);
  }

  int total_neighbors = 0;
  for (int ii = 0; ii < list->inum; ++ii) {
    const int i = list->ilist[ii];
    total_neighbors += list->numneigh[i];
  }
  clean_neighbors.resize(total_neighbors);

  int offset = 0;
  for (int ii = 0; ii < list->inum; ++ii) {
    const int i = list->ilist[ii];
    const int jnum = list->numneigh[i];
    clean_numneigh[i] = jnum;
    clean_firstneigh[i] = clean_neighbors.data() + offset;

    int *jlist = list->firstneigh[i];
    for (int jj = 0; jj < jnum; ++jj) clean_neighbors[offset + jj] = jlist[jj] & NEIGHMASK;
    offset += jnum;
  }
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMD::settings(int narg, char **)
{
  if (narg != 0) error->all(FLERR, "Illegal pair_style command");
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMD::coeff(int narg, char **arg)
{
  if (narg != atom->ntypes + 3)
    error->all(FLERR, "Incorrect args for pair coefficients");

  if (strcmp(arg[0], "*") != 0 || strcmp(arg[1], "*") != 0)
    error->all(FLERR, "Pair style nep/gpumd requires pair_coeff * *");

  if (!allocated) allocate();

  clear_model();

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
  cutoff = std::max(nep->paramb.rc_radial, nep->paramb.rc_angular);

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

void PairNEPGPUMD::init_style()
{
  if (!nep) error->all(FLERR, "Pair coefficients for nep/gpumd are not set");

  if (force->newton_pair == 0)
    error->all(FLERR, "Pair style nep/gpumd requires newton pair on");

  neighbor->add_request(this, NeighConst::REQ_FULL);
}

/* ---------------------------------------------------------------------- */

double PairNEPGPUMD::init_one(int i, int j)
{
  if (setflag[i][j] == 0)
    error->all(FLERR, "All pair coeffs are not set");

  return cutoff;
}

/* ---------------------------------------------------------------------- */

void PairNEPGPUMD::allocate()
{
  allocated = 1;
  const int n = atom->ntypes;
  memory->create(setflag, n + 1, n + 1, "pair:setflag");
  memory->create(cutsq, n + 1, n + 1, "pair:cutsq");
}
