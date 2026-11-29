//========================================================================================
// AthenaK problem generator for the GLM/CT comparison suite (sherlock_mhd).
// Builds the initial state from <problem>/spec_file written by tools/write_spec.jl, using
// the shared port in abel_problems.hpp. Mesh must be the periodic unit cube with nx1 = N
// (and nx2 = N, nx3 = N or 1 for planar problems).
// Build: copied into athenak/src/pgen/ with abel_problems.hpp; cmake -D PROBLEM=abel_suite.
//========================================================================================
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "mhd/mhd.hpp"
#include "pgen/pgen.hpp"
#include "abel_problems.hpp"

namespace {
void LoopRefinement(MeshBlockPack *pack) {
  const auto *mesh = pack->pmesh;
  auto &flags = mesh->pmr->refine_flag;
  const int first = mesh->gids_eachrank[global_variable::my_rank];
  const bool active = (mesh->time >= 0.10 && mesh->time < 0.40);
  for (int m = 0; m < pack->nmb_thispack; ++m) {
    const auto region = pack->pmb->mb_size.h_view(m);
    const bool stripe = region.x1max > 0.75 && region.x1min < 0.875;
    flags.h_view(first+m) = (active && stripe) ? 1 : -1;
  }
}

class StateFile {
 public:
  StateFile(const std::string &path, std::size_t count) : bytes_(count*sizeof(float)) {
    int fd = open(path.c_str(), O_RDONLY);
    struct stat statbuf;
    if (fd < 0 || fstat(fd, &statbuf) != 0 ||
        static_cast<std::size_t>(statbuf.st_size) != bytes_) {
      std::cerr << "Cannot read common initial state " << path << " (" << bytes_
                << " bytes expected)\n";
      std::exit(EXIT_FAILURE);
    }
    void *view = mmap(nullptr, bytes_, PROT_READ, MAP_PRIVATE, fd, 0);
    close(fd);
    if (view == MAP_FAILED) {
      std::cerr << "Cannot map common initial state " << path << '\n';
      std::exit(EXIT_FAILURE);
    }
    data_ = static_cast<const float *>(view);
  }
  ~StateFile() { munmap(const_cast<float *>(data_), bytes_); }
  StateFile(const StateFile &) = delete;
  StateFile &operator=(const StateFile &) = delete;
  float operator[](std::size_t i) const { return data_[i]; }

 private:
  std::size_t bytes_;
  const float *data_;
};

void LoadCommonState(MeshBlockPack *pack, const std::string &prefix, int n) {
  const auto cells = static_cast<std::size_t>(n)*n*n;
  const StateFile state(prefix + ".state", 9*cells);
  const StateFile bx(prefix + ".face1", cells), by(prefix + ".face2", cells),
                  bz(prefix + ".face3", cells);
  auto &mhd = *pack->pmhd;
  auto u = Kokkos::create_mirror_view(mhd.u0);
  auto x1 = Kokkos::create_mirror_view(mhd.b0.x1f);
  auto x2 = Kokkos::create_mirror_view(mhd.b0.x2f);
  auto x3 = Kokkos::create_mirror_view(mhd.b0.x3f);
  const auto bounds = pack->pmesh->mb_indcs;
  const auto index = [n](int i, int j, int k) {
    return (static_cast<std::size_t>(k % n)*n + j % n)*n + i % n;
  };
  for (int m = 0; m < pack->nmb_thispack; ++m) {
    const auto loc = pack->pmb->mb_size.h_view(m);
    const int i0 = std::lround(loc.x1min*n), j0 = std::lround(loc.x2min*n),
              k0 = std::lround(loc.x3min*n);
    for (int k = bounds.ks; k <= bounds.ke; ++k) {
      for (int j = bounds.js; j <= bounds.je; ++j) {
        for (int i = bounds.is; i <= bounds.ie; ++i) {
          const int a = i0+i-bounds.is, b = j0+j-bounds.js, c = k0+k-bounds.ks;
          const auto q = index(a,b,c);
          for (int v = IDN; v <= IEN; ++v) u(m,v,k,j,i) = state[v*cells+q];
          x1(m,k,j,i) = bx[q];
          x2(m,k,j,i) = by[q];
          x3(m,k,j,i) = bz[q];
          if (i == bounds.ie) x1(m,k,j,i+1) = bx[index(a+1,b,c)];
          if (j == bounds.je) x2(m,k,j+1,i) = by[index(a,b+1,c)];
          if (k == bounds.ke) x3(m,k+1,j,i) = bz[index(a,b,c+1)];
        }
      }
    }
  }
  Kokkos::deep_copy(mhd.u0, u);
  Kokkos::deep_copy(mhd.b0.x1f, x1);
  Kokkos::deep_copy(mhd.b0.x2f, x2);
  Kokkos::deep_copy(mhd.b0.x3f, x3);
}

Real thermal_relaxation_time = 0.0;

void RelaxTemperature(Mesh *mesh, const Real dt) {
  auto *pack = mesh->pmb_pack;
  auto &mhd = *pack->pmhd;
  const auto bounds = mesh->mb_indcs;
  const Real gamma = mhd.peos->eos_data.gamma;
  const Real fraction = -std::expm1(-dt/thermal_relaxation_time);
  const Real target_per_mass = 1.0/(gamma*(gamma-1.0));  // target sound speed 1
  auto u = mhd.u0;
  auto b = mhd.b0;
  par_for("abel_relax_temperature", DevExeSpace(), 0, pack->nmb_thispack-1,
          bounds.ks, bounds.ke, bounds.js, bounds.je, bounds.is, bounds.ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    const Real rho = u(m,IDN,k,j,i);
    const Real m1 = u(m,IM1,k,j,i), m2 = u(m,IM2,k,j,i), m3 = u(m,IM3,k,j,i);
    const Real bx = 0.5*(b.x1f(m,k,j,i)+b.x1f(m,k,j,i+1));
    const Real by = 0.5*(b.x2f(m,k,j,i)+b.x2f(m,k,j+1,i));
    const Real bz = 0.5*(b.x3f(m,k,j,i)+b.x3f(m,k+1,j,i));
    const Real wanted = rho*target_per_mass + 0.5*((m1*m1+m2*m2+m3*m3)/rho
                                                  + bx*bx+by*by+bz*bz);
    u(m,IEN,k,j,i) += fraction*(wanted-u(m,IEN,k,j,i));
  });
}
}  // namespace

void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  if (pin->GetOrAddBoolean("problem", "loop_refinement", false)) {
    user_ref_func = LoopRefinement;
  }
  if (user_srcs) {
    thermal_relaxation_time = pin->GetReal("problem", "thermal_relaxation_time");
    if (!(thermal_relaxation_time > 0.0)) {
      std::cerr << "thermal_relaxation_time must be positive\n";
      std::exit(EXIT_FAILURE);
    }
    user_srcs_func = RelaxTemperature;
  }
  if (restart) return;
  MeshBlockPack *pmbp = pmy_mesh_->pmb_pack;
  if (pmbp->pmhd == nullptr) {
    std::cout << "### FATAL ERROR: abel_suite requires an <mhd> block" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  const abel::Spec spec = abel::ReadSpec(pin->GetString("problem", "spec_file"));
  auto &ms = pmy_mesh_->mesh_size;
  if (pmy_mesh_->mesh_indcs.nx1 != spec.n || ms.x1min != 0.0 || ms.x1max != 1.0) {
    std::cout << "### FATAL ERROR: abel_suite mesh must be [0,1] with nx1 = spec n = "
              << spec.n << std::endl;
    std::exit(EXIT_FAILURE);
  }
  const Real gamma = pmbp->pmhd->peos->eos_data.gamma;
  if (std::abs(gamma - spec.gamma) > (sizeof(Real) == 4 ? 1e-6 : 1e-12)) {   // Real = float: gamma as read differs by rounding
    std::cout << "### FATAL ERROR: <mhd> gamma " << gamma << " differs from spec gamma "
              << spec.gamma << std::endl;
    std::exit(EXIT_FAILURE);
  }

  if (pin->DoesParameterExist("problem", "state_prefix")) {
    const auto bounds = pmy_mesh_->mesh_indcs;
    if (bounds.nx2 != spec.n || bounds.nx3 != spec.n) {
      std::cerr << "The common decay state requires a cubic mesh\n";
      std::exit(EXIT_FAILURE);
    }
    LoadCommonState(pmbp, pin->GetString("problem", "state_prefix"), spec.n);
    return;
  }

  auto &indcs = pmy_mesh_->mb_indcs;
  int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je, ks = indcs.ks, ke = indcs.ke;
  const int n = spec.n;
  auto &u0 = pmbp->pmhd->u0;
  auto &b0 = pmbp->pmhd->b0;
  auto &size = pmbp->pmb->mb_size;

  // Global (0-based) index of local cell q in a block starting at xmin.
  par_for("abel_faces", DevExeSpace(), 0, (pmbp->nmb_thispack-1), ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    int gi = static_cast<int>(std::lround(size.d_view(m).x1min*n)) + (i - is);
    int gj = static_cast<int>(std::lround(size.d_view(m).x2min*n)) + (j - js);
    int gk = static_cast<int>(std::lround(size.d_view(m).x3min*n)) + (k - ks);
    b0.x1f(m, k, j, i) = abel::FaceB(spec, 0, gi, gj, gk);
    b0.x2f(m, k, j, i) = abel::FaceB(spec, 1, gi, gj, gk);
    b0.x3f(m, k, j, i) = abel::FaceB(spec, 2, gi, gj, gk);
    if (i == ie) b0.x1f(m, k, j, i+1) = abel::FaceB(spec, 0, gi+1, gj, gk);
    if (j == je) b0.x2f(m, k, j+1, i) = abel::FaceB(spec, 1, gi, gj+1, gk);
    if (k == ke) b0.x3f(m, k+1, j, i) = abel::FaceB(spec, 2, gi, gj, gk+1);
  });

  par_for("abel_cells", DevExeSpace(), 0, (pmbp->nmb_thispack-1), ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    int gi = static_cast<int>(std::lround(size.d_view(m).x1min*n)) + (i - is);
    int gj = static_cast<int>(std::lround(size.d_view(m).x2min*n)) + (j - js);
    int gk = static_cast<int>(std::lround(size.d_view(m).x3min*n)) + (k - ks);
    abel::Cell c = abel::CellAverage(spec, gi, gj, gk);
    Real bx = 0.5*(b0.x1f(m, k, j, i) + b0.x1f(m, k, j, i+1));
    Real by = 0.5*(b0.x2f(m, k, j, i) + b0.x2f(m, k, j+1, i));
    Real bz = 0.5*(b0.x3f(m, k, j, i) + b0.x3f(m, k+1, j, i));
    u0(m, IDN, k, j, i) = c.rho;
    u0(m, IM1, k, j, i) = c.m[0];
    u0(m, IM2, k, j, i) = c.m[1];
    u0(m, IM3, k, j, i) = c.m[2];
    u0(m, IEN, k, j, i) = c.ehydro + 0.5*(bx*bx + by*by + bz*bz);
  });
}
