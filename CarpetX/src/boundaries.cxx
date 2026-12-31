#include "boundaries.hxx"
// #include "timer.hxx"

#include <vect.hxx>

#include <AMReX.H>

// #include <omp.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <type_traits>
#include <vector>

namespace CarpetX {

// TODO: The algorithm below applies symmetry and boundary conditions
// in all directions "at once", and thus has to be able to apply
// multiple boundary conditions simultaneously. This adds complexity
// and makes the code slow to build.
//
// An alternative would be to apply symmetry and boundary conditions
// sequentially, first on faces, then edges, then corners. On edges
// and corners we would choose one (preferred) symmetry or boundary
// condition to be applied there. This would simplify the code, reduce
// build times, and also improve run time. It would not be necessary
// any more to run on edges or corners; instead, one could extend some
// of the faces to cover edges and corners.

////////////////////////////////////////////////////////////////////////////////

BoundaryCondition::BoundaryCondition(
    const GHExt::PatchData::LevelData::GroupData &groupdata,
    amrex::FArrayBox &dest)
    : groupdata(groupdata), patchdata(ghext->patchdata.at(groupdata.patch)),
      geom(patchdata.amrcore->Geom(groupdata.level)), dest(dest),
      imin{geom.Domain().smallEnd(0), geom.Domain().smallEnd(1),
           geom.Domain().smallEnd(2)},
      imax{geom.Domain().bigEnd(0) + 1 + !groupdata.indextype[0],
           geom.Domain().bigEnd(1) + 1 + !groupdata.indextype[1],
           geom.Domain().bigEnd(2) + 1 + !groupdata.indextype[2]},
      // Vertices are shifted outwards by 1/2 grid spacing
      xmin{geom.ProbLo(0) + CCTK_REAL(0.5) * groupdata.indextype[0] - 1,
           geom.ProbLo(1) + CCTK_REAL(0.5) * groupdata.indextype[1] - 1,
           geom.ProbLo(2) + CCTK_REAL(0.5) * groupdata.indextype[2] - 1},
      xmax{geom.ProbHi(0) - CCTK_REAL(0.5) * groupdata.indextype[0] + 1,
           geom.ProbHi(1) - CCTK_REAL(0.5) * groupdata.indextype[1] + 1,
           geom.ProbHi(2) - CCTK_REAL(0.5) * groupdata.indextype[2] + 1},
      dx{geom.CellSize(0), geom.CellSize(1), geom.CellSize(2)},
      dmin{dest.box().smallEnd(0), dest.box().smallEnd(1),
           dest.box().smallEnd(2)},
      dmax{dest.box().bigEnd(0) + 1, dest.box().bigEnd(1) + 1,
           dest.box().bigEnd(2) + 1},
      layout(dmin, dmax), destptr(dest.dataPtr()) {
  // static std::vector<Timer> timers = [&]() {
  //   std::vector<Timer> timers;
  //   timers.reserve(omp_get_max_threads());
  //   for (int t = 0; t < omp_get_max_threads(); ++t) {
  //     std::ostringstream buf;
  //     buf << "BoundaryCondition::BoundaryCondition#" << t;
  //     timers.emplace_back(buf.str());
  //   }
  //   return timers;
  // }();
  // Interval interval(timers.at(omp_get_thread_num()));

  // Check centering
  for (int d = 0; d < dim; ++d)
    assert((dest.box().type(d) == amrex::IndexType::CELL) ==
           groupdata.indextype[d]);

  // Ensure we have enough ghost zones
  // TODO: Implement this
  // for (int d = 0; d < dim; ++d)
  //   assert(... <= groupdata.nghostzones[d]);

  // Ensure the destination array is large enough
  for (int d = 0; d < dim; ++d) {
    assert(dest.box().smallEnd(d) <= dmin[d]);
    assert(dest.box().bigEnd(d) + 1 >= dmax[d]);
  }
}

namespace {
// Keep this wrapper and keep it noinline. With amrex::ParallelFor called
// directly, the compiler can form other fused multiply-adds in the Robin
// condition, which changes results in the last bits. Compare output bit for bit
// before removing it.
template <typename F>
CCTK_ATTRIBUTE_NOINLINE void run_parallel_for(const amrex::Box &box,
                                              const F &f) {
  amrex::ParallelFor(box, f);
}
} // namespace

template <bool HAS_ROBIN, bool HAS_LINEXTRAP, bool HAS_REFLECTION>
void BoundaryCondition::apply_non_dirichlet(
    const amrex::Box &box, const Arith::vect<int, dim> &inormal,
    const Arith::vect<int, dim> &src_offset,
    const Arith::vect<int, dim> &src_stride,
    const Arith::vect<bool, dim> &is_robin,
    const Arith::vect<bool, dim> &is_linextrap, const int cmin, const int cmax,
    const Arith::vect<CCTK_REAL, 20> &robin_values,
    const Arith::vect<CCTK_REAL, 20> &reflection_parities) const {
  CCTK_REAL *const destptr1 = destptr;
  run_parallel_for(
      box, [
#ifdef CCTK_DEBUG
               dmin = dmin, dmax = dmax,
#endif
               imin = imin, imax = imax, xmin = xmin, dx = dx, layout = layout,
               destptr = destptr1, inormal, src_offset, src_stride, is_robin,
               is_linextrap, cmin, cmax, robin_values,
               reflection_parities] CCTK_DEVICE(const int i, const int j,
                                                const int k)
               __attribute__((__always_inline__, __flatten__)) {
                 const Arith::vect<int, dim> dst{i, j, k};
                 Arith::vect<int, dim> src;
                 for (int d = 0; d < dim; ++d)
                   src[d] = src_offset[d] + src_stride[d] * dst[d];
#ifdef CCTK_DEBUG
                 assert(all(src >= dmin && src < dmax));
#endif
                 for (int comp = cmin; comp < cmax; ++comp) {
                   const CCTK_REAL robin_value = robin_values[comp];
                   const CCTK_REAL reflection_parity =
                       reflection_parities[comp];
                   const Loop::GF3D2<CCTK_REAL> var(layout,
                                                    destptr + comp * layout.np);
#ifdef CCTK_DEBUG
                   using std::isnan;
#endif
                   CCTK_REAL val = var(src);
#ifdef CCTK_DEBUG
                   assert(!isnan(val));
#endif
                   if constexpr (HAS_ROBIN) {
                     for (int d = 0; d < dim; ++d) {
                       if (is_robin[d]) {
                         using std::sqrt;
                         const auto xb = xmin + dst * dx;
                         const auto rb = sqrt(sum(pow2(xb)));
                         const auto xi = xmin + src * dx;
                         const auto ri = sqrt(sum(pow2(xi)));
                         const auto q = ri / rb;
                         val = robin_value + q * (val - robin_value);
                       }
                     }
                   }
                   if constexpr (HAS_LINEXTRAP) {
                     const CCTK_REAL val0 = var(src);
                     for (int d = 0; d < dim; ++d) {
                       if (is_linextrap[d]) {
                         Arith::vect<int, dim> src1 = src;
                         src1[d] -= inormal[d];
                         if (src1[d] >= imin[d] && src1[d] < imax[d]) {
#ifdef CCTK_DEBUG
                           assert(src1[d] >= dmin[d] && src1[d] < dmax[d]);
#endif
                           const CCTK_REAL grad = val0 - var(src1);
                           val +=
                               CCTK_REAL(inormal[d] * (dst[d] - src[d])) * grad;
                         }
                       }
                     }
                   }
#ifdef CCTK_DEBUG
                   for (int d = 0; d < dim; ++d)
                     assert(dst[d] >= dmin[d] && dst[d] < dmax[d]);
#endif
                   if constexpr (HAS_REFLECTION)
                     val *= reflection_parity;
#ifdef CCTK_DEBUG
                   assert(!isnan(val));
#endif
                   var.store(dst, val);
                 }
               });
}

void BoundaryCondition::apply_on_face(
    const Arith::vect<int, dim> &inormal) const {
  assert(!all(inormal == 0));

  using std::max, std::min;
  Arith::vect<int, dim> bmin, bmax;
  for (int d = 0; d < dim; ++d) {
    if (inormal[d] < 0) {
      bmin[d] = dmin[d];
      bmax[d] = min(dmax[d], imin[d]);
    } else if (inormal[d] > 0) {
      bmin[d] = max(dmin[d], imax[d]);
      bmax[d] = dmax[d];
    } else {
      bmin[d] = max(dmin[d], imin[d]);
      bmax[d] = min(dmax[d], imax[d]);
    }
  }
  for (int d = 0; d < dim; ++d)
    if (bmax[d] <= bmin[d])
      return;

  Arith::vect<symmetry_t, dim> symmetries;
  Arith::vect<boundary_t, dim> boundaries;
  for (int d = 0; d < dim; ++d) {
    if (inormal[d] == 0) {
      symmetries[d] = symmetry_t::none;
      boundaries[d] = boundary_t::none;
    } else {
      const int f = inormal[d] > 0;
      const symmetry_t sym = patchdata.symmetries[f][d];
      const boundary_t bnd = groupdata.boundaries[f][d];
      if ((sym == symmetry_t::none && bnd == boundary_t::none) ||
          (sym == symmetry_t::interpatch && bnd == boundary_t::none) ||
          sym == symmetry_t::periodic) {
        symmetries[d] = symmetry_t::none;
        boundaries[d] = boundary_t::none;
      } else if (sym == symmetry_t::reflection) {
        symmetries[d] = symmetry_t::reflection;
        boundaries[d] = boundary_t::none;
      } else if (bnd == boundary_t::dirichlet ||
                 bnd == boundary_t::linear_extrapolation ||
                 bnd == boundary_t::neumann || bnd == boundary_t::robin) {
        symmetries[d] = symmetry_t::none;
        boundaries[d] = bnd;
      } else {
#pragma omp critical
        CCTK_ERROR("internal error");
      }
    }
  }

  constexpr int maxncomps = 20;
  const int ncomps = dest.nComp();
  if (CCTK_BUILTIN_EXPECT(ncomps > maxncomps, false))
    CCTK_VERROR("Internal error: Found ncomps=%d, maxncomps=%d when applying "
                "boundary conditions",
                ncomps, maxncomps);

  if (all(symmetries == symmetry_t::none && boundaries == boundary_t::none))
    return;

  const amrex::Box box(amrex::IntVect(bmin[0], bmin[1], bmin[2]),
                       amrex::IntVect(bmax[0] - 1, bmax[1] - 1, bmax[2] - 1));

  if (any(boundaries == boundary_t::dirichlet)) {
    Arith::vect<CCTK_REAL, maxncomps> dirichlet_values;
    for (int comp = 0; comp < ncomps; ++comp)
      dirichlet_values[comp] = groupdata.dirichlet_values.at(comp);
    CCTK_REAL *const destptr1 = destptr;
    amrex::ParallelFor(
        box, [
#ifdef CCTK_DEBUG
                 dmin = dmin, dmax = dmax,
#endif
                 layout = layout, destptr = destptr1, cmin = 0, cmax = ncomps,
                 dirichlet_values] CCTK_DEVICE(const int i, const int j,
                                               const int k)
                 __attribute__((__always_inline__, __flatten__)) {
                   const Arith::vect<int, dim> dst{i, j, k};
#ifdef CCTK_DEBUG
                   for (int d = 0; d < dim; ++d)
                     assert(dst[d] >= dmin[d] && dst[d] < dmax[d]);
                   using std::isnan;
#endif
                   for (int comp = cmin; comp < cmax; ++comp) {
                     const Loop::GF3D2<CCTK_REAL> var(
                         layout, destptr + comp * layout.np);
                     const CCTK_REAL val = dirichlet_values[comp];
#ifdef CCTK_DEBUG
                     assert(!isnan(val));
#endif
                     var.store(dst, val);
                   }
                 });
    return;
  }

  // Collapse the 6 per-axis BC/symmetry modes into an affine source map
  // src[d] = src_offset[d] + src_stride[d] * dst[d].
  Arith::vect<int, dim> src_offset{0, 0, 0}, src_stride{1, 1, 1};
  Arith::vect<bool, dim> is_robin{false, false, false};
  Arith::vect<bool, dim> is_linextrap{false, false, false};
  for (int d = 0; d < dim; ++d) {
    if (boundaries[d] == boundary_t::neumann ||
        boundaries[d] == boundary_t::linear_extrapolation ||
        boundaries[d] == boundary_t::robin) {
      assert(inormal[d] != 0);
      const int s = inormal[d] < 0 ? imin[d] : imax[d] - 1;
      if (inormal[d] < 0) {
        assert(s < dmax[d]);
        if (boundaries[d] == boundary_t::linear_extrapolation)
          assert(s - inormal[d] < dmax[d]);
      } else {
        assert(s >= dmin[d]);
        if (boundaries[d] == boundary_t::linear_extrapolation)
          assert(s - inormal[d] >= dmin[d]);
      }
      src_offset[d] = s;
      src_stride[d] = 0;
      is_robin[d] = boundaries[d] == boundary_t::robin;
      is_linextrap[d] = boundaries[d] == boundary_t::linear_extrapolation;
    } else if (symmetries[d] == symmetry_t::reflection) {
      assert(inormal[d] != 0);
      const int ro = inormal[d] < 0
                         ? 2 * imin[d] - groupdata.indextype.at(d)
                         : 2 * (imax[d] - 1) + groupdata.indextype.at(d);
      if (inormal[d] < 0)
        assert(ro - bmin[d] < dmax[d]);
      else
        assert(ro - (bmax[d] - 1) >= dmin[d]);
      src_offset[d] = ro;
      src_stride[d] = -1;
    }
  }

  Arith::vect<CCTK_REAL, maxncomps> robin_values;
  for (int comp = 0; comp < ncomps; ++comp)
    robin_values[comp] = groupdata.robin_values.at(comp);

  Arith::vect<CCTK_REAL, maxncomps> reflection_parities;
  for (int comp = 0; comp < ncomps; ++comp) {
    CCTK_REAL reflection_parity = +1;
    for (int d = 0; d < dim; ++d)
      if (symmetries[d] == symmetry_t::reflection)
        reflection_parity *= groupdata.parities.at(comp).at(d);
    using std::fabs;
    assert(fabs(reflection_parity) == 1);
    reflection_parities[comp] = reflection_parity;
  }

  const int mask = (any(is_robin) ? 1 : 0) | (any(is_linextrap) ? 2 : 0) |
                   (any(symmetries == symmetry_t::reflection) ? 4 : 0);
  switch (mask) {
  case 0:
    apply_non_dirichlet<false, false, false>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 1:
    apply_non_dirichlet<true, false, false>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 2:
    apply_non_dirichlet<false, true, false>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 3:
    apply_non_dirichlet<true, true, false>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 4:
    apply_non_dirichlet<false, false, true>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 5:
    apply_non_dirichlet<true, false, true>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 6:
    apply_non_dirichlet<false, true, true>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  case 7:
    apply_non_dirichlet<true, true, true>(
        box, inormal, src_offset, src_stride, is_robin, is_linextrap, 0, ncomps,
        robin_values, reflection_parities);
    break;
  default:
    assert(0);
  }
}

void BoundaryCondition::apply() const {
  for (int nk = -1; nk <= +1; ++nk)
    for (int nj = -1; nj <= +1; ++nj)
      for (int ni = -1; ni <= +1; ++ni)
        if (ni != 0 || nj != 0 || nk != 0)
          apply_on_face({ni, nj, nk});
}

} // namespace CarpetX
