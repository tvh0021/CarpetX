#include "fillpatch.hxx"
#include "schedule.hxx"

#include <cstddef>
#include <utility>
#include <vector>

#include <AMReX_FillPatchUtil.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_Version.H>

namespace CarpetX {

using namespace amrex;
#if AMREX_RELEASE_NUMBER >= 240500
using namespace amrex::detail;
#endif

// The code in this file is written in a "coroutine style"
// <https://en.wikipedia.org/wiki/Coroutine>. That is, each function
// returns another function that describes what to do next. This
// allows the caller to interleave many function calls, for example to
// schedule many calls to `MPI_Irecv` and `MPI_Isend` simultaneously.
//
// This programming style is obviously quite tedious. C++20 will have
// special support for this via `co_yield` etc.
// <https://en.cppreference.com/w/cpp/coroutine>, and the functions in
// this file will then look like normal functions.
//
// Coroutines were popularized in the "Modula" language in the 1980s.
// Welcome to the future, C++, you're only 40 years behind.

// The two copies of a point on a periodic boundary are separate values (see
// FillPatch_Sync). A point to be filled can lie on such a boundary plane; both
// copies are then valid sources for it, and one copy operation with the full
// periodicity picks either (on GPUs a different one from run to run). If it
// picks the opposite side's copy, the two copies feed each other and their
// difference grows from rounding. So shift only along the directions in which
// the point lies outside the domain: copy once for every subset of the periodic
// directions, larger subsets first, and the last copy that reaches a point is
// the one for exactly those directions. The last entry does not shift along any
// of them.
//
// `dirs` are the periodic directions with shared points. The other periodic
// directions have no shared points and are always shifted.
static std::vector<Periodicity>
PeriodicCopyOrder(const Geometry &geom, const std::vector<int> &dirs) {
  std::vector<Periodicity> order;
  const int nsubsets = 1 << dirs.size();
  for (int size = dirs.size(); size >= 0; --size)
    for (int subset = 0; subset < nsubsets; ++subset) {
      IntVect period = geom.periodicity().intVect();
      int count = 0;
      for (std::size_t n = 0; n < dirs.size(); ++n)
        if (subset & (1 << n))
          ++count;
        else
          period[dirs[n]] = 0;
      if (count == size)
        order.push_back(Periodicity(period));
    }
  return order;
}

// Fill the ghosts of a field with shared points on a periodic domain, see
// PeriodicCopyOrder. A face-centred field needs two fills, an edge-centred one
// four and a vertex-centred one eight.
static void FillPeriodicGhosts(MultiFab &mfab, const Geometry &geom) {
  std::vector<int> dirs;
  for (int d = 0; d < 3; ++d)
    if (geom.isPeriodic(d) && mfab.ixType().nodeCentered(d))
      dirs.push_back(d);
  for (const Periodicity &period : PeriodicCopyOrder(geom, dirs))
    mfab.FillBoundary(0, mfab.nComp(), mfab.nGrowVect(), period);
}

// The periodic directions in which `ba`, grown by `nghosts`, reaches a boundary
// plane with shared points. In the other directions a copy into this region has
// only one source for each point.
static std::vector<int> SharedPeriodicDirections(const BoxArray &ba,
                                                 const IntVect &nghosts,
                                                 const Geometry &geom) {
  std::vector<int> dirs;
  if (!geom.isAnyPeriodic() || ba.ixType().cellCentered())
    return dirs;
  const Box domain = convert(geom.Domain(), ba.ixType());
  const Box region = grow(ba.minimalBox(), nghosts);
  for (int d = 0; d < 3; ++d)
    if (geom.isPeriodic(d) && ba.ixType().nodeCentered(d) &&
        (region.smallEnd(d) <= domain.smallEnd(d) ||
         region.bigEnd(d) >= domain.bigEnd(d)))
      dirs.push_back(d);
  return dirs;
}

// Copy the valid points of `src` into `dst` and `nghosts` of its ghosts, across
// periodic boundaries as well. A point of `dst` on a periodic boundary plane
// takes its own side's copy if `src` has one, and the opposite side's copy
// otherwise, see PeriodicCopyOrder. Without shared points on a periodic
// boundary this is a single copy with the full periodicity. The last copy is
// submitted to `tasks` if given, or done at once between equal boxes. Otherwise
// the caller must call ParallelCopy_finish.
static void PeriodicCopy_nowait(MultiFab &dst, const MultiFab &src,
                                const IntVect &nghosts, const Geometry &geom,
                                task_manager *const tasks = nullptr) {
  const std::vector<Periodicity> order =
      PeriodicCopyOrder(
          geom, SharedPeriodicDirections(dst.boxArray(), nghosts, geom));
  if (order.size() > 1)
    synchronize(); // the caller may have left kernels running
  for (std::size_t n = 0; n + 1 < order.size(); ++n)
    dst.ParallelCopy(src, 0, 0, dst.nComp(),
                     IntVect{0} /* don't use source ghosts */, nghosts,
                     order[n]);
  if (tasks) {
    // As in ParallelCopy, equal boxes are copied onto each other. The regions
    // of getCPC would also give a shared point the neighbour's value.
    if (nghosts == IntVect{0} && !order.back().isAnyPeriodic() &&
        dst.boxArray() == src.boxArray() &&
        dst.DistributionMap() == src.DistributionMap()) {
      synchronize(); // the caller may have left kernels running
      MultiFab::Copy(dst, src, 0, 0, dst.nComp(), 0);
      synchronize(); // no other wait follows if nothing is submitted
      return;
    }
    tasks->submit_copy(dst, src,
                       dst.getCPC(nghosts, src, IntVect{0}, order.back()));
    return;
  }
  dst.ParallelCopy_nowait(src, 0, 0, dst.nComp(),
                          IntVect{0} /* don't use source ghosts */, nghosts,
                          order.back());
}

// Copy the valid points of the coarse level into a buffer for prolongation
static void CopyCoarsePatch_nowait(MultiFab &patch, const MultiFab &cmfab,
                                   const Geometry &cgeom,
                                   task_manager *const tasks = nullptr) {
  PeriodicCopy_nowait(patch, cmfab, patch.nGrowVect(), cgeom, tasks);
}

// Same-level ghost exchange, see FillPatch_Sync. Returns whether the ghosts
// across periodic boundaries are left to FillPeriodicGhosts.
static bool SubmitSameLevelCopy(task_manager &tasks, MultiFab &mfab,
                                const Geometry &geom) {
  const bool seam_exempt = geom.isAnyPeriodic() && !mfab.is_cell_centered();
  // The regions of FillBoundaryAndSync
  tasks.submit_copy(mfab, mfab,
                    mfab.getFB(mfab.nGrowVect(),
                               seam_exempt ? Periodicity::NonPeriodic()
                                           : geom.periodicity(),
                               /*cross=*/false,
                               /*enforce_periodicity_only=*/false,
                               /*override_sync=*/true));
  return seam_exempt;
}

void FillPatch_Sync(task_manager &tasks2,
                    const GHExt::PatchData::LevelData::GroupData &groupdata,
                    MultiFab &mfab, const Geometry &geom) {
  assert(!groupdata.mfab.empty());
  // Boxes that share a face, edge or vertex each store their own copy of the
  // nodal points on it. FillBoundary fills ghosts but never touches these
  // valid copies, so a rounding difference between them survives every sync
  // and can grow. FillBoundaryAndSync also overwrites each shared valid point
  // with the copy held by the lowest-numbered box, in the same exchange.
  // Cell-centred data has no shared points and is unaffected.
  // On a periodic domain, the two copies of a point on the periodic boundary
  // are not reconciled: a field that is not periodic, such as a vector
  // potential with a linear part for a mean magnetic field, differs there on
  // purpose, and one value would erase that jump. FillPeriodicGhosts then
  // fills the ghosts so that a ghost point on a periodic boundary plane takes
  // its own side's copy.
  const bool seam_exempt = SubmitSameLevelCopy(tasks2, mfab, geom);
  tasks2.submit_serially([&groupdata, &mfab, &geom, seam_exempt]() {
    if (seam_exempt)
      FillPeriodicGhosts(mfab, geom);
    groupdata.apply_boundary_conditions(mfab);
  });
}

void FillPatch_Prolongate(
    task_manager &tasks2, task_manager &tasks3, task_manager &tasks4,
    const GHExt::PatchData::LevelData::GroupData &groupdata,
    const GHExt::PatchData::LevelData::GroupData &coarsegroupdata,
    MultiFab &mfab, const MultiFab &cmfab, const Geometry &fgeom,
    const Geometry &cgeom, Interpolater *const mapper,
    const Vector<BCRec> &bcrecs, const bool do_sync,
    const MultiFab *const cmfab_old, const CCTK_REAL w_new) {
  assert(!groupdata.mfab.empty());
  assert(!coarsegroupdata.mfab.empty());
  const IntVect &nghosts = mfab.nGrowVect();
  if (nghosts.max() == 0)
    return;

  // Time-blend: when an old coarse snapshot is provided and the weight is not
  // unity, the coarse patch is filled as w_new*cmfab + (1-w_new)*cmfab_old
  // before the spatial interpolation.
  const bool do_blend = cmfab_old && w_new != CCTK_REAL(1);

  const IntVect ratio{2, 2, 2};
  const EB2::IndexSpace *const index_space = nullptr;

  const InterpolaterBoxCoarsener &coarsener = mapper->BoxCoarsener(ratio);

  const FabArrayBase::FPinfo &fpc = FabArrayBase::TheFPinfo(
      mfab, mfab, nghosts, coarsener, fgeom, cgeom, index_space);

  if (fpc.ba_crse_patch.empty()) {
    // There is no coarser level for our boundaries, i.e. there is no
    // prolongation.
    if (do_sync)
      FillPatch_Sync(tasks2, groupdata, mfab, fgeom);
    return;
  }

  // Same-level ghost exchange. This also gives shared nodal points one value,
  // as in FillPatch_Sync, and likewise leaves the copies on a periodic boundary
  // alone; the ghosts across it are filled after the prolongation (tasks4).
  if (do_sync)
    SubmitSameLevelCopy(tasks2, mfab, fgeom);

  // Prolongate from the next coarser level. Apply the boundary
  // conditions after the prolongation is done (because symmetry
  // boundary conditions might require prolongated points).

  // The coarse level's own sync in this batch can overwrite its shared valid
  // points, and the copy below reads coarse valid points. Submit the copy only
  // in tasks2, which runs after every level's same-level copy. Otherwise two
  // fine boxes could interpolate from two different copies of one coarse
  // point.
  tasks2.submit_serially([&tasks3, &tasks4, &groupdata, &coarsegroupdata,
                          &mfab, &cmfab, &cgeom, &fgeom, mapper, &bcrecs, &fpc,
                          cmfab_old, w_new, do_blend]() {
    const int ncomps = mfab.nComp();
    // The copies wait for the kernels of all groups and levels
    [[maybe_unused]] const Gpu::NoSyncRegion no_sync;

    // Copy parts of coarse grid into temporary buffer
    MultiFab *const mfab_crse_patch_ptr =
        new MultiFab(make_mf_crse_patch<MultiFab>(fpc, ncomps));
    MultiFab &mfab_crse_patch = *mfab_crse_patch_ptr;
    mf_set_domain_bndry(mfab_crse_patch, cgeom);

    // This is not local
    CopyCoarsePatch_nowait(mfab_crse_patch, cmfab, cgeom, &tasks3);

    // Optionally copy the old coarse snapshot into a sibling buffer, to be
    // blended with the new one before interpolation. Same lifetime/delete
    // pattern as mfab_crse_patch; its copy is overlapped with the one above.
    MultiFab *mfab_crse_patch_old_ptr = nullptr;
    if (do_blend) {
      mfab_crse_patch_old_ptr =
          new MultiFab(make_mf_crse_patch<MultiFab>(fpc, ncomps));
      mf_set_domain_bndry(*mfab_crse_patch_old_ptr, cgeom);
      CopyCoarsePatch_nowait(*mfab_crse_patch_old_ptr, *cmfab_old, cgeom,
                             &tasks3);
    }

    tasks3.submit_serially([&tasks4, &groupdata, &coarsegroupdata, &mfab,
                            &cgeom, &fgeom, mapper, &bcrecs, &fpc,
                            mfab_crse_patch_ptr, mfab_crse_patch_old_ptr,
                            w_new]() {
      const IntVect &nghosts = mfab.nGrowVect();
      const int ncomps = mfab.nComp();
      const IntVect ratio{2, 2, 2};
      MultiFab &mfab_crse_patch = *mfab_crse_patch_ptr;

      // Blend the new and old coarse snapshots in place, in physical time,
      // before applying boundary conditions: applying the (linear) coarse BC
      // after the blend is equivalent to blending the BCs and keeps a single
      // code path.
      if (mfab_crse_patch_old_ptr) {
        MultiFab &mfab_crse_patch_old = *mfab_crse_patch_old_ptr;
        const CCTK_REAL w_old = CCTK_REAL(1) - w_new;
        // dst = w_new*new + w_old*old  (elementwise, in place)
        MultiFab::LinComb(mfab_crse_patch, w_new, mfab_crse_patch, 0, w_old,
                          mfab_crse_patch_old, 0, 0, ncomps, IntVect{0});
        delete mfab_crse_patch_old_ptr;
      }

      // As above. The boundary conditions and the interpolation run in the same
      // stream for each box; the coarse patch is freed in tasks4.
      [[maybe_unused]] const Gpu::NoSyncRegion no_sync;
      coarsegroupdata.apply_boundary_conditions(mfab_crse_patch);

      MultiFab *const mfab_fine_patch_ptr =
          new MultiFab(make_mf_fine_patch<MultiFab>(fpc, ncomps));
      MultiFab &mfab_fine_patch = *mfab_fine_patch_ptr;

      // Interpolate coarse buffer into fine buffer (in space, local)
      FillPatchInterp(mfab_fine_patch, 0, mfab_crse_patch, 0, ncomps,
                      IntVect{0} /* don't add any new ghosts */, cgeom, fgeom,
                      grow(convert(fgeom.Domain(), mfab.ixType()), nghosts),
                      ratio, mapper, bcrecs, 0);

      // Copy fine buffer into destination
      tasks4.submit_copy(
          mfab, mfab_fine_patch,
          mfab.getCPC(nghosts, mfab_fine_patch,
                      IntVect{0} /* don't use any ghosts from the buffer */,
                      Periodicity::NonPeriodic()));

      tasks4.submit_serially([&groupdata, &mfab, &fgeom, mfab_crse_patch_ptr,
                              mfab_fine_patch_ptr]() {
        delete mfab_crse_patch_ptr;

        // The prolongation region (FPinfo) excludes same-level boxes but not
        // their periodic images, so the copy above overwrote ghosts across a
        // periodic face with interpolated coarse data. Refill those from the
        // periodic images, as AMReX's FillPatchTwoLevels does by syncing
        // last; otherwise a face on the periodic boundary gets two different
        // values and the fluxes stop telescoping across it. This only
        // rewrites ghosts: the valid points were reconciled in tasks2, and
        // finer levels have already copied them, so they must not change
        // here. A ghost point on a periodic boundary plane takes its own
        // side's copy, as in FillPatch_Sync.
        if (fgeom.isAnyPeriodic())
          FillPeriodicGhosts(mfab, fgeom);

        // Apply symmetry and boundary conditions
        groupdata.apply_boundary_conditions(mfab);

        delete mfab_fine_patch_ptr;
      });
    });
  });
}

void FillPatch_NewLevel(
    const GHExt::PatchData::LevelData::GroupData &groupdata,
    const GHExt::PatchData::LevelData::GroupData &coarsegroupdata,
    MultiFab &mfab, const MultiFab &cmfab, const Geometry &cgeom,
    const Geometry &fgeom, Interpolater *const mapper,
    const Vector<BCRec> &bcrecs) {
  assert(!groupdata.mfab.empty());
  assert(!coarsegroupdata.mfab.empty());
  const int ncomps = mfab.nComp();
  const IntVect ratio{2, 2, 2};
  const IntVect &nghosts = mfab.nGrowVect();
  // const EB2::IndexSpace *const index_space = nullptr;

  const InterpolaterBoxCoarsener &coarsener = mapper->BoxCoarsener(ratio);

  const BoxArray &ba = mfab.boxArray();
  const DistributionMapping &dm = mfab.DistributionMap();

  const IndexType &ixtype = ba.ixType();
  assert(ixtype == cmfab.boxArray().ixType());

  // Suffix `_g` is for "with ghosts added"
  Box fdomain_g(amrex::convert(fgeom.Domain(), mfab.ixType()));
  for (int d = 0; d < dim; ++d)
    if (fgeom.isPeriodic(d))
      fdomain_g.grow(d, nghosts[d]);

  const int nboxes = ba.size();
  BoxArray cba_g(nboxes);
  for (int i = 0; i < nboxes; ++i) {
    Box box = amrex::convert(amrex::grow(ba[i], nghosts), ixtype);
    box &= fdomain_g;
    cba_g.set(i, coarsener.doit(box));
  }
  MultiFab cmfab_g(cba_g, dm, ncomps, 0);
  mf_set_domain_bndry(cmfab_g, cgeom);

  CopyCoarsePatch_nowait(cmfab_g, cmfab, cgeom);
  cmfab_g.ParallelCopy_finish();

  coarsegroupdata.apply_boundary_conditions(cmfab_g);

  FillPatchInterp(mfab, 0, cmfab_g, 0, ncomps, nghosts, cgeom, fgeom, fdomain_g,
                  ratio, mapper, bcrecs, 0);

  groupdata.apply_boundary_conditions(mfab);
}

void FillPatch_RemakeLevel(
    const GHExt::PatchData::LevelData::GroupData &groupdata,
    const GHExt::PatchData::LevelData::GroupData &coarsegroupdata,
    MultiFab &mfab, const MultiFab &cmfab, const MultiFab &fmfab,
    const Geometry &cgeom, const Geometry &fgeom, Interpolater *const mapper,
    const Vector<BCRec> &bcrecs) {
  assert(!groupdata.mfab.empty());
  assert(!coarsegroupdata.mfab.empty());
  const int ncomps = mfab.nComp();
  const IntVect ratio{2, 2, 2};
  const IntVect &nghosts = mfab.nGrowVect();
  const EB2::IndexSpace *const index_space = nullptr;

  const InterpolaterBoxCoarsener &coarsener = mapper->BoxCoarsener(ratio);

  const FabArrayBase::FPinfo &fpc = FabArrayBase::TheFPinfo(
      fmfab, mfab, nghosts, coarsener, fgeom, cgeom, index_space);

  if (!fpc.ba_crse_patch.empty()) {
    MultiFab mfab_crse_patch = make_mf_crse_patch<MultiFab>(fpc, ncomps);
    mf_set_domain_bndry(mfab_crse_patch, cgeom);

    CopyCoarsePatch_nowait(mfab_crse_patch, cmfab, cgeom);
    mfab_crse_patch.ParallelCopy_finish();
    coarsegroupdata.apply_boundary_conditions(mfab_crse_patch);

    MultiFab mfab_fine_patch = make_mf_fine_patch<MultiFab>(fpc, ncomps);

    // In space, local
    FillPatchInterp(mfab_fine_patch, 0, mfab_crse_patch, 0, ncomps,
                    IntVect{0} /* don't add any new ghosts */, cgeom, fgeom,
                    grow(convert(fgeom.Domain(), mfab.ixType()), nghosts),
                    ratio, mapper, bcrecs, 0);

    mfab.ParallelCopy_nowait(
        mfab_fine_patch, 0, 0, ncomps,
        IntVect{0} /* don't use any ghosts from the buffer */, nghosts);
    mfab.ParallelCopy_finish();
  }

  // Copy the old level's data, also into the ghosts (don't use old ghosts)
  PeriodicCopy_nowait(mfab, fmfab, nghosts, fgeom);
  mfab.ParallelCopy_finish();
  groupdata.apply_boundary_conditions(mfab);
}

void FillPatch_CopyToBand(MultiFab &band, const MultiFab &mfab,
                          const Geometry &geom) {
  assert(band.ixType() == mfab.ixType());
  assert(band.nComp() == mfab.nComp());
  PeriodicCopy_nowait(band, mfab, IntVect{0} /* a band has no ghosts */, geom);
  band.ParallelCopy_finish();
}

void CopyRestrictedAcrossPeriodicBoundary(MultiFab &mfab,
                                          const BoxArray &restricted,
                                          const Geometry &geom) {
  assert(restricted.ixType() == mfab.ixType());
  const std::vector<int> dirs =
      SharedPeriodicDirections(restricted, IntVect{0}, geom);
  if (dirs.empty())
    return;
  const Box domain = convert(geom.Domain(), mfab.ixType());

  // The points that already have their value. These are never overwritten.
  BoxArray done = restricted;

  // In PeriodicCopyOrder the last copy that reaches a point wins. Go backwards
  // instead and let the first one win. The last entry does not shift.
  const std::vector<Periodicity> order = PeriodicCopyOrder(geom, dirs);
  for (std::size_t n = order.size() - 1; n-- > 0;) {
    // The shifts by exactly these directions, up or down in each of them
    std::vector<int> shift_dirs;
    for (const int d : dirs)
      if (order[n].intVect()[d] != 0)
        shift_dirs.push_back(d);

    BoxList filled(mfab.ixType());
    for (int signs = 0; signs < (1 << shift_dirs.size()); ++signs) {
      IntVect shift{0};
      for (std::size_t i = 0; i < shift_dirs.size(); ++i) {
        const int d = shift_dirs[i];
        shift[d] = (signs & (1 << i) ? -1 : +1) * geom.Domain().length(d);
      }

      // The points on the boundary planes that lack a value and whose image
      // has one
      BoxList targets(mfab.ixType());
      for (int b = 0; b < int(restricted.size()); ++b) {
        const Box box = amrex::shift(restricted[b], shift) & domain;
        if (box.ok())
          targets.join(done.complementIn(box));
      }
      if (targets.isEmpty())
        continue;
      filled.join(targets);

      // Fetch the values at the images, then move them to the targets
      BoxArray images(targets);
      images.shift(-shift);
      MultiFab values(images, DistributionMapping(images), mfab.nComp(), 0);
      values.ParallelCopy(mfab, 0, 0, mfab.nComp());
      values.shift(shift);
      mfab.ParallelCopy(values, 0, 0, mfab.nComp());
    }

    if (filled.isNotEmpty()) {
      filled.join(done.boxList());
      done = BoxArray(std::move(filled));
    }
  }
}

// Band-to-band prolongation for the subcycling RK k-stages. This reuses the
// same TheFPinfo + FillPatchInterp + apply_boundary_conditions primitives as
// FillPatch_Prolongate / FillPatch_RemakeLevel, but reads its coarse source
// from the coarse level's source band and writes the interpolated result into
// the fine level's consumer band, instead of reading the full coarse mfab
// interior and scattering into the fine mfab's ghost halo. It is synchronous
// (modelled on FillPatch_RemakeLevel) because the destination is a small
// pre-allocated band, so the coroutine/task overlap of FillPatch_Prolongate is
// unnecessary. The time-blend (cmfab_old) path is intentionally absent.
//
// Preconditions (guaranteed by build_bands using the same fpc):
//   - source_band covers fpc.ba_crse_patch, including its points beyond a
//     periodic boundary (FillPatch_CopyToBand has filled them), so the
//     ParallelCopy into the coarse patch is complete;
//   - consumer_band is allocated over fpc.ba_fine_patch / fpc.dm_patch (==
//     make_mf_fine_patch geometry), so FillPatchInterp stays local.
void FillPatch_ProlongateToBand(
    const GHExt::PatchData::LevelData::GroupData &groupdata,
    const GHExt::PatchData::LevelData::GroupData &coarsegroupdata,
    MultiFab &consumer_band, const MultiFab &source_band, const Geometry &fgeom,
    const Geometry &cgeom, Interpolater *const mapper,
    const Vector<BCRec> &bcrecs) {
  assert(!groupdata.mfab.empty());
  assert(!coarsegroupdata.mfab.empty());

  const MultiFab &mfab = *groupdata.mfab.at(0);
  const IntVect &nghosts = mfab.nGrowVect();
  if (nghosts.max() == 0)
    return;

  const int ncomps = consumer_band.nComp();
  const IntVect ratio{2, 2, 2};
  const EB2::IndexSpace *const index_space = nullptr;

  const InterpolaterBoxCoarsener &coarsener = mapper->BoxCoarsener(ratio);

  const FabArrayBase::FPinfo &fpc = FabArrayBase::TheFPinfo(
      mfab, mfab, nghosts, coarsener, fgeom, cgeom, index_space);

  if (fpc.ba_crse_patch.empty())
    // There is no coarser level for our boundaries, i.e. there is no
    // prolongation.
    return;

  // Copy the coarse source band into the coarse patch buffer. ParallelCopy
  // redistributes the source band's cells onto fpc.dm_patch. The source band
  // already holds the points beyond a periodic boundary, chosen as in
  // PeriodicCopyOrder. Do not shift here: that would offer a second source for
  // these points and for those on the boundary plane.
  MultiFab mfab_crse_patch = make_mf_crse_patch<MultiFab>(fpc, ncomps);
  mf_set_domain_bndry(mfab_crse_patch, cgeom);
  mfab_crse_patch.ParallelCopy(source_band, 0, 0, ncomps, IntVect{0},
                               mfab_crse_patch.nGrowVect(),
                               Periodicity::NonPeriodic());
  coarsegroupdata.apply_boundary_conditions(mfab_crse_patch);

  // Interpolate the coarse patch directly into the caller's consumer band.
  FillPatchInterp(consumer_band, 0, mfab_crse_patch, 0, ncomps,
                  IntVect{0} /* don't add any new ghosts */, cgeom, fgeom,
                  grow(convert(fgeom.Domain(), mfab.ixType()), nghosts), ratio,
                  mapper, bcrecs, 0);
}

} // namespace CarpetX
