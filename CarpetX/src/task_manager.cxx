#include "schedule.hxx"
#include "task_manager.hxx"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_TagParallelFor.H>

#include <cctk.h>

#include <cassert>
#include <cstddef>
#include <limits>
#include <map>

namespace CarpetX {

namespace {
using tag_t = amrex::Array4CopyTag<CCTK_REAL>;

// The number of values that a tag copies
std::size_t num_values(const tag_t &tag) {
  return tag.dbox.numPts() * tag.dfab.nComp();
}

// The length of a message, which MPI takes as an int
int message_length(const CCTK_REAL *const begin, const CCTK_REAL *const end,
                   const int rank) {
  if (end - begin > std::numeric_limits<int>::max())
    CCTK_VERROR("The ghost exchange with process %d has %td values in one "
                "message, but MPI takes at most %d. Use more processes.",
                rank, end - begin, std::numeric_limits<int>::max());
  return int(end - begin);
}

// Without `disjoint`, two tags may write the same point. The last one wins; on
// a GPU, as in AMReX, any of them does.
void copy_tags(const amrex::Vector<tag_t> &tags,
               [[maybe_unused]] const bool disjoint) {
  if (tags.empty())
    return;
#ifdef AMREX_USE_GPU
  // This waits for the kernel
  amrex::ParallelFor(tags, [=] AMREX_GPU_DEVICE(
                               const int i, const int j, const int k,
                               const tag_t &tag) noexcept {
    const amrex::Dim3 &o = tag.offset;
    for (int n = 0; n < tag.dfab.nComp(); ++n)
      tag.dfab(i, j, k, n) = tag.sfab(i + o.x, j + o.y, k + o.z, n);
  });
#else
#pragma omp parallel for if (disjoint)
  for (int t = 0; t < int(tags.size()); ++t) {
    const tag_t tag = tags[t];
    const amrex::Dim3 o = tag.offset;
    amrex::LoopConcurrentOnCpu(
        tag.dbox, tag.dfab.nComp(),
        [=](const int i, const int j, const int k, const int n) noexcept {
          tag.dfab(i, j, k, n) = tag.sfab(i + o.x, j + o.y, k + o.z, n);
        });
  }
#endif
}
} // namespace

task_manager::task_manager() {}

task_manager::~task_manager() {
  assert(copies.empty());
  assert(tasks.empty());
}

void task_manager::submit_copy(
    amrex::MultiFab &dst, const amrex::MultiFab &src,
    const amrex::FabArrayBase::CommMetaData &regions) {
  assert(dst.nComp() == src.nComp());
  copies.push_back({&dst, &src, &regions});
}

void task_manager::run_copies() {
  namespace ParallelDescriptor = amrex::ParallelDescriptor;
  if (copies.empty())
    return;
  // The kernels that wrote the sources may still be running
  synchronize();

  // Describe what to copy. The receiver finds the copies and, in each copy, the
  // regions in the same order as the sender. The addresses in the message
  // buffer are set below.
  amrex::Vector<tag_t> local_tags, pack_tags, unpack_tags;
  std::map<int, amrex::Vector<tag_t>> sends, receives; // by rank
  std::size_t size = 0; // of the message buffer
  bool disjoint_local = true, disjoint_received = true;
  for (const auto &[dst, src, regions] : copies) {
    const int ncomps = src->nComp();
    const amrex::Dim3 no_offset{0, 0, 0};
    for (const auto &r : *regions->m_LocTags)
      local_tags.push_back({dst->array(r.dstIndex), 0,
                            src->const_array(r.srcIndex), r.dbox,
                            (r.sbox.smallEnd() - r.dbox.smallEnd()).dim3()});
    for (const auto &[rank, boxes] : *regions->m_SndTags)
      for (const auto &r : boxes) {
        sends[rank].push_back(
            {amrex::makeArray4<CCTK_REAL>(nullptr, r.sbox, ncomps), 0,
             src->const_array(r.srcIndex), r.sbox, no_offset});
        size += num_values(sends[rank].back());
      }
    for (const auto &[rank, boxes] : *regions->m_RcvTags)
      for (const auto &r : boxes) {
        receives[rank].push_back(
            {dst->array(r.dstIndex), 0,
             amrex::makeArray4<const CCTK_REAL>(nullptr, r.dbox, ncomps),
             r.dbox, no_offset});
        size += num_values(receives[rank].back());
      }
    disjoint_local &= regions->m_threadsafe_loc;
    disjoint_received &= regions->m_threadsafe_rcv;
  }

  auto *const buffer = static_cast<CCTK_REAL *>(
      amrex::The_Comms_Arena()->alloc(size * sizeof(CCTK_REAL)));

  const int mpi_tag = ParallelDescriptor::SeqNum();
  amrex::Vector<MPI_Request> requests;
  CCTK_REAL *ptr = buffer;
  for (auto &[rank, tags] : receives) {
    CCTK_REAL *const message = ptr;
    for (tag_t &tag : tags) {
      tag.sfab.p = ptr;
      ptr += num_values(tag);
      unpack_tags.push_back(tag);
    }
    requests.push_back(
        ParallelDescriptor::Arecv(message, message_length(message, ptr, rank),
                                  rank, mpi_tag)
            .req());
  }
  for (auto &[rank, tags] : sends)
    for (tag_t &tag : tags) {
      tag.dfab.p = ptr;
      ptr += num_values(tag);
      pack_tags.push_back(tag);
    }
  copy_tags(pack_tags, true);
  for (const auto &[rank, tags] : sends) {
    const CCTK_REAL *const message = tags.front().dfab.p;
    const CCTK_REAL *const end = tags.back().dfab.p + num_values(tags.back());
    requests.push_back(
        ParallelDescriptor::Asend(message, message_length(message, end, rank),
                                  rank, mpi_tag)
            .req());
  }

  // Where a local and a received region overlap, the received one wins
  copy_tags(local_tags, disjoint_local);
  amrex::Vector<MPI_Status> stats(requests.size());
  ParallelDescriptor::Waitall(requests, stats);
  copy_tags(unpack_tags, disjoint_received);

  amrex::The_Comms_Arena()->free(buffer);
  copies.clear();
}

void task_manager::submit_serially(task_t task) {
  tasks.push_back(std::move(task));
}

void task_manager::submit(task_t task) {
#pragma omp critical(CarpetX_task_manager_submit)
  tasks.push_back(std::move(task));
}

void task_manager::run_tasks_serially() {
  run_copies();
  for (const auto &task : tasks)
    task();
  tasks.clear();
}

void task_manager::run_tasks() {
  run_copies();
  const std::size_t ntasks = tasks.size();
  if (ntasks == 0)
    return;
#pragma omp parallel for schedule(dynamic)
  for (std::size_t n = 0; n < ntasks; ++n)
    tasks[n]();
  tasks.clear();
}

} // namespace CarpetX
