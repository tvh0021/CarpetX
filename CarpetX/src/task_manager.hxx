#ifndef TASK_MANAGER_HXX
#define TASK_MANAGER_HXX

#include <AMReX_MultiFab.H>

#include <functional>
#include <vector>
#include <utility>

namespace CarpetX {

using task_t = std::function<void()>;

class task_manager {
public:
  struct copy_t {
    amrex::MultiFab *dst;
    const amrex::MultiFab *src;
    const amrex::FabArrayBase::CommMetaData *regions;
  };

private:
  std::vector<copy_t> copies;
  std::vector<task_t> tasks;

  void run_copies();

public:
  task_manager();
  ~task_manager();
  void submit(task_t task);
  void submit_serially(task_t task);
  // Copy all components of `src` to `dst` in `regions` (from AMReX's `getFB` or
  // `getCPC`). All copies are done together before the first task runs, after the
  // kernels launched so far, with one message per neighbour and one kernel each
  // to pack and to unpack for all groups and levels. No copy may read what
  // another one writes. All processes must submit the same copies in the same
  // order.
  void submit_copy(amrex::MultiFab &dst, const amrex::MultiFab &src,
                   const amrex::FabArrayBase::CommMetaData &regions);
  void run_tasks();
  void run_tasks_serially();
};

} // namespace CarpetX

#endif // #ifndef TASK_MANAGER_HXX
