#include "solve.hxx"

#include <map>

namespace ODESolvers {
using namespace std;

extern "C" void ODESolvers_InitConstants(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_ODESolvers_InitConstants;
  DECLARE_CCTK_PARAMETERS;

  *do_substeps = 0;

  // Publish the active RK stage count for the subcycling band machinery
  // (read by CarpetX::build_bands and the recovery path, only under
  // Driver::use_subcycling). IMEX methods take it from their tableau.
  const imex_tableau_t *const imex = imex_tableau_for_method(method);
  const int nstages = imex                           ? imex->nstages
                      : CCTK_EQUALS(method, "SSPRK3") ? 3
                                                      : 4;
  // The subcycling driver has no stage loop wider than its bands
  // (CarpetX::max_num_rk_stages) and no ARK436L2SA branch (gpu4 ledger K009).
  if (use_subcycling && CCTK_EQUALS(method, "ARK436L2SA"))
    CCTK_VERROR("ODESolvers::method = \"%s\" (%d stages) is not supported "
                "with Driver::use_subcycling; it runs on the unigrid driver "
                "only",
                method, nstages);
  // The light stage base is implemented in the unigrid IMEX driver only.
  if (use_subcycling && CCTK_EQUALS(imex_stage_base_poststep, "light"))
    CCTK_ERROR("ODESolvers::imex_stage_base_poststep = \"light\" is not "
               "supported with Driver::use_subcycling; it runs on the "
               "unigrid driver only");
  CarpetX::ghext->num_rk_stages = nstages;
}

namespace {

using routines_t = std::map<void *, const cFunctionData *>;

// The routines of a schedule group. None of them is called.
routines_t scheduled_routines(cGH *const cctkGH, const char *const group) {
  static routines_t found;
  found.clear();
  CCTK_ScheduleTraverse(group, cctkGH,
                        [](void *function, cFunctionData *attribute, void *) {
                          found.emplace(function, attribute);
                          return 1; // no SYNC on exit
                        });
  return found;
}

// An implicit stage has two paths. The full one runs ODESolvers_PostStep on
// the stage base and on the solved state. The short one runs
// ODESolvers_PreImplicitStep on the base (ghosts, outer boundaries, linear
// inputs) and ODESolvers_PostImplicitStep on the solved state.
// The short path is safe if nothing that it leaves out can change the state:
// - an evolved group has the tag implicit_step_sets: the dependents that the
//   implicit step of its thorn (the solving thorn) leaves for the solved state;
// - no other thorn writes in ODESolvers_ImplicitStep;
// - every routine that another thorn has in ODESolvers_PostStep also runs in
//   one of the two short groups, or its thorn is in the tag
//   implicit_step_static_thorns: what it sets does not change within a step.
//   An evolved spacetime, a metric or a boundary value that depends on time,
//   and any hook that the solving thorn does not know thus take the full path;
// - every outer face has a symmetry or a boundary condition of the driver
//   (otherwise scheduled routines set the ghosts at the time of the stage).
// Returns the first condition that fails, or nothing.
std::string full_poststep_reason(cGH *const cctkGH, const statecomp_t &var,
                                 const vector<int> &var_groups) {
  DECLARE_CCTK_PARAMETERS;
  if (CCTK_EQUALS(imex_stage_base_poststep, "full"))
    return "imex_stage_base_poststep = \"full\"";
  for (const auto *const groupdata : var.groupdatas)
    if (!groupdata->all_faces_have_symmetries_or_boundaries())
      return "an outer face has no boundary condition";
  static const std::string schedule_reason = [&]() -> std::string {
    std::string solver, static_thorns;
    for (const int gi : var_groups) {
      if (get_group_dependents(gi, "implicit_step_sets").empty())
        continue;
      solver = CCTK_GroupImplementationI(gi);
      char buf[1000] = "";
      Util_TableGetString(CCTK_GroupTagsTableI(gi), sizeof buf, buf,
                          "implicit_step_static_thorns");
      static_thorns = " " + std::string(buf) + " ";
    }
    if (solver.empty())
      return "no evolved group has the tag implicit_step_sets";
    const auto foreign = [&](const cFunctionData *const f) {
      return !CCTK_EQUALS(solver.c_str(), CCTK_ThornImplementation(f->thorn));
    };
    const auto name = [](const cFunctionData *const f) {
      return std::string(f->thorn) + "::" + f->routine;
    };
    for (const auto &[_, f] : scheduled_routines(cctkGH, "ODESolvers_ImplicitStep"))
      if (foreign(f) && f->n_WritesClauses > 0)
        return name(f) + " writes in ODESolvers_ImplicitStep";
    routines_t kept = scheduled_routines(cctkGH, "ODESolvers_PreImplicitStep");
    kept.merge(scheduled_routines(cctkGH, "ODESolvers_PostImplicitStep"));
    for (const auto &[function, f] : scheduled_routines(cctkGH, "ODESolvers_PostStep"))
      if (foreign(f) && !kept.count(function) &&
          static_thorns.find(" " + std::string(f->thorn) + " ") == std::string::npos)
        return name(f) + " runs in ODESolvers_PostStep only";
    return "";
  }();
  return schedule_reason;
}

} // namespace

extern "C" void ODESolvers_Solve(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_ODESolvers_Solve;
  DECLARE_CCTK_PARAMETERS;

  static bool did_output = false;
  if (verbose || !did_output) {
    CCTK_VINFO("ODE integrator is %s", method);
    if (CCTK_EQUALS(method, "IMEX32L"))
      CCTK_INFO("IMEX32L uses corrected Pareschi-Russo IMEX-SSP3(3,3,2) "
                "with distinct partition times, not the former CK tableau");
    if (CCTK_EQUALS(method, "Implicit Euler"))
      CCTK_WARN(CCTK_WARN_ALERT,
                "Implicit Euler is a deprecated name for IMEX122 midpoint, "
                "not backward Euler; select IMEX122 explicitly");
  }
  did_output = true;

  static Timer timer("ODESolvers::Solve");
  Interval interval(timer);

  const CCTK_REAL dt = cctk_delta_time;
  current_step_delta_time = dt;
  const int tl = 0;

  static Timer timer_setup("ODESolvers::Solve::setup");
  std::optional<Interval> interval_setup(timer_setup);

  statecomp_t var, rhs;
  std::vector<int> var_groups, rhs_groups, dep_groups;
  int nvars = 0;
  bool do_accumulate_nvars = true;
  assert(CarpetX::active_levels);
  CarpetX::active_levels->loop_serially([&](const auto &leveldata) {
    for (const auto &groupdataptr : leveldata.groupdata) {
      // TODO: add support for evolving grid scalars
      if (groupdataptr == nullptr)
        continue;

      auto &groupdata = *groupdataptr;
      if (groupdata.mfab.empty())
        continue;
      const int rhs_gi = get_group_rhs(groupdata.groupindex);
      if (rhs_gi >= 0) {
        assert(rhs_gi != groupdata.groupindex);
        auto &rhs_groupdata = *leveldata.groupdata.at(rhs_gi);
        assert(rhs_groupdata.numvars == groupdata.numvars);
        var.groupdatas.push_back(&groupdata);
        var.mfabs.push_back(groupdata.mfab.at(tl).get());
        rhs.groupdatas.push_back(&rhs_groupdata);
        rhs.mfabs.push_back(rhs_groupdata.mfab.at(tl).get());
        if (do_accumulate_nvars) {
          nvars += groupdata.numvars;
          var_groups.push_back(groupdata.groupindex);
          rhs_groups.push_back(rhs_gi);
          const auto &dependents = get_group_dependents(groupdata.groupindex);
          dep_groups.insert(dep_groups.end(), dependents.begin(),
                            dependents.end());
        }
      }
    }
    do_accumulate_nvars = false;
  });
  if (verbose)
    CCTK_VINFO("  Integrating %d variables", nvars);
  if (nvars == 0)
    CCTK_VWARN(CCTK_WARN_ALERT, "Integrating %d variables", nvars);

  {
    std::sort(var_groups.begin(), var_groups.end());
    const auto last = std::unique(var_groups.begin(), var_groups.end());
    assert(last == var_groups.end());
  }

  {
    std::sort(rhs_groups.begin(), rhs_groups.end());
    const auto last = std::unique(rhs_groups.begin(), rhs_groups.end());
    assert(last == rhs_groups.end());
  }

  // Add RHS variables to dependent variables
  dep_groups.insert(dep_groups.end(), rhs_groups.begin(), rhs_groups.end());

  {
    std::sort(dep_groups.begin(), dep_groups.end());
    const auto last = std::unique(dep_groups.begin(), dep_groups.end());
    dep_groups.erase(last, dep_groups.end());
  }

  for (const int gi : var_groups)
    assert(std::find(dep_groups.begin(), dep_groups.end(), gi) ==
           dep_groups.end());
  for (const int gi : rhs_groups)
    assert(std::find(var_groups.begin(), var_groups.end(), gi) ==
           var_groups.end());

  interval_setup.reset();

  {
    static Timer timer_alloc_temps("ODESolvers::Solve::alloc_temps");
    Interval interval_alloc_temps(timer_alloc_temps);
    statecomp_t::init_tmp_mfabs();
  }

  const CCTK_REAL saved_time = cctkGH->cctk_time;
  const CCTK_REAL old_time = cctkGH->cctk_time - dt;

  static Timer timer_lincomb("ODESolvers::Solve::lincomb");
  static Timer timer_rhs("ODESolvers::Solve::rhs");
  static Timer timer_poststep("ODESolvers::Solve::poststep");

  const auto copy_state = [](const auto &var, const valid_t where) {
    return var.copy(where);
  };
  const auto calcrhs = [&](const int n) {
    Interval interval_rhs(timer_rhs);
    if (verbose)
      CCTK_VINFO("Calculating RHS #%d at t=%g", n, double(cctkGH->cctk_time));
    CallScheduleGroup(cctkGH, "ODESolvers_RHS");
    rhs.check_valid(make_valid_int(),
                    "ODESolvers after calling ODESolvers_RHS");
  };
  const auto calcimplicitrhs = [&](const int n) {
    Interval interval_rhs(timer_rhs);
    rhs.set_zero(make_valid_int());
    if (verbose)
      CCTK_VINFO("Calculating implicit RHS #%d at t=%g", n,
                 double(cctkGH->cctk_time));
    CallScheduleGroup(cctkGH, "ODESolvers_ImplicitRHS");
    rhs.check_valid(make_valid_int(),
                    "ODESolvers after calling ODESolvers_ImplicitRHS");
  };
  const auto calcimplicitstep = [&](const int n, const CCTK_REAL step_dt) {
    if (step_dt == 0)
      return;
    if (verbose)
      CCTK_VINFO("Taking implicit step #%d at t=%g with dt=%g", n,
                 double(cctkGH->cctk_time), double(step_dt));
    *const_cast<CCTK_REAL *>(&cctkGH->cctk_delta_time) = step_dt;
    CallScheduleGroup(cctkGH, "ODESolvers_ImplicitStep");
    *const_cast<CCTK_REAL *>(&cctkGH->cctk_delta_time) = dt;
    var.check_valid(make_valid_int(),
                    "ODESolvers after calling ODESolvers_ImplicitStep");
  };
  // t = t_0 + c
  // var = a_0 * var + \Sum_i a_i * var_i
  const auto calcupdate = [&](const int n, const CCTK_REAL c,
                              const CCTK_REAL a0, const auto &as,
                              const auto &vars) {
    {
      Interval interval_lincomb(timer_lincomb);
      statecomp_t::lincomb(var, a0, as, vars, make_valid_int());
      var.check_valid(make_valid_int(),
                      "ODESolvers after defining new state vector");
      mark_invalid(dep_groups);
    }
    {
      Interval interval_poststep(timer_poststep);
      *const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = old_time + c;
      CallScheduleGroup(cctkGH, "ODESolvers_PostStep");
      if (verbose)
        CCTK_VINFO("Calculated new state #%d at t=%g", n,
                   double(cctkGH->cctk_time));
    }
  };

  const auto run_imex = [&](const imex_tableau_t &tableau) {
    const int nstages = tableau.nstages;
    const auto &a_exp = tableau.a_exp;
    const auto &a_imp = tableau.a_imp;
    const auto &b_exp = tableau.b_exp;
    const auto &b_imp = tableau.b_imp;

    const auto old = copy_state(var, make_valid_all());
    vector<statecomp_t> fks;
    vector<statecomp_t> gks;
    fks.reserve(nstages);
    gks.reserve(nstages);

    // Whether the stages take the short path, see full_poststep_reason. They
    // start from the primitives of the previous stage as a first guess, so the
    // dependents that the implicit step sets stay valid from stage to stage.
    // All others are invalid from the stage base on, as on the full path.
    const std::string reason = full_poststep_reason(cctkGH, var, var_groups);
    const bool light = reason.empty();
    static std::string reported = "-";
    if (reason != reported)
      CCTK_VINFO("Implicit stages run %s%s%s",
                 light ? "ODESolvers_PreImplicitStep and "
                         "ODESolvers_PostImplicitStep"
                       : "ODESolvers_PostStep",
                 light ? "" : ": ", reason.c_str());
    reported = reason;
    vector<int> unset_groups = dep_groups;
    for (const int gi : var_groups)
      for (const int set : get_group_dependents(gi, "implicit_step_sets"))
        unset_groups.erase(std::remove(unset_groups.begin(), unset_groups.end(), set),
                           unset_groups.end());
    const auto define_stage_base = [&](const int stage) {
      vector<CCTK_REAL> factors;
      vector<const statecomp_t *> srcs;
      factors.reserve(1 + 2 * stage);
      srcs.reserve(1 + 2 * stage);
      factors.push_back(1.0);
      srcs.push_back(&old);
      for (int j = 0; j < stage; ++j) {
        if (a_exp.at(stage).at(j) != 0) {
          factors.push_back(dt * a_exp.at(stage).at(j));
          srcs.push_back(&fks.at(j));
        }
        if (a_imp.at(stage).at(j) != 0) {
          factors.push_back(dt * a_imp.at(stage).at(j));
          srcs.push_back(&gks.at(j));
        }
      }
      statecomp_t::lincomb(var, 0.0, factors, srcs, make_valid_int());
      var.check_valid(make_valid_int(),
                      "ODESolvers after defining IMEX stage base");
      mark_invalid(light && a_imp.at(stage).at(stage) != 0 ? unset_groups
                                                           : dep_groups);
    };

    for (int stage = 0; stage < nstages; ++stage) {
      // The implicit and explicit partitions have their own stage abscissae;
      // each partition and its boundary data is evaluated at its own time.
      const CCTK_REAL c_imp = tableau.c_imp.at(stage);
      const CCTK_REAL c_exp = tableau.c_exp.at(stage);
      *const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = old_time + c_imp * dt;
      // A type-A tableau (c_imp[0] != 0) also solves at its first stage.
      const CCTK_REAL diag = a_imp.at(stage).at(stage);
      if (stage > 0)
        define_stage_base(stage);
      if (light && diag != 0) {
        // The first stage starts from the state of the last step, with
        // everything that follows from it.
        if (stage > 0)
          CallScheduleGroup(cctkGH, "ODESolvers_PreImplicitStep");
        var.check_valid(make_valid_all(),
                        "ODESolvers before the implicit step (after "
                        "ODESolvers_PreImplicitStep, which must sync and apply "
                        "outer boundary conditions to the state vector)");
      } else if (stage > 0 || c_imp != 0) {
        CallScheduleGroup(cctkGH, "ODESolvers_PostStep");
      }

      statecomp_t g;
      if (diag == 0) {
        calcimplicitrhs(stage + 1);
        g = copy_state(rhs, make_valid_int());
      } else {
        // PostStep (or PreImplicitStep) has just made var valid everywhere.
        // A copy of var shares
        // var's validity bookkeeping (see statecomp_t::copy), so copy
        // everywhere to keep var valid for the following calls.
        const auto base = copy_state(var, make_valid_all());
        calcimplicitstep(stage + 1, diag * dt);
        if (!light)
          mark_invalid(dep_groups);

        // The effective implicit operator is the diagonal solve itself.
        // Numerical projections performed by PostStep must not enter the
        // additive Runge-Kutta tableau, so extract the increment before
        // PostStep. Write it into rhs (not into a copy of var, whose
        // validity would be overwritten with interior-only). Subtract first,
        // then scale: c*var - c*base contracts to an FMA that leaves the
        // rounding error of c*var when var == base.
        statecomp_t::lincomb(rhs, 0.0, vector<CCTK_REAL>{1.0, -1.0},
                             vector<const statecomp_t *>{&var, &base},
                             make_valid_int());
        statecomp_t::lincomb(rhs, 1.0 / (diag * dt), vector<CCTK_REAL>{},
                             vector<const statecomp_t *>{}, make_valid_int());
        rhs.check_valid(make_valid_int(), "ODESolvers effective implicit RHS");
        g = copy_state(rhs, make_valid_int());
      }

      // The explicit operator need not have the implicit stage's time.
      // Refresh boundary data and dependents there. After an implicit solve,
      // var always has to be restored in the ghosts.
      *const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = old_time + c_exp * dt;
      if (light && diag != 0)
        CallScheduleGroup(cctkGH, "ODESolvers_PostImplicitStep");
      else if (diag != 0 || c_exp != c_imp)
        CallScheduleGroup(cctkGH, "ODESolvers_PostStep");

      calcrhs(stage + 1);
      fks.push_back(copy_state(rhs, make_valid_int()));
      gks.push_back(std::move(g));
    }

    vector<CCTK_REAL> factors;
    vector<const statecomp_t *> srcs;
    factors.reserve(1 + 2 * nstages);
    srcs.reserve(1 + 2 * nstages);
    factors.push_back(1.0);
    srcs.push_back(&old);
    for (int stage = 0; stage < nstages; ++stage) {
      if (b_exp.at(stage) != 0) {
        factors.push_back(dt * b_exp.at(stage));
        srcs.push_back(&fks.at(stage));
      }
      if (b_imp.at(stage) != 0) {
        factors.push_back(dt * b_imp.at(stage));
        srcs.push_back(&gks.at(stage));
      }
    }
    statecomp_t::lincomb(var, 0.0, factors, srcs, make_valid_int());
    var.check_valid(make_valid_int(),
                    "ODESolvers after defining IMEX final state");
    mark_invalid(dep_groups);
    *const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = old_time + dt;
    CallScheduleGroup(cctkGH, "ODESolvers_PostStep");
  };

  *const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = old_time;

  if (CCTK_EQUALS(method, "constant")) {

    // y1 = y0

    // do nothing

  } else if (CCTK_EQUALS(method, "Euler")) {

    // k1 = f(y0)
    // y1 = y0 + h k1

    calcrhs(1);
    calcupdate(1, dt, 1.0, reals<1>{dt}, states<1>{&rhs});

  } else if (CCTK_EQUALS(method, "RK2")) {

    // k1 = f(y0)
    // k2 = f(y0 + h/2 k1)
    // y1 = y0 + h k2

    const auto old = copy_state(var, make_valid_all());

    calcrhs(1);
    calcupdate(1, dt / 2, 1.0, reals<1>{dt / 2}, states<1>{&rhs});

    calcrhs(2);
    calcupdate(2, dt, 0.0, reals<2>{1.0, dt}, states<2>{&old, &rhs});

  } else if (CCTK_EQUALS(method, "RK3")) {

    // k1 = f(y0)
    // k2 = f(y0 + h/2 k1)
    // k3 = f(y0 - h k1 + 2 h k2)
    // y1 = y0 + h/6 k1 + 2/3 h k2 + h/6 k3

    const auto old = copy_state(var, make_valid_all());

    calcrhs(1);
    const auto k1 = copy_state(rhs, make_valid_int());
    calcupdate(1, dt / 2, 1.0, reals<1>{dt / 2}, states<1>{&k1});

    calcrhs(2);
    const auto k2 = copy_state(rhs, make_valid_int());
    calcupdate(2, dt, 0.0, reals<3>{1.0, -dt, 2 * dt},
               states<3>{&old, &k1, &k2});

    calcrhs(3);
    calcupdate(3, dt, 0.0, reals<4>{1.0, dt / 6, 2 * dt / 3, dt / 6},
               states<4>{&old, &k1, &k2, &rhs});

  } else if (CCTK_EQUALS(method, "SSPRK3")) {

    // k1 = f(y0)
    // k2 = f(y0 + h k1)
    // k3 = f(y0 + h/4 k1 + h/4 k2)
    // y1 = y0 + h/6 k1 + h/6 k2 + 2/3 h k3

    const auto old = copy_state(var, make_valid_all());

    calcrhs(1);
    const auto k1 = copy_state(rhs, make_valid_int());
    calcupdate(1, dt, 1.0, reals<1>{dt}, states<1>{&k1});

    calcrhs(2);
    const auto k2 = copy_state(rhs, make_valid_int());
    calcupdate(2, dt / 2, 0.0, reals<3>{1.0, dt / 4, dt / 4},
               states<3>{&old, &k1, &k2});

    calcrhs(3);
    calcupdate(3, dt, 0.0, reals<4>{1.0, dt / 6, dt / 6, 2 * dt / 3},
               states<4>{&old, &k1, &k2, &rhs});

  } else if (CCTK_EQUALS(method, "RK4")) {

    // k1 = f(y0)
    // k2 = f(y0 + h/2 k1)
    // k3 = f(y0 + h/2 k2)
    // k4 = f(y0 + h k3)
    // y1 = y0 + h/6 k1 + h/3 k2 + h/3 k3 + h/6 k4

    const auto old = copy_state(var, make_valid_all());

    calcrhs(1);
    const auto kaccum = copy_state(rhs, make_valid_int());
    calcupdate(1, dt / 2, 1.0, reals<1>{dt / 2}, states<1>{&kaccum});

    calcrhs(2);
    {
      Interval interval_lincomb(timer_lincomb);
      statecomp_t::lincomb(kaccum, 1.0, reals<1>{2.0}, states<1>{&rhs},
                           make_valid_int());
    }
    calcupdate(2, dt / 2, 0.0, reals<2>{1.0, dt / 2}, states<2>{&old, &rhs});

    calcrhs(3);
    {
      Interval interval_lincomb(timer_lincomb);
      statecomp_t::lincomb(kaccum, 1.0, reals<1>{2.0}, states<1>{&rhs},
                           make_valid_int());
    }
    calcupdate(3, dt, 0.0, reals<2>{1.0, dt}, states<2>{&old, &rhs});

    calcrhs(4);
    calcupdate(4, dt, 0.0, reals<3>{1.0, dt / 6, dt / 6},
               states<3>{&old, &kaccum, &rhs});

  } else if (CCTK_EQUALS(method, "RKF78")) {

    typedef CCTK_REAL T;
    const auto R = [](T x, T y) { return x / y; };
    const tuple<vector<tuple<T, vector<T> > >, vector<T> > tableau{
        {
            {/* 1 */ 0, {}},                                           //
            {/* 2 */ R(2, 27), {R(2, 27)}},                            //
            {/* 3 */ R(1, 9), {R(1, 36), R(3, 36)}},                   //
            {/* 4 */ R(1, 6), {R(1, 24), 0, R(3, 24)}},                //
            {/* 5 */ R(5, 12), {R(20, 48), 0, R(-75, 48), R(75, 48)}}, //
            {/* 6 */ R(1, 2), {R(1, 20), 0, 0, R(5, 20), R(4, 20)}},   //
            {/* 7 */ R(5, 6),
             {R(-25, 108), 0, 0, R(125, 108), R(-260, 108), R(250, 108)}}, //
            {/* 8 */ R(1, 6),
             {R(31, 300), 0, 0, 0, R(61, 225), R(-2, 9), R(13, 900)}}, //
            {/* 9 */ R(2, 3),
             {2, 0, 0, R(-53, 6), R(704, 45), R(-107, 9), R(67, 90), 3}}, //
            {/* 10 */ R(1, 3),
             {R(-91, 108), 0, 0, R(23, 108), R(-976, 135), R(311, 54),
              R(-19, 60), R(17, 6), R(-1, 12)}}, //
            {/* 11 */ 1,
             {R(2383, 4100), 0, 0, R(-341, 164), R(4496, 1025), R(-301, 82),
              R(2133, 4100), R(45, 82), R(45, 164), R(18, 41)}}, //
                                                                 // {/* 12 */ 0,
            //  {R(3, 205), 0, 0, 0, 0, R(-6, 41), R(-3, 205), R(-3, 41), R(3,
            //  41),
            //   R(6, 41)}}, //
            // {/* 13 */ 1,
            //  {R(-1777, 4100), 0, 0, R(-341, 164), R(4496, 1025), R(-289, 82),
            //   R(2193, 4100), R(51, 82), R(33, 164), R(12, 41), 0, 1}}, //
        },
        {
            R(41, 840),
            0,
            0,
            0,
            0,
            R(34, 105),
            R(9, 35),
            R(9, 35),
            R(9, 280),
            R(9, 280),
            R(41, 840),
            // 0,
            // 0,
        }};

    // Check Butcher tableau
    const size_t nsteps = get<0>(tableau).size();
    {
      for (size_t step = 0; step < nsteps; ++step) {
        // TODO: Could allow <=
        assert(get<1>(get<0>(tableau).at(step)).size() == step);
        const auto &c = get<0>(get<0>(tableau).at(step));
        const auto &as = get<1>(get<0>(tableau).at(step));
        T x = 0;
        for (const auto &a : as)
          x += a;
        assert(fabs(x - c) <= 10 * numeric_limits<T>::epsilon());
      }
      // TODO: Could allow <=
      assert(get<1>(tableau).size() == nsteps);
      const auto &bs = get<1>(tableau);
      T x = 0;
      for (const auto &b : bs)
        x += b;
      assert(fabs(x - 1) <= 10 * numeric_limits<T>::epsilon());
    }

    const auto old = copy_state(var, make_valid_all());

    vector<statecomp_t> ks;
    ks.reserve(nsteps);
    for (size_t step = 0; step < nsteps; ++step) {
      // Skip the first state vector calculation, it is always trivial
      if (step > 0) {
        const auto &c = get<0>(get<0>(tableau).at(step));
        const auto &as = get<1>(get<0>(tableau).at(step));

        // Add scaled RHS to state vector
        vector<CCTK_REAL> factors;
        vector<const statecomp_t *> srcs;
        factors.reserve(as.size() + 1);
        srcs.reserve(as.size() + 1);
        factors.push_back(1.0);
        srcs.push_back(&old);
        for (size_t i = 0; i < as.size(); ++i) {
          if (as.at(i) != 0) {
            factors.push_back(as.at(i) * dt);
            srcs.push_back(&ks.at(i));
          }
        }
        calcupdate(step, c * dt, 0.0, factors, srcs);
        // TODO: Deallocate ks that are not needed any more
      }

      calcrhs(step + 1);
      ks.push_back(copy_state(rhs, make_valid_int()));
    }

    // Calculate new state vector
    const auto &bs = get<1>(tableau);
    vector<CCTK_REAL> factors;
    vector<const statecomp_t *> srcs;
    factors.reserve(bs.size() + 1);
    srcs.reserve(bs.size() + 1);
    factors.push_back(1);
    srcs.push_back(&old);
    for (size_t i = 0; i < bs.size(); ++i) {
      if (bs.at(i) != 0) {
        factors.push_back(bs.at(i) * dt);
        srcs.push_back(&ks.at(i));
      }
    }
    calcupdate(nsteps, dt, 0.0, factors, srcs);

  } else if (CCTK_EQUALS(method, "DP87")) {

    typedef CCTK_REAL T;
    const auto R = [](T x, T y) { return x / y; };
    // These coefficients are taken from the Einstein Toolkit, thorn
    // CactusNumerical/MoL, file RK87.c, written by Peter Diener,
    // following P. J. Prince and J. R. Dormand, Journal of
    // Computational and Applied Mathematics, volume 7, no 1, 1981
    const tuple<vector<vector<T> >, vector<T> > tableau{
        {
            {/*1*/},                                    //
            {/*2*/ R(1, 18)},                           //
            {/*3*/ R(1, 48), R(1, 16)},                 //
            {/*4*/ R(1, 32), 0, R(3, 32)},              //
            {/*5*/ R(5, 16), 0, -R(75, 64), R(75, 64)}, //
            {/*6*/ R(3, 80), 0, 0, R(3, 16), R(3, 20)}, //
            {/*7*/ R(29443841, 614563906), 0, 0, R(77736538, 692538347),
             -R(28693883, 1125000000), R(23124283, 1800000000)}, //
            {/*8*/ R(16016141, 946692911), 0, 0, R(61564180, 158732637),
             R(22789713, 633445777), R(545815736, 2771057229),
             -R(180193667, 1043307555)}, //
            {/*9*/ R(39632708, 573591083), 0, 0, -R(433636366, 683701615),
             -R(421739975, 2616292301), R(100302831, 723423059),
             R(790204164, 839813087), R(800635310, 3783071287)}, //
            {/*10*/ R(246121993, 1340847787), 0, 0,
             -R(37695042795, 15268766246), -R(309121744, 1061227803),
             -R(12992083, 490766935), R(6005943493, 2108947869),
             R(393006217, 1396673457), R(123872331, 1001029789)}, //
            {/*11*/ -R(1028468189, 846180014), 0, 0, R(8478235783, 508512852),
             R(1311729495, 1432422823), -R(10304129995, 1701304382),
             -R(48777925059, 3047939560), R(15336726248, 1032824649),
             -R(45442868181, 3398467696), R(3065993473, 597172653)}, //
            {/*12*/ R(185892177, 718116043), 0, 0, -R(3185094517, 667107341),
             -R(477755414, 1098053517), -R(703635378, 230739211),
             R(5731566787, 1027545527), R(5232866602, 850066563),
             -R(4093664535, 808688257), R(3962137247, 1805957418),
             R(65686358, 487910083)}, //
            {/*13*/ R(403863854, 491063109), 0, 0, -R(5068492393, 434740067),
             -R(411421997, 543043805), R(652783627, 914296604),
             R(11173962825, 925320556), -R(13158990841, 6184727034),
             R(3936647629, 1978049680), -R(160528059, 685178525),
             R(248638103, 1413531060), 0}, //
        },
        {R(14005451, 335480064), 0, 0, 0, 0, -R(59238493, 1068277825),
         R(181606767, 758867731), R(561292985, 797845732),
         -R(1041891430, 1371343529), R(760417239, 1151165299),
         R(118820643, 751138087), -R(528747749, 2220607170), R(1, 4)}};

    // Check Butcher tableau
    const size_t nsteps = get<0>(tableau).size();
    {
      for (size_t step = 0; step < nsteps; ++step)
        // TODO: Could allow <=
        assert(get<0>(tableau).at(step).size() == step);
      // TODO: Could allow <=
      assert(get<1>(tableau).size() == nsteps);
      const auto &bs = get<1>(tableau);
      T x = 0;
      for (const auto &b : bs)
        x += b;
      assert(fabs(x - 1) <= 10 * numeric_limits<T>::epsilon());
    }

    const auto old = copy_state(var, make_valid_all());

    vector<statecomp_t> ks;
    ks.reserve(nsteps);
    for (size_t step = 0; step < nsteps; ++step) {
      // Skip the first state vector calculation, it is always trivial
      if (step > 0) {
        const auto &as = get<0>(tableau).at(step);
        T c = 0;
        for (const auto &a : as)
          c += a;

        // Add scaled RHS to state vector
        vector<CCTK_REAL> factors;
        vector<const statecomp_t *> srcs;
        factors.reserve(as.size() + 1);
        srcs.reserve(as.size() + 1);
        factors.push_back(1.0);
        srcs.push_back(&old);
        for (size_t i = 0; i < as.size(); ++i) {
          if (as.at(i) != 0) {
            factors.push_back(as.at(i) * dt);
            srcs.push_back(&ks.at(i));
          }
        }
        calcupdate(step, c * dt, 0.0, factors, srcs);
        // TODO: Deallocate ks that are not needed any more
      }

      calcrhs(step + 1);
      ks.push_back(copy_state(rhs, make_valid_int()));
    }

    // Calculate new state vector
    const auto &bs = get<1>(tableau);
    vector<CCTK_REAL> factors;
    vector<const statecomp_t *> srcs;
    factors.reserve(bs.size() + 1);
    srcs.reserve(bs.size() + 1);
    factors.push_back(1);
    srcs.push_back(&old);
    for (size_t i = 0; i < bs.size(); ++i) {
      if (bs.at(i) != 0) {
        factors.push_back(bs.at(i) * dt);
        srcs.push_back(&ks.at(i));
      }
    }
    calcupdate(nsteps, dt, 0.0, factors, srcs);

  } else if (CCTK_EQUALS(method, "IMEX42L")) {
    run_imex(imex42l);

  } else if (CCTK_EQUALS(method, "IMEX32L")) {
    run_imex(imex32l);

  } else if (CCTK_EQUALS(method, "IMEX122") ||
             CCTK_EQUALS(method, "Implicit Euler")) {
    run_imex(imex122);

  } else if (CCTK_EQUALS(method, "ARK436L2SA")) {
    // 6 stages: the largest lincomb is the final update with
    // 1 + 5 + 5 = 11 nonzero sources (b[1] = 0); statecomp_t::lincomb
    // supports 16 (solve.cxx).
    run_imex(imex_ark436l2sa);

  } else {
    assert(0);
  }

  {
    static Timer timer_free_temps("ODESolvers::Solve::free_temps");
    Interval interval_free_temps(timer_free_temps);
    statecomp_t::free_tmp_mfabs();
  }

  // Reset current time
  *const_cast<CCTK_REAL *>(&cctkGH->cctk_time) = saved_time;

  // TODO: Update time here, and not during time level cycling in the driver
}

} // namespace ODESolvers
