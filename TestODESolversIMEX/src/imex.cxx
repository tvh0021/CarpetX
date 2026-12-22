#include <loop_device.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <cmath>
#include <complex>

namespace TestODESolversIMEX {
using std::complex;

constexpr int ncases = 8;
constexpr CCTK_REAL pi_4 = 0.78539816339744830961566084581987572;

// Per-cell parameters, copied out of the Cactus parameter arrays so that
// device lambdas capture them by value.
struct cases_t {
  CCTK_REAL lambda[ncases], eps[ncases], sigma[ncases];
};

cases_t get_cases() {
  DECLARE_CCTK_PARAMETERS;
  cases_t cases;
  for (int i = 0; i < ncases; ++i) {
    cases.lambda[i] = pr_lambda[i];
    cases.eps[i] = kaps_eps[i];
    cases.sigma[i] = be_sigma[i];
  }
  return cases;
}

// Cell i covers x in [i, i+1): the parfile sets xmin = 0 and dx = 1.
CCTK_DEVICE CCTK_HOST inline int cell_index(const Loop::PointDesc &p) {
  const int i = int(p.X[0]);
  return i < 0 ? 0 : i >= ncases ? ncases - 1 : i;
}

// The resistive Maxwell mode B' = -ikE, E' = -ikB - sigma (E - vB):
// eigenvalues lam^2 + sigma lam + k^2 + i k sigma v = 0 (slow ls, fast lf)
// with eigenvectors (1, i lam / k). Host only.
struct be_mode_t {
  complex<double> ls, lf, es, ef;
  be_mode_t(const double sigma, const double k, const double v) {
    const complex<double> I(0, 1);
    const complex<double> c = k * k + I * k * sigma * v;
    complex<double> root = std::sqrt(sigma * sigma - 4.0 * c);
    if (root.real() < 0)
      root = -root;
    if (sigma == 0) {
      ls = I * k;
      lf = -I * k;
    } else {
      ls = -2.0 * c / (sigma + root);
      lf = -sigma - ls;
    }
    es = I * ls / k;
    ef = I * lf / k;
  }
  void exact(const complex<double> B0, const complex<double> E0,
             const double t, complex<double> &B, complex<double> &E) const {
    const complex<double> b = (E0 - es * B0) / (ef - es);
    const complex<double> a = B0 - b;
    const complex<double> gs = std::exp(ls * t), gf = std::exp(lf * t);
    B = a * gs + b * gf;
    E = a * es * gs + b * ef * gf;
  }
};

extern "C" void TestODESolversIMEX_Initial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestODESolversIMEX_Initial;
  DECLARE_CCTK_PARAMETERS;

  if (cctk_time != 0)
    CCTK_VERROR("Initial data are set up for t = 0, not t = %.17g",
                double(cctk_time));
  CCTK_REAL es_re[ncases], es_im[ncases];
  for (int i = 0; i < ncases; ++i) {
    const be_mode_t mode(be_sigma[i], be_k, be_v);
    es_re[i] = mode.es.real();
    es_im[i] = mode.es.imag();
  }
  const CCTK_REAL v = be_v;

  grid.loop_int<1, 1, 1>(grid.nghostzones, [&](const Loop::PointDesc &p) {
    if (p.DX[0] != 1 || p.X[0] - int(p.X[0]) != CCTK_REAL(0.5) ||
        p.X[0] < 0 || p.X[0] > ncases)
      CCTK_VERROR("Cell layout must be xmin = 0, dx = 1, at most %d cells; "
                  "found x = %g, dx = %g",
                  ncases, double(p.X[0]), double(p.DX[0]));
    const int i = cell_index(p);
    pr_y(p.I) = std::sin(pi_4); // phi(0)
    kaps_y1(p.I) = 1;
    kaps_y2(p.I) = 1;
    be_Br(p.I) = 1;
    be_Bi(p.I) = 0;
    be_Er(p.I) = es_re[i];
    be_Ei(p.I) = es_im[i];
    beu_Br(p.I) = 1;
    beu_Bi(p.I) = 0;
    beu_Er(p.I) = v + 1;
    beu_Ei(p.I) = 0;
  });
}

extern "C" void TestODESolversIMEX_RHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestODESolversIMEX_RHS;
  DECLARE_CCTK_PARAMETERS;

  const CCTK_REAL t = cctk_time;
  const CCTK_REAL k = be_k;
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        pr_y_rhs(p.I) = std::cos(t + pi_4); // phi'(t)
        const CCTK_REAL y1 = kaps_y1(p.I), y2 = kaps_y2(p.I);
        kaps_y1_rhs(p.I) = -2 * y1;
        kaps_y2_rhs(p.I) = y1 - y2 * (1 + y2);
        // F = (-ikE, -ikB)
        be_Br_rhs(p.I) = k * be_Ei(p.I);
        be_Bi_rhs(p.I) = -k * be_Er(p.I);
        be_Er_rhs(p.I) = k * be_Bi(p.I);
        be_Ei_rhs(p.I) = -k * be_Br(p.I);
        beu_Br_rhs(p.I) = k * beu_Ei(p.I);
        beu_Bi_rhs(p.I) = -k * beu_Er(p.I);
        beu_Er_rhs(p.I) = k * beu_Bi(p.I);
        beu_Ei_rhs(p.I) = -k * beu_Br(p.I);
      });
}

extern "C" void TestODESolversIMEX_ImplicitRHS(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestODESolversIMEX_ImplicitRHS;
  DECLARE_CCTK_PARAMETERS;

  const CCTK_REAL t = cctk_time;
  const CCTK_REAL v = be_v;
  const cases_t cases = get_cases();
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int i = cell_index(p);
        const CCTK_REAL lambda = cases.lambda[i], eps = cases.eps[i],
                        sigma = cases.sigma[i];
        pr_y_rhs(p.I) = lambda * (pr_y(p.I) - std::sin(t + pi_4));
        const CCTK_REAL y1 = kaps_y1(p.I), y2 = kaps_y2(p.I);
        kaps_y1_rhs(p.I) = -(y1 - y2 * y2) / eps;
        kaps_y2_rhs(p.I) = 0;
        // G = (0, -sigma (E - vB))
        be_Br_rhs(p.I) = 0;
        be_Bi_rhs(p.I) = 0;
        be_Er_rhs(p.I) = -sigma * (be_Er(p.I) - v * be_Br(p.I));
        be_Ei_rhs(p.I) = -sigma * (be_Ei(p.I) - v * be_Bi(p.I));
        beu_Br_rhs(p.I) = 0;
        beu_Bi_rhs(p.I) = 0;
        beu_Er_rhs(p.I) = -sigma * (beu_Er(p.I) - v * beu_Br(p.I));
        beu_Ei_rhs(p.I) = -sigma * (beu_Ei(p.I) - v * beu_Bi(p.I));
      });
}

extern "C" void TestODESolversIMEX_ImplicitStep(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestODESolversIMEX_ImplicitStep;
  DECLARE_CCTK_PARAMETERS;

  // ODESolvers sets cctk_delta_time = a_imp[i][i] * dt and cctk_time to the
  // implicit stage time; solve Y = base + h G(Y, t) in place.
  const CCTK_REAL h = cctk_delta_time;
  const CCTK_REAL t = cctk_time;
  const CCTK_REAL v = be_v;
  const cases_t cases = get_cases();
  grid.loop_int_device<1, 1, 1>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int i = cell_index(p);
        const CCTK_REAL lambda = cases.lambda[i], eps = cases.eps[i],
                        sigma = cases.sigma[i];
        pr_y(p.I) = (pr_y(p.I) - h * lambda * std::sin(t + pi_4)) /
                    (1 - h * lambda);
        const CCTK_REAL K = h / eps;
        const CCTK_REAL y2 = kaps_y2(p.I);
        kaps_y1(p.I) = (kaps_y1(p.I) + K * y2 * y2) / (1 + K);
        const CCTK_REAL S = h * sigma;
        be_Er(p.I) = (be_Er(p.I) + S * v * be_Br(p.I)) / (1 + S);
        be_Ei(p.I) = (be_Ei(p.I) + S * v * be_Bi(p.I)) / (1 + S);
        beu_Er(p.I) = (beu_Er(p.I) + S * v * beu_Br(p.I)) / (1 + S);
        beu_Ei(p.I) = (beu_Ei(p.I) + S * v * beu_Bi(p.I)) / (1 + S);
      });
}

extern "C" void TestODESolversIMEX_PostStep(CCTK_ARGUMENTS) {
  // Synchronization only (schedule.ccl)
}

extern "C" void TestODESolversIMEX_Output(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestODESolversIMEX_Output;
  DECLARE_CCTK_PARAMETERS;

  int type;
  const void *const itlast_ptr =
      CCTK_ParameterGet("cctk_itlast", "Cactus", &type);
  if (!itlast_ptr || type != PARAMETER_INT)
    CCTK_ERROR("Cannot read Cactus::cctk_itlast");
  if (cctk_iteration != *static_cast<const CCTK_INT *>(itlast_ptr))
    return;

  const double t = double(cctk_iteration) * double(cctk_delta_time);
  CCTK_VINFO("RESULT TIME iteration=%d dt=%.17e t=%.17e cctk_time=%.17e",
             int(cctk_iteration), double(cctk_delta_time), t,
             double(cctk_time));
  grid.loop_int<1, 1, 1>(grid.nghostzones, [&](const Loop::PointDesc &p) {
    const int i = cell_index(p);
    const double y_pr = std::sin(t + double(pi_4));
    CCTK_VINFO("RESULT PR cell=%d lambda=%.17g err=%.17e y=%.17e exact=%.17e",
               i, double(pr_lambda[i]), std::fabs(pr_y(p.I) - y_pr),
               double(pr_y(p.I)), y_pr);
    const double y1 = std::exp(-2 * t), y2 = std::exp(-t);
    CCTK_VINFO("RESULT KAPS cell=%d eps=%.17g err_y1=%.17e err_y2=%.17e", i,
               double(kaps_eps[i]), std::fabs(kaps_y1(p.I) - y1),
               std::fabs(kaps_y2(p.I) - y2));
    const be_mode_t mode(be_sigma[i], be_k, be_v);
    const struct {
      const char *label;
      complex<double> B0, E0, B, E;
    } runs[2] = {{"prep", 1.0, mode.es,
                  complex<double>(be_Br(p.I), be_Bi(p.I)),
                  complex<double>(be_Er(p.I), be_Ei(p.I))},
                 {"unprep", 1.0, be_v + 1.0,
                  complex<double>(beu_Br(p.I), beu_Bi(p.I)),
                  complex<double>(beu_Er(p.I), beu_Ei(p.I))}};
    for (const auto &run : runs) {
      complex<double> B, E;
      mode.exact(run.B0, run.E0, t, B, E);
      CCTK_VINFO("RESULT BE %s cell=%d sigma=%.17g err_B=%.17e err_E=%.17e",
                 run.label, i, double(be_sigma[i]), std::abs(run.B - B),
                 std::abs(run.E - E));
    }
  });
}

} // namespace TestODESolversIMEX
