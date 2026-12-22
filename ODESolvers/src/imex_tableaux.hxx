#ifndef CARPETX_ODESOLVERS_IMEX_TABLEAUX_HXX
#define CARPETX_ODESOLVERS_IMEX_TABLEAUX_HXX

#include <cctk.h>

#include <array>
#include <limits>

namespace ODESolvers {

// Stage storage of imex_tableau_t. Seven, not six, so that a 7-stage
// additive scheme (e.g. Kennedy & Carpenter ARK4(3)7L[2]SA) fits without
// another struct change (gpu4 ledger K003). Entries at or beyond nstages
// must be zero; the drivers only read entries below nstages.
inline constexpr int imex_max_stages = 7;

// Shared by the ordinary and subcycling drivers. The explicit and implicit
// abscissae need not coincide; each partition must use its own stage time.
struct imex_tableau_t {
  int nstages;
  std::array<CCTK_REAL, imex_max_stages> c_exp, c_imp;
  std::array<std::array<CCTK_REAL, imex_max_stages>, imex_max_stages> a_exp,
      a_imp;
  std::array<CCTK_REAL, imex_max_stages> b_exp, b_imp;
};

// Izquierdo et al., arXiv:2211.00027v2, Table 10. The implicit part is
// L-stable; this does not imply a uniformly damped mixed stiff limit.
inline constexpr imex_tableau_t imex42l{
    4,
    {0, 1.0 / 2, 1.0 / 2, 1},
    {0, 1.0 / 2, 1.0 / 2, 1},
    {{{0, 0, 0, 0}, {1.0 / 2, 0, 0, 0},
      {0, 1.0 / 2, 0, 0}, {0, 0, 1, 0}}},
    {{{0, 0, 0, 0}, {1.0 / 4, 1.0 / 4, 0, 0},
      {0, 1.0 / 6, 1.0 / 3, 0}, {1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6}}},
    {1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6},
    {1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6}};

// Pareschi and Russo, arXiv:1009.2757, Table 5: IMEX-SSP3(3,3,2).
// gamma=1-1/sqrt(2). This replaces the inconsistent printed CK tableau
// formerly called IMEX32L, not a one-coefficient repair of that tableau.
inline constexpr CCTK_REAL imex_gamma =
    0.2928932188134524755991556378951509607;
inline constexpr imex_tableau_t imex32l{
    3,
    {0, 1, 1.0 / 2, 0},
    {imex_gamma, 1 - imex_gamma, 1.0 / 2, 0},
    {{{0, 0, 0, 0}, {1, 0, 0, 0},
      {1.0 / 4, 1.0 / 4, 0, 0}, {0, 0, 0, 0}}},
    {{{imex_gamma, 0, 0, 0}, {1 - 2 * imex_gamma, imex_gamma, 0, 0},
      {1.0 / 2 - imex_gamma, 0, imex_gamma, 0}, {0, 0, 0, 0}}},
    {1.0 / 6, 1.0 / 6, 2.0 / 3, 0},
    {1.0 / 6, 1.0 / 6, 2.0 / 3, 0}};

// Explicit/implicit midpoint: second order, A-stable but NOT L-stable.
// "Implicit Euler" remains a deprecated compatibility alias of this method.
inline constexpr imex_tableau_t imex122{
    2,
    {0, 1.0 / 2, 0, 0},
    {0, 1.0 / 2, 0, 0},
    {{{0, 0, 0, 0}, {1.0 / 2, 0, 0, 0},
      {0, 0, 0, 0}, {0, 0, 0, 0}}},
    {{{0, 0, 0, 0}, {0, 1.0 / 2, 0, 0},
      {0, 0, 0, 0}, {0, 0, 0, 0}}},
    {0, 1, 0, 0},
    {0, 1, 0, 0}};

// Kennedy & Carpenter, Appl. Numer. Math. 44 (2003) 139, ARK4(3)6L[2]SA:
// explicit first stage (a_imp[0][0] = 0), ESDIRK implicit part with diagonal
// 1/4, implicit part stiffly accurate, b_exp = b_imp, c_exp = c_imp. Additive
// order 4 (all 72 bi-coloured tree conditions; checked by
// ODESolvers/test/test_imex_order_conditions.py from this file).
// Typed from SUNDIALS v7.9.0 (tag commit
// 312fc0f3684f27209ca9dc9249d194436eb41a7a),
//   https://raw.githubusercontent.com/LLNL/sundials/v7.9.0/src/arkode/arkode_butcher_erk.def
//     ARKODE_ARK436L2SA_ERK_6_3_4
//   https://raw.githubusercontent.com/LLNL/sundials/v7.9.0/src/arkode/arkode_butcher_dirk.def
//     ARKODE_ARK436L2SA_DIRK_6_3_4
// and compared, all 44 nonzero coefficients exactly equal as rationals, with
// PETSc v3.26.2 src/ts/impls/arkimex/arkimex.c (TSARKIMEX4). The explicit
// coefficients are the paper's rational approximations: their row sums
// differ from c by up to 2.5e-26, below double precision.
inline constexpr imex_tableau_t imex_ark436l2sa{
    6,
    {0, 1.0 / 2, 83.0 / 250, 31.0 / 50, 17.0 / 20, 1},
    {0, 1.0 / 2, 83.0 / 250, 31.0 / 50, 17.0 / 20, 1},
    {{{0, 0, 0, 0, 0, 0},
      {1.0 / 2, 0, 0, 0, 0, 0},
      {13861.0 / 62500, 6889.0 / 62500, 0, 0, 0, 0},
      {-116923316275.0 / 2393684061468, -2731218467317.0 / 15368042101831,
       9408046702089.0 / 11113171139209, 0, 0, 0},
      {-451086348788.0 / 2902428689909, -2682348792572.0 / 7519795681897,
       12662868775082.0 / 11960479115383, 3355817975965.0 / 11060851509271,
       0, 0},
      {647845179188.0 / 3216320057751, 73281519250.0 / 8382639484533,
       552539513391.0 / 3454668386233, 3354512671639.0 / 8306763924573,
       4040.0 / 17871, 0}}},
    {{{0, 0, 0, 0, 0, 0},
      {1.0 / 4, 1.0 / 4, 0, 0, 0, 0},
      {8611.0 / 62500, -1743.0 / 31250, 1.0 / 4, 0, 0, 0},
      {5012029.0 / 34652500, -654441.0 / 2922500, 174375.0 / 388108, 1.0 / 4,
       0, 0},
      {15267082809.0 / 155376265600, -71443401.0 / 120774400,
       730878875.0 / 902184768, 2285395.0 / 8070912, 1.0 / 4, 0},
      {82889.0 / 524892, 0, 15625.0 / 83664, 69875.0 / 102672,
       -2260.0 / 8211, 1.0 / 4}}},
    {82889.0 / 524892, 0, 15625.0 / 83664, 69875.0 / 102672, -2260.0 / 8211,
     1.0 / 4},
    {82889.0 / 524892, 0, 15625.0 / 83664, 69875.0 / 102672, -2260.0 / 8211,
     1.0 / 4}};

constexpr bool imex_tableau_consistent(const imex_tableau_t &tableau) {
  const auto close = [](const CCTK_REAL x, const CCTK_REAL y) {
    constexpr CCTK_REAL tolerance =
        64 * std::numeric_limits<CCTK_REAL>::epsilon();
    const CCTK_REAL difference = x - y;
    return difference >= -tolerance && difference <= tolerance;
  };
  if (tableau.nstages < 1 || tableau.nstages > imex_max_stages)
    return false;
  // Unused stage storage must be zero, so that no driver loop that runs to
  // nstages can be affected by stale entries.
  for (int i = 0; i < imex_max_stages; ++i) {
    for (int j = 0; j < imex_max_stages; ++j)
      if ((i >= tableau.nstages || j >= tableau.nstages) &&
          (tableau.a_exp[i][j] != 0 || tableau.a_imp[i][j] != 0))
        return false;
    if (i >= tableau.nstages &&
        (tableau.b_exp[i] != 0 || tableau.b_imp[i] != 0 ||
         tableau.c_exp[i] != 0 || tableau.c_imp[i] != 0))
      return false;
  }
  CCTK_REAL sum_exp = 0, sum_imp = 0;
  CCTK_REAL ee = 0, ei = 0, ie = 0, ii = 0;
  for (int i = 0; i < tableau.nstages; ++i) {
    CCTK_REAL c_exp = 0, c_imp = 0;
    for (int j = 0; j < tableau.nstages; ++j) {
      if ((j >= i && tableau.a_exp[i][j] != 0) ||
          (j > i && tableau.a_imp[i][j] != 0))
        return false;
      c_exp += tableau.a_exp[i][j];
      c_imp += tableau.a_imp[i][j];
    }
    if (!close(c_exp, tableau.c_exp[i]) ||
        !close(c_imp, tableau.c_imp[i]))
      return false;
    sum_exp += tableau.b_exp[i];
    sum_imp += tableau.b_imp[i];
    ee += tableau.b_exp[i] * c_exp;
    ei += tableau.b_exp[i] * c_imp;
    ie += tableau.b_imp[i] * c_exp;
    ii += tableau.b_imp[i] * c_imp;
  }
  return close(sum_exp, 1) && close(sum_imp, 1) && close(ee, 0.5) &&
         close(ei, 0.5) && close(ie, 0.5) && close(ii, 0.5);
}

static_assert(imex_tableau_consistent(imex42l));
static_assert(imex_tableau_consistent(imex32l));
static_assert(imex_tableau_consistent(imex122));
static_assert(imex_tableau_consistent(imex_ark436l2sa));
static_assert(imex_ark436l2sa.a_imp[0][0] == 0 &&
              imex_ark436l2sa.a_imp[5][5] == 1.0 / 4);

// The tableau selected by ODESolvers::method, or nullptr if the method is not
// an IMEX method. Host only.
const imex_tableau_t *imex_tableau_for_method(const char *method);

} // namespace ODESolvers

#endif // CARPETX_ODESOLVERS_IMEX_TABLEAUX_HXX
