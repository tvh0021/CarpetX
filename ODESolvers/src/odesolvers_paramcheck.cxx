// gpu4 phase A0/D1: refuse parameter values whose behaviour is not implemented.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include "imex_tableaux.hxx"

namespace ODESolvers {

extern "C" void ODESolvers_CheckImexParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  // gpu4 D1 implemented imex_stage_base_poststep = "light" (the subcycling
  // driver refuses it in ODESolvers_InitConstants). The light stage base
  // only changes IMEX methods; refuse it with an explicit method so a
  // parameter that would have no effect is not silently accepted.
  if (CCTK_EQUALS(imex_stage_base_poststep, "light") &&
      !imex_tableau_for_method(method))
    CCTK_VPARAMWARN("imex_stage_base_poststep = \"light\" has no effect with "
                    "the explicit method \"%s\"",
                    method);
}

} // namespace ODESolvers
