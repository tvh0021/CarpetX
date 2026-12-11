// gpu4 phase A0: refuse parameter values whose behaviour is not implemented yet.

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

namespace ODESolvers {

extern "C" void ODESolvers_CheckImexParams(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (!CCTK_EQUALS(imex_stage_base_poststep, "full"))
    CCTK_VPARAMWARN("imex_stage_base_poststep = \"%s\": not yet implemented "
                    "(gpu4 phase D1)",
                    imex_stage_base_poststep);
}

} // namespace ODESolvers
