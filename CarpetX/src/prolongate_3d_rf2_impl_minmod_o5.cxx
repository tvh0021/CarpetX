#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, MINMOD, 5, 5, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c001_o5;
static prolongate_3d_rf2<VC, CC, VC, POLY, MINMOD, POLY, 5, 1, 5, FB_NONE>
    prolongate_minmod_3d_rf2_c010_o5;
static prolongate_3d_rf2<VC, CC, CC, POLY, MINMOD, MINMOD, 5, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c011_o5;
static prolongate_3d_rf2<CC, VC, VC, MINMOD, POLY, POLY, 1, 5, 5, FB_NONE>
    prolongate_minmod_3d_rf2_c100_o5;
static prolongate_3d_rf2<CC, VC, CC, MINMOD, POLY, MINMOD, 1, 5, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c101_o5;
static prolongate_3d_rf2<CC, CC, VC, MINMOD, MINMOD, POLY, 1, 1, 5, FB_NONE>
    prolongate_minmod_3d_rf2_c110_o5;

extern constinit const std::array<amrex::Interpolater *, 6>
    prolongate_minmod_3d_rf2_o5_arr{
        &prolongate_minmod_3d_rf2_c001_o5, &prolongate_minmod_3d_rf2_c010_o5,
        &prolongate_minmod_3d_rf2_c011_o5, &prolongate_minmod_3d_rf2_c100_o5,
        &prolongate_minmod_3d_rf2_c101_o5, &prolongate_minmod_3d_rf2_c110_o5,
    };

} // namespace CarpetX
