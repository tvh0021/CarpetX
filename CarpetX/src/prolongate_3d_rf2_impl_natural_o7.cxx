#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, CONS, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c001_o7;
static prolongate_3d_rf2<VC, CC, VC, POLY, CONS, POLY, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c010_o7;
static prolongate_3d_rf2<VC, CC, CC, POLY, CONS, CONS, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c011_o7;
static prolongate_3d_rf2<CC, VC, VC, CONS, POLY, POLY, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c100_o7;
static prolongate_3d_rf2<CC, VC, CC, CONS, POLY, CONS, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c101_o7;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, POLY, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c110_o7;
static prolongate_3d_rf2<CC, CC, CC, CONS, CONS, CONS, 7, 7, 7, FB_NONE>
    prolongate_natural_3d_rf2_c111_o7;

constinit amrex::Interpolater *const prolongate_natural_3d_rf2_c111_o7_ptr =
    &prolongate_natural_3d_rf2_c111_o7;

extern constinit const std::array<amrex::Interpolater *, 7>
    prolongate_natural_3d_rf2_o7_arr{
        &prolongate_natural_3d_rf2_c001_o7, &prolongate_natural_3d_rf2_c010_o7,
        &prolongate_natural_3d_rf2_c011_o7, &prolongate_natural_3d_rf2_c100_o7,
        &prolongate_natural_3d_rf2_c101_o7, &prolongate_natural_3d_rf2_c110_o7,
        &prolongate_natural_3d_rf2_c111_o7,
    };

} // namespace CarpetX
