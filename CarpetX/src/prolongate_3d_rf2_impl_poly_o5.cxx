#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<VC, VC, VC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c000_o5;
static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c001_o5;
static prolongate_3d_rf2<VC, CC, VC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c010_o5;
static prolongate_3d_rf2<VC, CC, CC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c011_o5;
static prolongate_3d_rf2<CC, VC, VC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c100_o5;
static prolongate_3d_rf2<CC, VC, CC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c101_o5;
static prolongate_3d_rf2<CC, CC, VC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c110_o5;
static prolongate_3d_rf2<CC, CC, CC, POLY, POLY, POLY, 5, 5, 5, FB_NONE>
    prolongate_poly_3d_rf2_c111_o5;

constinit amrex::Interpolater *const prolongate_poly_3d_rf2_c000_o5_ptr =
    &prolongate_poly_3d_rf2_c000_o5;

extern constinit const std::array<amrex::Interpolater *, 8>
    prolongate_poly_3d_rf2_o5_arr{
        &prolongate_poly_3d_rf2_c000_o5, &prolongate_poly_3d_rf2_c001_o5,
        &prolongate_poly_3d_rf2_c010_o5, &prolongate_poly_3d_rf2_c011_o5,
        &prolongate_poly_3d_rf2_c100_o5, &prolongate_poly_3d_rf2_c101_o5,
        &prolongate_poly_3d_rf2_c110_o5, &prolongate_poly_3d_rf2_c111_o5,
    };

} // namespace CarpetX
