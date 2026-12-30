#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, CONS, 5, 5, 3, FB_LINEAR>
    prolongate_poly_cons3lfb_3d_rf2_c001_o5;
static prolongate_3d_rf2<VC, CC, VC, POLY, CONS, POLY, 5, 3, 5, FB_LINEAR>
    prolongate_poly_cons3lfb_3d_rf2_c010_o5;
static prolongate_3d_rf2<VC, CC, CC, POLY, CONS, CONS, 5, 3, 3, FB_LINEAR>
    prolongate_poly_cons3lfb_3d_rf2_c011_o5;
static prolongate_3d_rf2<CC, VC, VC, CONS, POLY, POLY, 3, 5, 5, FB_LINEAR>
    prolongate_poly_cons3lfb_3d_rf2_c100_o5;
static prolongate_3d_rf2<CC, VC, CC, CONS, POLY, CONS, 3, 5, 3, FB_LINEAR>
    prolongate_poly_cons3lfb_3d_rf2_c101_o5;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, POLY, 3, 3, 5, FB_LINEAR>
    prolongate_poly_cons3lfb_3d_rf2_c110_o5;

constinit amrex::Interpolater *const prolongate_poly_cons3lfb_3d_rf2_c001_o5_ptr =
    &prolongate_poly_cons3lfb_3d_rf2_c001_o5;
constinit amrex::Interpolater *const prolongate_poly_cons3lfb_3d_rf2_c010_o5_ptr =
    &prolongate_poly_cons3lfb_3d_rf2_c010_o5;
constinit amrex::Interpolater *const prolongate_poly_cons3lfb_3d_rf2_c011_o5_ptr =
    &prolongate_poly_cons3lfb_3d_rf2_c011_o5;
constinit amrex::Interpolater *const prolongate_poly_cons3lfb_3d_rf2_c100_o5_ptr =
    &prolongate_poly_cons3lfb_3d_rf2_c100_o5;
constinit amrex::Interpolater *const prolongate_poly_cons3lfb_3d_rf2_c101_o5_ptr =
    &prolongate_poly_cons3lfb_3d_rf2_c101_o5;
constinit amrex::Interpolater *const prolongate_poly_cons3lfb_3d_rf2_c110_o5_ptr =
    &prolongate_poly_cons3lfb_3d_rf2_c110_o5;

} // namespace CarpetX
