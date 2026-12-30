#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<VC, VC, VC, HERMITE, HERMITE, HERMITE, 7, 7, 7,
                         FB_NONE>
    prolongate_hermite_3d_rf2_c000_o7;
static prolongate_3d_rf2<VC, VC, CC, HERMITE, HERMITE, CONS, 7, 7, 7, FB_NONE>
    prolongate_hermite_3d_rf2_c001_o7;
static prolongate_3d_rf2<VC, CC, VC, HERMITE, CONS, HERMITE, 7, 7, 7, FB_NONE>
    prolongate_hermite_3d_rf2_c010_o7;
static prolongate_3d_rf2<VC, CC, CC, HERMITE, CONS, CONS, 7, 7, 7, FB_NONE>
    prolongate_hermite_3d_rf2_c011_o7;
static prolongate_3d_rf2<CC, VC, VC, CONS, HERMITE, HERMITE, 7, 7, 7, FB_NONE>
    prolongate_hermite_3d_rf2_c100_o7;
static prolongate_3d_rf2<CC, VC, CC, CONS, HERMITE, CONS, 7, 7, 7, FB_NONE>
    prolongate_hermite_3d_rf2_c101_o7;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, HERMITE, 7, 7, 7, FB_NONE>
    prolongate_hermite_3d_rf2_c110_o7;

extern constinit const std::array<amrex::Interpolater *, 7>
    prolongate_hermite_3d_rf2_o7_arr{
        &prolongate_hermite_3d_rf2_c000_o7, &prolongate_hermite_3d_rf2_c001_o7,
        &prolongate_hermite_3d_rf2_c010_o7, &prolongate_hermite_3d_rf2_c011_o7,
        &prolongate_hermite_3d_rf2_c100_o7, &prolongate_hermite_3d_rf2_c101_o7,
        &prolongate_hermite_3d_rf2_c110_o7,
    };

} // namespace CarpetX
