#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<CC, VC, VC, CONS, HERMITE, HERMITE, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c100_o9;
static prolongate_3d_rf2<CC, VC, CC, CONS, HERMITE, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c101_o9;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, HERMITE, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c110_o9;
static prolongate_3d_rf2<CC, CC, CC, CONS, CONS, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c111_o9;

extern constinit const std::array<amrex::Interpolater *, 4>
    prolongate_hermite_3d_rf2_o9b_arr{
        &prolongate_hermite_3d_rf2_c100_o9, &prolongate_hermite_3d_rf2_c101_o9,
        &prolongate_hermite_3d_rf2_c110_o9, &prolongate_hermite_3d_rf2_c111_o9,
    };

} // namespace CarpetX
