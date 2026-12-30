#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

static prolongate_3d_rf2<VC, VC, VC, HERMITE, HERMITE, HERMITE, 9, 9, 9,
                         FB_NONE>
    prolongate_hermite_3d_rf2_c000_o9;
static prolongate_3d_rf2<VC, VC, CC, HERMITE, HERMITE, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c001_o9;
static prolongate_3d_rf2<VC, CC, VC, HERMITE, CONS, HERMITE, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c010_o9;
static prolongate_3d_rf2<VC, CC, CC, HERMITE, CONS, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c011_o9;

extern constinit const std::array<amrex::Interpolater *, 4>
    prolongate_hermite_3d_rf2_o9a_arr{
        &prolongate_hermite_3d_rf2_c000_o9, &prolongate_hermite_3d_rf2_c001_o9,
        &prolongate_hermite_3d_rf2_c010_o9, &prolongate_hermite_3d_rf2_c011_o9,
    };

} // namespace CarpetX
