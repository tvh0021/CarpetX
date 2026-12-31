#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

// Minmod (tensor product) interpolation

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, MINMOD, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c001_o1;
static prolongate_3d_rf2<VC, CC, VC, POLY, MINMOD, POLY, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c010_o1;
static prolongate_3d_rf2<VC, CC, CC, POLY, MINMOD, MINMOD, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c011_o1;
static prolongate_3d_rf2<CC, VC, VC, MINMOD, POLY, POLY, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c100_o1;
static prolongate_3d_rf2<CC, VC, CC, MINMOD, POLY, MINMOD, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c101_o1;
static prolongate_3d_rf2<CC, CC, VC, MINMOD, MINMOD, POLY, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c110_o1;
static prolongate_3d_rf2<CC, CC, CC, MINMOD, MINMOD, MINMOD, 1, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c111_o1;

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, MINMOD, 3, 3, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c001_o3;
static prolongate_3d_rf2<VC, CC, VC, POLY, MINMOD, POLY, 3, 1, 3, FB_NONE>
    prolongate_minmod_3d_rf2_c010_o3;
static prolongate_3d_rf2<VC, CC, CC, POLY, MINMOD, MINMOD, 3, 1, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c011_o3;
static prolongate_3d_rf2<CC, VC, VC, MINMOD, POLY, POLY, 1, 3, 3, FB_NONE>
    prolongate_minmod_3d_rf2_c100_o3;
static prolongate_3d_rf2<CC, VC, CC, MINMOD, POLY, MINMOD, 1, 3, 1, FB_NONE>
    prolongate_minmod_3d_rf2_c101_o3;
static prolongate_3d_rf2<CC, CC, VC, MINMOD, MINMOD, POLY, 1, 1, 3, FB_NONE>
    prolongate_minmod_3d_rf2_c110_o3;

extern const std::array<amrex::Interpolater *, 6>
    prolongate_minmod_3d_rf2_o5_arr;

const std::map<int, std::array<amrex::Interpolater *, 8> >
    prolongate_minmod_3d_rf2{
        {1,
         {
             prolongate_poly_3d_rf2_c000_o1_ptr,
             &prolongate_minmod_3d_rf2_c001_o1,
             &prolongate_minmod_3d_rf2_c010_o1,
             &prolongate_minmod_3d_rf2_c011_o1,
             &prolongate_minmod_3d_rf2_c100_o1,
             &prolongate_minmod_3d_rf2_c101_o1,
             &prolongate_minmod_3d_rf2_c110_o1,
             &prolongate_minmod_3d_rf2_c111_o1,
         }},
        {3,
         {
             prolongate_poly_3d_rf2_c000_o3_ptr,
             &prolongate_minmod_3d_rf2_c001_o3,
             &prolongate_minmod_3d_rf2_c010_o3,
             &prolongate_minmod_3d_rf2_c011_o3,
             &prolongate_minmod_3d_rf2_c100_o3,
             &prolongate_minmod_3d_rf2_c101_o3,
             &prolongate_minmod_3d_rf2_c110_o3,
             &prolongate_minmod_3d_rf2_c111_o1,
         }},
        {5,
         {
             prolongate_poly_3d_rf2_c000_o5_ptr,
             prolongate_minmod_3d_rf2_o5_arr[0],
             prolongate_minmod_3d_rf2_o5_arr[1],
             prolongate_minmod_3d_rf2_o5_arr[2],
             prolongate_minmod_3d_rf2_o5_arr[3],
             prolongate_minmod_3d_rf2_o5_arr[4],
             prolongate_minmod_3d_rf2_o5_arr[5],
             &prolongate_minmod_3d_rf2_c111_o1,
         }},
    };

} // namespace CarpetX
