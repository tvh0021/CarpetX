#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

// DDF interpolation

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, CONS, 1, 1, 0, FB_NONE>
    prolongate_ddf_3d_rf2_c001_o1;
static prolongate_3d_rf2<VC, CC, VC, POLY, CONS, POLY, 1, 0, 1, FB_NONE>
    prolongate_ddf_3d_rf2_c010_o1;
static prolongate_3d_rf2<VC, CC, CC, POLY, CONS, CONS, 1, 0, 0, FB_NONE>
    prolongate_ddf_3d_rf2_c011_o1;
static prolongate_3d_rf2<CC, VC, VC, CONS, POLY, POLY, 0, 1, 1, FB_NONE>
    prolongate_ddf_3d_rf2_c100_o1;
static prolongate_3d_rf2<CC, VC, CC, CONS, POLY, CONS, 0, 1, 0, FB_NONE>
    prolongate_ddf_3d_rf2_c101_o1;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, POLY, 0, 0, 1, FB_NONE>
    prolongate_ddf_3d_rf2_c110_o1;

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, CONS, 3, 3, 2, FB_NONE>
    prolongate_ddf_3d_rf2_c001_o3;
static prolongate_3d_rf2<VC, CC, VC, POLY, CONS, POLY, 3, 2, 3, FB_NONE>
    prolongate_ddf_3d_rf2_c010_o3;
static prolongate_3d_rf2<VC, CC, CC, POLY, CONS, CONS, 3, 2, 2, FB_NONE>
    prolongate_ddf_3d_rf2_c011_o3;
static prolongate_3d_rf2<CC, VC, VC, CONS, POLY, POLY, 2, 3, 3, FB_NONE>
    prolongate_ddf_3d_rf2_c100_o3;
static prolongate_3d_rf2<CC, VC, CC, CONS, POLY, CONS, 2, 3, 2, FB_NONE>
    prolongate_ddf_3d_rf2_c101_o3;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, POLY, 2, 2, 3, FB_NONE>
    prolongate_ddf_3d_rf2_c110_o3;

constinit amrex::Interpolater *const prolongate_ddf_3d_rf2_c001_o1_ptr = &prolongate_ddf_3d_rf2_c001_o1;
constinit amrex::Interpolater *const prolongate_ddf_3d_rf2_c010_o1_ptr = &prolongate_ddf_3d_rf2_c010_o1;
constinit amrex::Interpolater *const prolongate_ddf_3d_rf2_c011_o1_ptr = &prolongate_ddf_3d_rf2_c011_o1;
constinit amrex::Interpolater *const prolongate_ddf_3d_rf2_c100_o1_ptr = &prolongate_ddf_3d_rf2_c100_o1;
constinit amrex::Interpolater *const prolongate_ddf_3d_rf2_c101_o1_ptr = &prolongate_ddf_3d_rf2_c101_o1;
constinit amrex::Interpolater *const prolongate_ddf_3d_rf2_c110_o1_ptr = &prolongate_ddf_3d_rf2_c110_o1;
extern const std::array<amrex::Interpolater *, 7> prolongate_ddf_3d_rf2_o5_arr;
extern const std::array<amrex::Interpolater *, 7> prolongate_ddf_3d_rf2_o7_arr;

const std::map<int, std::array<amrex::Interpolater *, 8> >
    prolongate_ddf_3d_rf2{
        {1,
         {
             prolongate_poly_3d_rf2_c000_o1_ptr,
             &prolongate_ddf_3d_rf2_c001_o1,
             &prolongate_ddf_3d_rf2_c010_o1,
             &prolongate_ddf_3d_rf2_c011_o1,
             &prolongate_ddf_3d_rf2_c100_o1,
             &prolongate_ddf_3d_rf2_c101_o1,
             &prolongate_ddf_3d_rf2_c110_o1,
             prolongate_cons_3d_rf2_c111_o0_ptr,
         }},
        {3,
         {
             prolongate_poly_3d_rf2_c000_o3_ptr,
             &prolongate_ddf_3d_rf2_c001_o3,
             &prolongate_ddf_3d_rf2_c010_o3,
             &prolongate_ddf_3d_rf2_c011_o3,
             &prolongate_ddf_3d_rf2_c100_o3,
             &prolongate_ddf_3d_rf2_c101_o3,
             &prolongate_ddf_3d_rf2_c110_o3,
             prolongate_cons_3d_rf2_c111_o1_ptr,
         }},
        {5,
         {
             prolongate_poly_3d_rf2_c000_o5_ptr,
             prolongate_ddf_3d_rf2_o5_arr[0],
             prolongate_ddf_3d_rf2_o5_arr[1],
             prolongate_ddf_3d_rf2_o5_arr[2],
             prolongate_ddf_3d_rf2_o5_arr[3],
             prolongate_ddf_3d_rf2_o5_arr[4],
             prolongate_ddf_3d_rf2_o5_arr[5],
             prolongate_ddf_3d_rf2_o5_arr[6],
         }},
        {7,
         {
             prolongate_poly_3d_rf2_c000_o7_ptr,
             prolongate_ddf_3d_rf2_o7_arr[0],
             prolongate_ddf_3d_rf2_o7_arr[1],
             prolongate_ddf_3d_rf2_o7_arr[2],
             prolongate_ddf_3d_rf2_o7_arr[3],
             prolongate_ddf_3d_rf2_o7_arr[4],
             prolongate_ddf_3d_rf2_o7_arr[5],
             prolongate_ddf_3d_rf2_o7_arr[6],
         }},
    };

} // namespace CarpetX
