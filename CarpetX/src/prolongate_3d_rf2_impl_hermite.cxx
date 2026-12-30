#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

// Hermite interpolation



static prolongate_3d_rf2<VC, VC, VC, HERMITE, HERMITE, HERMITE, 5, 5, 5,
                         FB_NONE>
    prolongate_hermite_3d_rf2_c000_o5;
static prolongate_3d_rf2<VC, VC, CC, HERMITE, HERMITE, CONS, 5, 5, 5, FB_NONE>
    prolongate_hermite_3d_rf2_c001_o5;
static prolongate_3d_rf2<VC, CC, VC, HERMITE, CONS, HERMITE, 5, 5, 5, FB_NONE>
    prolongate_hermite_3d_rf2_c010_o5;
static prolongate_3d_rf2<VC, CC, CC, HERMITE, CONS, CONS, 5, 5, 5, FB_NONE>
    prolongate_hermite_3d_rf2_c011_o5;
static prolongate_3d_rf2<CC, VC, VC, CONS, HERMITE, HERMITE, 5, 5, 5, FB_NONE>
    prolongate_hermite_3d_rf2_c100_o5;
static prolongate_3d_rf2<CC, VC, CC, CONS, HERMITE, CONS, 5, 5, 5, FB_NONE>
    prolongate_hermite_3d_rf2_c101_o5;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, HERMITE, 5, 5, 5, FB_NONE>
    prolongate_hermite_3d_rf2_c110_o5;

extern const std::array<amrex::Interpolater *, 7>
    prolongate_hermite_3d_rf2_o7_arr;
extern const std::array<amrex::Interpolater *, 4>
    prolongate_hermite_3d_rf2_o9a_arr;
extern const std::array<amrex::Interpolater *, 4>
    prolongate_hermite_3d_rf2_o9b_arr;

const std::map<int, std::array<amrex::Interpolater *, 8> >
    prolongate_hermite_3d_rf2{
        {1,
         {
             prolongate_poly_3d_rf2_c000_o1_ptr,
             prolongate_natural_3d_rf2_c001_o1_ptr,
             prolongate_natural_3d_rf2_c010_o1_ptr,
             prolongate_natural_3d_rf2_c011_o1_ptr,
             prolongate_natural_3d_rf2_c100_o1_ptr,
             prolongate_natural_3d_rf2_c101_o1_ptr,
             prolongate_natural_3d_rf2_c110_o1_ptr,
             prolongate_natural_3d_rf2_c111_o1_ptr,
         }},
        {3,
         {
             prolongate_poly_3d_rf2_c000_o3_ptr,
             prolongate_natural_3d_rf2_c001_o3_ptr,
             prolongate_natural_3d_rf2_c010_o3_ptr,
             prolongate_natural_3d_rf2_c011_o3_ptr,
             prolongate_natural_3d_rf2_c100_o3_ptr,
             prolongate_natural_3d_rf2_c101_o3_ptr,
             prolongate_natural_3d_rf2_c110_o3_ptr,
             prolongate_natural_3d_rf2_c111_o3_ptr,
         }},
        {5,
         {
             &prolongate_hermite_3d_rf2_c000_o5,
             &prolongate_hermite_3d_rf2_c001_o5,
             &prolongate_hermite_3d_rf2_c010_o5,
             &prolongate_hermite_3d_rf2_c011_o5,
             &prolongate_hermite_3d_rf2_c100_o5,
             &prolongate_hermite_3d_rf2_c101_o5,
             &prolongate_hermite_3d_rf2_c110_o5,
             prolongate_natural_3d_rf2_c111_o5_ptr,
         }},
        {7,
         {
             prolongate_hermite_3d_rf2_o7_arr[0],
             prolongate_hermite_3d_rf2_o7_arr[1],
             prolongate_hermite_3d_rf2_o7_arr[2],
             prolongate_hermite_3d_rf2_o7_arr[3],
             prolongate_hermite_3d_rf2_o7_arr[4],
             prolongate_hermite_3d_rf2_o7_arr[5],
             prolongate_hermite_3d_rf2_o7_arr[6],
             prolongate_natural_3d_rf2_c111_o7_ptr,
         }},
        {9,
         {
             prolongate_hermite_3d_rf2_o9a_arr[0],
             prolongate_hermite_3d_rf2_o9a_arr[1],
             prolongate_hermite_3d_rf2_o9a_arr[2],
             prolongate_hermite_3d_rf2_o9a_arr[3],
             prolongate_hermite_3d_rf2_o9b_arr[0],
             prolongate_hermite_3d_rf2_o9b_arr[1],
             prolongate_hermite_3d_rf2_o9b_arr[2],
             prolongate_hermite_3d_rf2_o9b_arr[3],
         }},
    };

} // namespace CarpetX
