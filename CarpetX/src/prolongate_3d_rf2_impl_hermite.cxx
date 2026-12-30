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

static prolongate_3d_rf2<VC, VC, VC, HERMITE, HERMITE, HERMITE, 9, 9, 9,
                         FB_NONE>
    prolongate_hermite_3d_rf2_c000_o9;
static prolongate_3d_rf2<VC, VC, CC, HERMITE, HERMITE, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c001_o9;
static prolongate_3d_rf2<VC, CC, VC, HERMITE, CONS, HERMITE, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c010_o9;
static prolongate_3d_rf2<VC, CC, CC, HERMITE, CONS, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c011_o9;
static prolongate_3d_rf2<CC, VC, VC, CONS, HERMITE, HERMITE, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c100_o9;
static prolongate_3d_rf2<CC, VC, CC, CONS, HERMITE, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c101_o9;
static prolongate_3d_rf2<CC, CC, VC, CONS, CONS, HERMITE, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c110_o9;
static prolongate_3d_rf2<CC, CC, CC, CONS, CONS, CONS, 9, 9, 9, FB_NONE>
    prolongate_hermite_3d_rf2_c111_o9;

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
             &prolongate_hermite_3d_rf2_c000_o7,
             &prolongate_hermite_3d_rf2_c001_o7,
             &prolongate_hermite_3d_rf2_c010_o7,
             &prolongate_hermite_3d_rf2_c011_o7,
             &prolongate_hermite_3d_rf2_c100_o7,
             &prolongate_hermite_3d_rf2_c101_o7,
             &prolongate_hermite_3d_rf2_c110_o7,
             prolongate_natural_3d_rf2_c111_o7_ptr,
         }},
        {9,
         {
             &prolongate_hermite_3d_rf2_c000_o9,
             &prolongate_hermite_3d_rf2_c001_o9,
             &prolongate_hermite_3d_rf2_c010_o9,
             &prolongate_hermite_3d_rf2_c011_o9,
             &prolongate_hermite_3d_rf2_c100_o9,
             &prolongate_hermite_3d_rf2_c101_o9,
             &prolongate_hermite_3d_rf2_c110_o9,
             &prolongate_hermite_3d_rf2_c111_o9,
         }},
    };

} // namespace CarpetX
