#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

#define EXT_ENO_GROUP(CI, CJ, CK, II, IJ, IK, OI, OJ, OK)                      \
  extern template void                                                         \
  prolongate_interp_per_group_impl<CI, CJ, CK, II, IJ, IK, OI, OJ, OK,         \
                                   FB_NONE>(                                   \
      const amrex::FArrayBox &, int, amrex::FArrayBox &, int, int,             \
      const amrex::Box &, const amrex::IntVect &, int, int)
EXT_ENO_GROUP(VC, VC, CC, POLY, POLY, ENO, 3, 3, 2);
EXT_ENO_GROUP(VC, CC, VC, POLY, ENO, POLY, 3, 2, 3);
EXT_ENO_GROUP(VC, CC, CC, POLY, ENO, ENO, 3, 2, 2);
EXT_ENO_GROUP(CC, VC, VC, ENO, POLY, POLY, 2, 3, 3);
EXT_ENO_GROUP(CC, VC, CC, ENO, POLY, ENO, 2, 3, 2);
EXT_ENO_GROUP(CC, CC, VC, ENO, ENO, POLY, 2, 2, 3);
EXT_ENO_GROUP(CC, CC, CC, ENO, ENO, ENO, 2, 2, 2);
EXT_ENO_GROUP(VC, VC, CC, POLY, POLY, ENO, 5, 5, 2);
EXT_ENO_GROUP(VC, CC, VC, POLY, ENO, POLY, 5, 2, 5);
EXT_ENO_GROUP(VC, CC, CC, POLY, ENO, ENO, 5, 2, 2);
EXT_ENO_GROUP(CC, VC, VC, ENO, POLY, POLY, 2, 5, 5);
EXT_ENO_GROUP(CC, VC, CC, ENO, POLY, ENO, 2, 5, 2);
EXT_ENO_GROUP(CC, CC, VC, ENO, ENO, POLY, 2, 2, 5);
#undef EXT_ENO_GROUP

// Interpolate polynomially in vertex centred directions and conserve
// with 3rd order accuracy and a linear fallback in cell centred
// directions


static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, ENO, 3, 3, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c001_o3;
static prolongate_3d_rf2<VC, CC, VC, POLY, ENO, POLY, 3, 2, 3, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c010_o3;
static prolongate_3d_rf2<VC, CC, CC, POLY, ENO, ENO, 3, 2, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c011_o3;
static prolongate_3d_rf2<CC, VC, VC, ENO, POLY, POLY, 2, 3, 3, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c100_o3;
static prolongate_3d_rf2<CC, VC, CC, ENO, POLY, ENO, 2, 3, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c101_o3;
static prolongate_3d_rf2<CC, CC, VC, ENO, ENO, POLY, 2, 2, 3, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c110_o3;
static prolongate_3d_rf2<CC, CC, CC, ENO, ENO, ENO, 2, 2, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c111_o3;

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, ENO, 5, 5, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c001_o5;
static prolongate_3d_rf2<VC, CC, VC, POLY, ENO, POLY, 5, 2, 5, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c010_o5;
static prolongate_3d_rf2<VC, CC, CC, POLY, ENO, ENO, 5, 2, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c011_o5;
static prolongate_3d_rf2<CC, VC, VC, ENO, POLY, POLY, 2, 5, 5, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c100_o5;
static prolongate_3d_rf2<CC, VC, CC, ENO, POLY, ENO, 2, 5, 2, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c101_o5;
static prolongate_3d_rf2<CC, CC, VC, ENO, ENO, POLY, 2, 2, 5, FB_LINEAR>
    prolongate_poly_eno3lfb_3d_rf2_c110_o5;

#if 0
static prolongate_3d_rf2<VC, VC, VC, POLY, POLY, POLY, 7, 7, 7, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c000_o7;
static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, ENO, 7, 7, 3, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c001_o7;
static prolongate_3d_rf2<VC, CC, VC, POLY, ENO, POLY, 7, 3, 7, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c010_o7;
static prolongate_3d_rf2<VC, CC, CC, POLY, ENO, ENO, 7, 3, 3, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c011_o7;
static prolongate_3d_rf2<CC, VC, VC, ENO, POLY, POLY, 3, 7, 7, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c100_o7;
static prolongate_3d_rf2<CC, VC, CC, ENO, POLY, ENO, 3, 7, 3, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c101_o7;
static prolongate_3d_rf2<CC, CC, VC, ENO, ENO, POLY, 3, 3, 7, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c110_o7;
static prolongate_3d_rf2<CC, CC, CC, ENO, ENO, ENO, 3, 3, 3, FB_LINEAR>    prolongate_poly_eno3lfb_3d_rf2_c111_o7;
#endif

const std::map<int, std::array<amrex::Interpolater *, 8> >
    prolongate_poly_eno3lfb_3d_rf2{
        {1,
         {
             prolongate_poly_3d_rf2_c000_o1_ptr,
             prolongate_ddf_3d_rf2_c001_o1_ptr,
             prolongate_ddf_3d_rf2_c010_o1_ptr,
             prolongate_ddf_3d_rf2_c011_o1_ptr,
             prolongate_ddf_3d_rf2_c100_o1_ptr,
             prolongate_ddf_3d_rf2_c101_o1_ptr,
             prolongate_ddf_3d_rf2_c110_o1_ptr,
             prolongate_cons_3d_rf2_c111_o0_ptr,
         }},
        {3,
         {
             prolongate_poly_3d_rf2_c000_o3_ptr,
             &prolongate_poly_eno3lfb_3d_rf2_c001_o3,
             &prolongate_poly_eno3lfb_3d_rf2_c010_o3,
             &prolongate_poly_eno3lfb_3d_rf2_c011_o3,
             &prolongate_poly_eno3lfb_3d_rf2_c100_o3,
             &prolongate_poly_eno3lfb_3d_rf2_c101_o3,
             &prolongate_poly_eno3lfb_3d_rf2_c110_o3,
             &prolongate_poly_eno3lfb_3d_rf2_c111_o3,
         }},
        {5,
         {
             prolongate_poly_3d_rf2_c000_o5_ptr,
             &prolongate_poly_eno3lfb_3d_rf2_c001_o5,
             &prolongate_poly_eno3lfb_3d_rf2_c010_o5,
             &prolongate_poly_eno3lfb_3d_rf2_c011_o5,
             &prolongate_poly_eno3lfb_3d_rf2_c100_o5,
             &prolongate_poly_eno3lfb_3d_rf2_c101_o5,
             &prolongate_poly_eno3lfb_3d_rf2_c110_o5,
             &prolongate_poly_eno3lfb_3d_rf2_c111_o3,
         }},
#if 0
        {7,
         {
             &prolongate_poly_eno3lfb_3d_rf2_c000_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c001_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c010_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c011_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c100_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c101_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c110_o7,
             &prolongate_poly_eno3lfb_3d_rf2_c111_o7,
         }},
#endif
    };

} // namespace CarpetX
