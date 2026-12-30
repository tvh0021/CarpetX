#include "prolongate_3d_rf2_impl.hxx"

namespace CarpetX {

// ENO (tensor product) interpolation

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, ENO, 3, 3, 2, FB_NONE>
    prolongate_eno_3d_rf2_c001_o3;
static prolongate_3d_rf2<VC, CC, VC, POLY, ENO, POLY, 3, 2, 3, FB_NONE>
    prolongate_eno_3d_rf2_c010_o3;
static prolongate_3d_rf2<VC, CC, CC, POLY, ENO, ENO, 3, 2, 2, FB_NONE>
    prolongate_eno_3d_rf2_c011_o3;
static prolongate_3d_rf2<CC, VC, VC, ENO, POLY, POLY, 2, 3, 3, FB_NONE>
    prolongate_eno_3d_rf2_c100_o3;
static prolongate_3d_rf2<CC, VC, CC, ENO, POLY, ENO, 2, 3, 2, FB_NONE>
    prolongate_eno_3d_rf2_c101_o3;
static prolongate_3d_rf2<CC, CC, VC, ENO, ENO, POLY, 2, 2, 3, FB_NONE>
    prolongate_eno_3d_rf2_c110_o3;
static prolongate_3d_rf2<CC, CC, CC, ENO, ENO, ENO, 2, 2, 2, FB_NONE>
    prolongate_eno_3d_rf2_c111_o3;

static prolongate_3d_rf2<VC, VC, CC, POLY, POLY, ENO, 5, 5, 2, FB_NONE>
    prolongate_eno_3d_rf2_c001_o5;
static prolongate_3d_rf2<VC, CC, VC, POLY, ENO, POLY, 5, 2, 5, FB_NONE>
    prolongate_eno_3d_rf2_c010_o5;
static prolongate_3d_rf2<VC, CC, CC, POLY, ENO, ENO, 5, 2, 2, FB_NONE>
    prolongate_eno_3d_rf2_c011_o5;
static prolongate_3d_rf2<CC, VC, VC, ENO, POLY, POLY, 2, 5, 5, FB_NONE>
    prolongate_eno_3d_rf2_c100_o5;
static prolongate_3d_rf2<CC, VC, CC, ENO, POLY, ENO, 2, 5, 2, FB_NONE>
    prolongate_eno_3d_rf2_c101_o5;
static prolongate_3d_rf2<CC, CC, VC, ENO, ENO, POLY, 2, 2, 5, FB_NONE>
    prolongate_eno_3d_rf2_c110_o5;

#define INST_ENO_GROUP(CI, CJ, CK, II, IJ, IK, OI, OJ, OK)                     \
  template void                                                                \
  prolongate_interp_per_group_impl<CI, CJ, CK, II, IJ, IK, OI, OJ, OK,         \
                                   FB_NONE>(                                   \
      const amrex::FArrayBox &, int, amrex::FArrayBox &, int, int,             \
      const amrex::Box &, const amrex::IntVect &, int, int)
INST_ENO_GROUP(VC, VC, CC, POLY, POLY, ENO, 3, 3, 2);
INST_ENO_GROUP(VC, CC, VC, POLY, ENO, POLY, 3, 2, 3);
INST_ENO_GROUP(VC, CC, CC, POLY, ENO, ENO, 3, 2, 2);
INST_ENO_GROUP(CC, VC, VC, ENO, POLY, POLY, 2, 3, 3);
INST_ENO_GROUP(CC, VC, CC, ENO, POLY, ENO, 2, 3, 2);
INST_ENO_GROUP(CC, CC, VC, ENO, ENO, POLY, 2, 2, 3);
INST_ENO_GROUP(CC, CC, CC, ENO, ENO, ENO, 2, 2, 2);
INST_ENO_GROUP(VC, VC, CC, POLY, POLY, ENO, 5, 5, 2);
INST_ENO_GROUP(VC, CC, VC, POLY, ENO, POLY, 5, 2, 5);
INST_ENO_GROUP(VC, CC, CC, POLY, ENO, ENO, 5, 2, 2);
INST_ENO_GROUP(CC, VC, VC, ENO, POLY, POLY, 2, 5, 5);
INST_ENO_GROUP(CC, VC, CC, ENO, POLY, ENO, 2, 5, 2);
INST_ENO_GROUP(CC, CC, VC, ENO, ENO, POLY, 2, 2, 5);
#undef INST_ENO_GROUP

const std::map<int, std::array<amrex::Interpolater *, 8> >
    prolongate_eno_3d_rf2{
        {3,
         {
             prolongate_poly_3d_rf2_c000_o3_ptr,
             &prolongate_eno_3d_rf2_c001_o3,
             &prolongate_eno_3d_rf2_c010_o3,
             &prolongate_eno_3d_rf2_c011_o3,
             &prolongate_eno_3d_rf2_c100_o3,
             &prolongate_eno_3d_rf2_c101_o3,
             &prolongate_eno_3d_rf2_c110_o3,
             &prolongate_eno_3d_rf2_c111_o3,
         }},
        {5,
         {
             prolongate_poly_3d_rf2_c000_o5_ptr,
             &prolongate_eno_3d_rf2_c001_o5,
             &prolongate_eno_3d_rf2_c010_o5,
             &prolongate_eno_3d_rf2_c011_o5,
             &prolongate_eno_3d_rf2_c100_o5,
             &prolongate_eno_3d_rf2_c101_o5,
             &prolongate_eno_3d_rf2_c110_o5,
             &prolongate_eno_3d_rf2_c111_o3,
         }},
    };

} // namespace CarpetX
