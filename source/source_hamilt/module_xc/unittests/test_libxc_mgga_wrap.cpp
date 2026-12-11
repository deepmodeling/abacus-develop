#include "../libxc_abacus.h"
#include "../xc_functional.h"
#include "../test/xctest.h"
#include "gtest/gtest.h"

/************************************************
 *  unit test of functionals
 ***********************************************/

// For more information of the functions, check the comment of xc_functional.h
// mGGA Functional (SCAN) is tested under nspin = 1

namespace ModuleBase
{
void WARNING_QUIT(const std::string &file, const std::string &description) { exit(1); }
void TITLE(const std::string &class_function_name, bool disable) {};
void TITLE(const std::string &class_name, const std::string &function_name, bool disable) {};
} // namespace ModuleBase

class XCTest_SCAN : public XCTest
{
  protected:
    std::vector<double> e_, v1_, v2_, v3_;

    void SetUp()
    {
        XC_Functional::set_xc_type("SCAN");
        std::vector<double> rho = {0.17E+01, 0.17E+01, 0.15E+01, 0.88E-01, 0.18E+04};
        std::vector<double> grho = {0.81E-11, 0.17E+01, 0.36E+02, 0.87E-01, 0.55E+00};
        // Keep tau above |grad rho|^2 / (8 rho) to avoid Libxc's Fermi hole curvature correction.
        std::vector<double> tau = {0.01, 0.2, 3.1, 0.15, 0.01141731056};

        for (int i = 0; i < 5; i++)
        {
            double e, v, v1, v2, v3, vlapl;
            double hybrid_alpha = 0.0;
            double hse_omega = 0.0;
            double lapl_rho = 0.0; // SCAN does not use Laplacian; value has no effect on result
            XC_Functional_Libxc::tau_xc(
                XC_Functional::get_func_id(), rho[i], grho[i], lapl_rho, tau[i], e, v1, v2, v3, vlapl, hybrid_alpha,
                hse_omega);
            e_.push_back(e);
            v1_.push_back(v1);
            v2_.push_back(v2);
            v3_.push_back(v3);
        }
    }
};

TEST_F(XCTest_SCAN, set_xc_type)
{
    EXPECT_EQ(XC_Functional::get_func_type(), 3);
    EXPECT_TRUE(XC_Functional::get_ked_flag());
    std::vector<double> e_ref = {-1.802064323, -1.800884986, -1.520665091, -0.0337499814, -19035.36827};
    std::vector<double> v1_ref = {-1.405828966, -1.404865517, -1.320971852, -0.4589398352, -14.09114168};
    std::vector<double> v2_ref = {-0.00230622737, -0.002344076112, -0.002600353663, -0.1986108454, -3.0633237e-07};
    std::vector<double> v3_ref = {0.01645568273, 0.01676269089, 0.01735764225, 0.07588718758, 0.002214113134};

    for (int i = 0; i < 4; ++i)
    {
        EXPECT_NEAR(e_[i], e_ref[i], 1.0e-8);
        EXPECT_NEAR(v1_[i], v1_ref[i], 1.0e-8);
        EXPECT_NEAR(v2_[i], v2_ref[i], 1.0e-8);
        EXPECT_NEAR(v3_[i], v3_ref[i], 1.0e-8);
    }
}