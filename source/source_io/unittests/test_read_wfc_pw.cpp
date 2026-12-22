#include "source_io/module_wf/read_wfc_pw.h"

#include "source_io/module_parameter/parameter.h"
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#ifdef __MPI
#include "source_base/parallel_global.h"
#include "source_basis/module_pw/test/test_tool.h"
#include "mpi.h"
#endif

/// @brief Friend helper to mutate PARAM private members in unit tests.
/// @details Parameter grants friend access to TestParameters so the test can
/// modify input/sys fields without `#define private public`. The class must
/// stay at global scope to match the friend declaration in parameter.h;
/// an anonymous-namespace class would not be the friend.
class TestParameters
{
  public:
    static Input_para& input() { return PARAM.input; }
    static System_para& sys() { return PARAM.sys; }
};

/**
 * - Tested Functions:
 *  - read_wfc_pw()
 */

class ReadWfcPwTest : public ::testing::Test
{
  protected:
    ModulePW::PW_Basis_K* wfcpw = nullptr;
    ModuleBase::Vector3<double>* kvec_d = nullptr;
    int nkstot = 8;

    virtual void SetUp()
    {
        wfcpw = new ModulePW::PW_Basis_K;
        kvec_d = new ModuleBase::Vector3<double>[nkstot];
    }
    virtual void TearDown()
    {
        if (wfcpw != nullptr) {
            delete wfcpw;
}
        if (kvec_d != nullptr) {
            delete[] kvec_d;
}
    }
};

// Test the read_wfc_pw function
TEST_F(ReadWfcPwTest, ReadWfcPw)
{
    std::string filename = "./support/wfs1k1_pw.dat";

#ifdef __MPI
    wfcpw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
    wfcpw->initgrids(5.3233, ModuleBase::Matrix3(-0.5, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 12, 12, 12);
    wfcpw->initparameters(false, 20, 8, kvec_d);
    wfcpw->setuptransform();
    wfcpw->collect_local_pw();

    TestParameters::input().nbands = 8;
    const int nbasis = wfcpw->npwk[0];
    ModuleBase::ComplexMatrix wfcatom(TestParameters::input().nbands, nbasis);

    const int ik = 0;
    const int ik_tot = 0;
	ModuleIO::read_wfc_pw(filename, wfcpw,
			GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
			PARAM.inp.nbands, PARAM.globalv.npol,
			ik, ik_tot, nkstot, wfcatom);

    if (GlobalV::NPROC_IN_POOL == 1)
    {
        EXPECT_DOUBLE_EQ(wfcatom(0, 0).real(), -0.017953720885562179);
        EXPECT_DOUBLE_EQ(wfcatom(0, 0).imag(), 0.035959236666204548);
        EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).real(), -0.021041484787624309);
        EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).imag(), 0.042143574695220835);
        EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).real(), -0.011075023130363163);
        EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).imag(), 0.017342817352703006);
    }
    else if (GlobalV::NPROC_IN_POOL == 4)
    {
        if (GlobalV::RANK_IN_POOL == 0)
        {
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).real(), -0.017953720885562179);
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).imag(), 0.035959236666204548);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).real(), -0.017953752694151309);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).imag(), 0.035959228710096977);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).real(), -0.0048013966993749333);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).imag(), 0.0078215051021547233);
        }
        else if (GlobalV::RANK_IN_POOL == 1)
        {
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).real(), -0.021041448003985018);
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).imag(), 0.042143596904464821);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).real(), -0.035800589849852141);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).imag(), 0.071704271988304383);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).real(), -0.02862895801312244);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).imag(), 0.045177780166697649);
        }
        else if (GlobalV::RANK_IN_POOL == 2)
        {
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).real(), -0.017953735956410841);
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).imag(), 0.035959222009696035);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).real(), -0.021041484787624309);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).imag(), 0.042143574695220835);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).real(), -0.011075023130363163);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).imag(), 0.017342817352703006);
        }
        else if (GlobalV::RANK_IN_POOL == 3)
        {
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).real(), -0.035800521528771376);
            EXPECT_DOUBLE_EQ(wfcatom(0, 0).imag(), 0.071704302066073339);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).real(), -0.021041469403635053);
            EXPECT_DOUBLE_EQ(wfcatom(0, wfcpw->npwk[0] - 1).imag(), 0.042143565733052349);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).real(), 0.0074487215605374699);
            EXPECT_DOUBLE_EQ(wfcatom(7, wfcpw->npwk[0] - 1).imag(), -0.011782139466604617);
        }
    }
}

// Test the read_wfc_pw function when the file is not found or wrong type
TEST_F(ReadWfcPwTest, NotFoundFile)
{

#ifdef __MPI
    wfcpw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
    wfcpw->initgrids(5.3233, ModuleBase::Matrix3(-0.5, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 12, 12, 12);
    wfcpw->initparameters(false, 20, 8, kvec_d);
    wfcpw->setuptransform();
    wfcpw->collect_local_pw();

    ModuleBase::ComplexMatrix wfcatom(TestParameters::input().nbands, wfcpw->npwk[0]);

    if(GlobalV::RANK_IN_POOL == 0)
	{
		const int ik=0;
		const int ik_tot=0;

		// dat file
		std::string filename = "notfound.dat";
		testing::internal::CaptureStdout();
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw, 
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");
		std::string output = testing::internal::GetCapturedStdout();
		EXPECT_THAT(output,testing::HasSubstr("Can't open file notfound.dat"));

		// txt file
		filename = "notfound.txt";
		testing::internal::CaptureStdout();
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw, 
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");
		output = testing::internal::GetCapturedStdout();
		EXPECT_THAT(output,testing::HasSubstr("Can't open file notfound.txt"));

		// other file
		filename = "notfound";
		testing::internal::CaptureStdout();
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw, 
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");
		output = testing::internal::GetCapturedStdout();
		EXPECT_THAT(output,testing::HasSubstr("Unknown file type"));
	}
}

// Test the read_wfc_pw function when nbands is inconsistent
TEST_F(ReadWfcPwTest, InconsistentBands)
{
    if (GlobalV::NPROC_IN_POOL == 1)
    {
        std::string filename = "./support/wfs1k1_pw.dat";

#ifdef __MPI
        wfcpw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
        wfcpw->initgrids(5.3233, ModuleBase::Matrix3(-0.5, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 12, 12, 12);
        wfcpw->initparameters(false, 20, 8, kvec_d);
        wfcpw->setuptransform();
        wfcpw->collect_local_pw();

        TestParameters::input().nbands = 4;
        const int nbasis = wfcpw->npwk[0];
        ModuleBase::ComplexMatrix wfcatom(TestParameters::input().nbands, nbasis);
        testing::internal::CaptureStdout();

		const int ik = 0;
		const int ik_tot = 0;
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw, 
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");

        std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr("nbands_in = 8"));
        EXPECT_THAT(output, testing::HasSubstr("nbands = 4"));
        EXPECT_THAT(
            output,
            testing::HasSubstr(
                "ikstot_in != ikstot || nkstot_in != nkstot || npwtot_in != npwtot || nbands_in != nbands"));
    }
}

// Test the read_wfc_pw function when kevc is inconsistent
TEST_F(ReadWfcPwTest, InconsistentKvec)
{
    if (GlobalV::NPROC_IN_POOL == 1)
    {
        std::string filename = "./support/wfs1k1_pw.dat";

        kvec_d[0] = ModuleBase::Vector3<double>(0.0, 0.0, 1.0);

#ifdef __MPI
        wfcpw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
        wfcpw->initgrids(5.3233, ModuleBase::Matrix3(-0.5, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 12, 12, 12);
        wfcpw->initparameters(false, 20, 8, kvec_d);
        wfcpw->setuptransform();
        wfcpw->collect_local_pw();

        TestParameters::input().nbands = 8;
        const int nbasis = wfcpw->npwk[0];
        ModuleBase::ComplexMatrix wfcatom(TestParameters::input().nbands, nbasis);
        testing::internal::CaptureStdout();

        const int ik=0;
        const int ik_tot=0;
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw,
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");

        std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr("kvec_in[0] = 0 0 0"));
        EXPECT_THAT(output, testing::HasSubstr("kvec[0] = -1 1 -1"));
        EXPECT_THAT(output, testing::HasSubstr("k vector in file is not the same as the one in memory"));
    }
}

// Test the read_wfc_pw function when lat0 is inconsistent
TEST_F(ReadWfcPwTest, InconsistentLat0)
{
    if (GlobalV::NPROC_IN_POOL == 1)
    {
        std::string filename = "./support/wfs1k1_pw.dat";

        kvec_d[0] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);

#ifdef __MPI
        wfcpw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
        wfcpw->initgrids(5, ModuleBase::Matrix3(-0.5, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 12, 12, 12);
        wfcpw->initparameters(false, 20, 8, kvec_d);
        wfcpw->setuptransform();
        wfcpw->collect_local_pw();

        TestParameters::input().nbands = 8;
        const int nbasis = wfcpw->npwk[0];
        ModuleBase::ComplexMatrix wfcatom(TestParameters::input().nbands, nbasis);
        testing::internal::CaptureStdout();
       
        const int ik=0;
        const int ik_tot=0;
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw, 
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");

        std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr("lat0_in = 5.3233"));
        EXPECT_THAT(output, testing::HasSubstr("lat0 = 5"));
        EXPECT_THAT(output, testing::HasSubstr("lat0_in != pw_wfc->lat0 || tpiba_in != pw_wfc->tpiba"));
    }
}

// Test the read_wfc_pw function when G is inconsistent
TEST_F(ReadWfcPwTest, InconsistentG)
{
    if (GlobalV::NPROC_IN_POOL == 1)
    {
        std::string filename = "./support/wfs1k1_pw.dat";
        kvec_d[0] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);

#ifdef __MPI
        wfcpw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
        wfcpw->initgrids(5.3233, ModuleBase::Matrix3(-0.49, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 12, 12, 12);
        wfcpw->initparameters(false, 20, 8, kvec_d);
        wfcpw->setuptransform();
        wfcpw->collect_local_pw();

        TestParameters::input().nbands = 8;
        const int nbasis = wfcpw->npwk[0];
        ModuleBase::ComplexMatrix wfcatom(TestParameters::input().nbands, nbasis);
        testing::internal::CaptureStdout();

        const int ik=0;
        const int ik_tot=0;
		EXPECT_EXIT(
				ModuleIO::read_wfc_pw(filename, wfcpw, 
					GlobalV::RANK_IN_POOL, GlobalV::NPROC_IN_POOL,
					PARAM.inp.nbands, PARAM.globalv.npol,
					ik, ik_tot, nkstot, wfcatom),
				::testing::ExitedWithCode(1), "");

        std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr("G_in[0] = -1 -1 1\nG_in[1] = 1 1 1\nG_in[2] = -1 1 -1\n"));
        EXPECT_THAT(
            output,
            testing::HasSubstr(
                "G[0] = -1.0101 -1.0101 1.0101\nG[1] = 1.0101 1.0101 0.989899\nG[2] = -1.0101 0.989899 -0.989899\n"));
        EXPECT_THAT(output, testing::HasSubstr("G_in != G"));
    }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    setupmpi(argc, argv, GlobalV::NPROC, GlobalV::MY_RANK);
    divide_pools(GlobalV::NPROC,
                 GlobalV::MY_RANK,
                 GlobalV::NPROC_IN_POOL,
                 GlobalV::KPAR,
                 GlobalV::MY_POOL,
                 GlobalV::RANK_IN_POOL);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();

#ifdef __MPI
    finishmpi();
#endif
    return result;
}
