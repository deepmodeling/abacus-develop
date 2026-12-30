#include "../write_dos.h"
#include <gtest/gtest.h>
#include <fstream>
#include <stdexcept>

TEST(DosOutput, LegacyAndExplicitProjectionDispatch)
{
    using ModuleIO::PdosMethod;
    for (const std::string& basis : {"pw", "lcao"})
    {
        const ModuleIO::DosOutput disabled = ModuleIO::decode_dos_output(0, basis);
        EXPECT_EQ(disabled.format, 0);
        EXPECT_EQ(disabled.method, PdosMethod::None);
        for (int mode = 1; mode <= 2; ++mode)
        {
            const ModuleIO::DosOutput output = ModuleIO::decode_dos_output(mode, basis);
            EXPECT_EQ(output.format, mode);
            const PdosMethod expected = basis == "pw" ? PdosMethod::None : PdosMethod::Mulliken;
            EXPECT_EQ(output.method, expected);
        }
    }
    for (const std::string& basis : {"pw", "lcao"})
    {
        for (int mode = 3; mode <= 8; ++mode)
        {
            const ModuleIO::DosOutput output = ModuleIO::decode_dos_output(mode, basis);
            EXPECT_EQ(output.format, (mode - 1) % 2 + 1);
            const PdosMethod expected = mode <= 4 ? PdosMethod::Direct
                : (mode <= 6 ? PdosMethod::Mulliken : PdosMethod::Lowdin);
            EXPECT_EQ(output.method, expected);
        }
    }
    EXPECT_THROW(ModuleIO::decode_dos_output(-1, "pw"), std::invalid_argument);
    EXPECT_THROW(ModuleIO::decode_dos_output(9, "pw"), std::invalid_argument);
}

TEST(DosOutput, BothFormatsStopWhenTotalDosFails)
{
    const ModuleBase::matrix eigenvalues(1, 1);
    K_Vectors kv;
    kv.set_nks(1);
    kv.set_nkstot(1);
    kv.wk = {1.0};
    kv.isk = {0};
    for (int format : {1, 2})
    {
        const std::string prefix = testing::TempDir() + "failed_dos_" + std::to_string(format) + "_";
        EXPECT_EXIT({
            std::ofstream log;
            ModuleIO::write_dos_spectra(kv, eigenvalues, eigenvalues, 1, 1,
                0.0, 1.0, 0.1, 0.0, format, -1, 0, 6, 1, prefix, 0, log);
        }, testing::ExitedWithCode(1), "");
        EXPECT_FALSE(std::ifstream(prefix + "doss1.txt").is_open());
        EXPECT_FALSE(std::ifstream(prefix + "dos.npy").is_open());
    }
}
