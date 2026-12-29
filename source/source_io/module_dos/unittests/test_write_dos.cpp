#include "../write_dos.h"
#include <gtest/gtest.h>
#include <stdexcept>

TEST(DosOutput, LegacyAndDirectDispatch)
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
    for (int mode = 3; mode <= 4; ++mode)
    {
        const ModuleIO::DosOutput output = ModuleIO::decode_dos_output(mode, "pw");
        EXPECT_EQ(output.format, mode - 2);
        EXPECT_EQ(output.method, PdosMethod::Direct);
        EXPECT_THROW(ModuleIO::decode_dos_output(mode, "lcao"), std::invalid_argument);
    }
    EXPECT_THROW(ModuleIO::decode_dos_output(-1, "pw"), std::invalid_argument);
    EXPECT_THROW(ModuleIO::decode_dos_output(5, "pw"), std::invalid_argument);
}
