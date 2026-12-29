#include "../write_dos.h"
#include <gtest/gtest.h>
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
