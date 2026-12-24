#include "source_lcao/module_ri/streaming/contract.h"
#include <gtest/gtest.h>
#include <sstream>

TEST(Contract, OptionalIoAccounting)
{
    std::istringstream good("read_bytes: 10\nwrite_bytes: 4294967300\n");
    EXPECT_EQ(4294967300LL,rirs::write_bytes(good));
    std::istringstream missing;
    missing.setstate(std::ios::failbit);
    EXPECT_EQ(0,rirs::write_bytes(missing));
    std::istringstream broken("write_bytes: unavailable");
    EXPECT_EQ(0,rirs::write_bytes(broken));
}
