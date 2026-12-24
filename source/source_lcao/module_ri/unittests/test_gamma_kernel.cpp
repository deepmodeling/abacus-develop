#include "source_lcao/module_ri/streaming/gamma_kernel.h"
#include <gtest/gtest.h>

TEST(GammaKernel, OptInRangeSplit)
{
    EXPECT_DOUBLE_EQ(0.,rirs::split_parameter(nullptr,.11));
    for (const char* value : {"", "nan", "inf", "0", "-1", ".1", ".11", ".45x"})
        EXPECT_THROW(rirs::split_parameter(value,.11),std::invalid_argument);
    EXPECT_DOUBLE_EQ(.45,rirs::split_parameter(".45",0.));
    const CoulombParam terms=rirs::short_range_terms(.35123456789123);
    EXPECT_DOUBLE_EQ(.35123456789123,rirs::gamma_omega(terms));
}

TEST(GammaKernel, OnlyAcceptsOneFiniteUntruncatedErfcTerm)
{
    using Type = Conv_Coulomb_Pot_K::Coulomb_Type;
    using Settings = decltype(Exx_Info_RI::coulomb_param);
    Settings settings = {{Type::Erfc, {{{"omega", "0.20"}, {"singularity_correction", "limits"}}}}};
    EXPECT_DOUBLE_EQ(rirs::gamma_omega(settings), .20);
    std::map<std::string, std::string>& term = settings.at(Type::Erfc).front();
    for (const std::string value : {"0", "-0.1", "nan", "inf", "0.11bad"})
    {
        term["omega"] = value;
        EXPECT_THROW(rirs::gamma_omega(settings), std::invalid_argument);
    }
    term["omega"] = "0.11";
    for (const std::string correction : {"spencer", "revised_spencer"})
    {
        term["singularity_correction"] = correction;
        EXPECT_THROW(rirs::gamma_omega(settings), std::invalid_argument);
    }
    term["singularity_correction"] = "limits";
    term["Rcut"] = "5";
    EXPECT_THROW(rirs::gamma_omega(settings), std::invalid_argument);
    term.erase("Rcut");
    EXPECT_DOUBLE_EQ(rirs::gamma_omega(settings), .11);
    settings[Type::Fock] = {term};
    EXPECT_THROW(rirs::gamma_omega(settings), std::invalid_argument);
    settings.erase(Type::Fock);
    settings.at(Type::Erfc).push_back(term);
    EXPECT_THROW(rirs::gamma_omega(settings), std::invalid_argument);
}
