#include "source_lcao/module_ri/ri_rs/config.h"
#include <gtest/gtest.h>

TEST(GammaKernel, OptInRangeSplit)
{
    EXPECT_DOUBLE_EQ(0., rirs::RirsConfig("alpha=4").gamma);
    for (const char* value : {"", "nan", "inf", "0", "-1", ".1", ".11", ".45x"})
        EXPECT_THROW(rirs::RirsConfig(std::string("alpha=4,gamma=") + value).validate(true, .11), std::invalid_argument);
    EXPECT_DOUBLE_EQ(.45, rirs::RirsConfig("alpha=4,gamma=.45").gamma);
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

TEST(RirsConfig, OptionsAreIndependentAndFullyConsumed)
{
    EXPECT_THROW(rirs::RirsConfig("alpha=3,fourier_direct=0"), std::invalid_argument);
    EXPECT_THROW(rirs::RirsConfig("alpha=3,fourier_direct=1"), std::invalid_argument);
    const rirs::RirsConfig real("alpha=3,compact=0,linear=0,q_reuse=0,ks_release=0");
    EXPECT_FALSE(real.compact || real.linear.enabled || real.q_reuse || real.ks_release);
    const rirs::RirsConfig split("alpha=4,grid=64x974:becke2:equal:tail,gamma=.45,split_gmax=6");
    EXPECT_EQ(4, split.alpha);
    EXPECT_FALSE(split.atomic_grid);
    EXPECT_FALSE(rirs::RirsConfig("alpha=6,grid_mode=stock").atomic_grid);
    EXPECT_TRUE(rirs::RirsConfig("alpha=6,grid_mode=atomic").atomic_grid);
    EXPECT_THROW(rirs::RirsConfig("alpha=6,grid_mode=pair"), std::invalid_argument);
    EXPECT_EQ(64, split.grid.nr);
    EXPECT_EQ(48, real.grid.nr);
    EXPECT_NO_THROW(split.validate(true, 0.));
    EXPECT_THROW(split.validate(false, .5), std::invalid_argument);
    const rirs::RirsConfig local("alpha=4,linear=atom:it=100:ftol=1e-7");
    EXPECT_FALSE(local.linear.mix_operator);
    EXPECT_TRUE(rirs::RirsConfig("alpha=4,linear=cell:mix=1").linear.mix_operator);
    EXPECT_THROW(rirs::RirsConfig("alpha=4,linear=atom:mix=2"), std::invalid_argument);
    EXPECT_NO_THROW(local.validate(true, .11));
    EXPECT_THROW(local.validate(false, .11), std::invalid_argument);
    EXPECT_THROW(local.validate(true, 0.), std::invalid_argument);
}

TEST(RirsConfig, ScreenedRhsAlwaysCoversThePhysicalMetric)
{
    const rirs::RirsConfig bare("alpha=6");
    for (const bool gamma_point : {true, false})
    {
        const rirs::RirsConfig split = bare.resolved(gamma_point, .11, 104);
        EXPECT_DOUBLE_EQ(.45, split.gamma);
        EXPECT_DOUBLE_EQ(4.4, split.grid.tail);
        const rirs::RirsConfig short_kernel = bare.resolved(gamma_point, .5, 104);
        EXPECT_DOUBLE_EQ(0., short_kernel.gamma);
        EXPECT_DOUBLE_EQ(4.4, short_kernel.grid.tail);
        const rirs::RirsConfig direct("alpha=6,grid=40x590:tail=3.8");
        EXPECT_DOUBLE_EQ(0., direct.resolved(gamma_point, .11, 104).gamma);
        EXPECT_DOUBLE_EQ(3.8, direct.resolved(gamma_point, .11, 104).grid.tail);
        EXPECT_THROW(bare.resolved(gamma_point, 0., 104), std::invalid_argument);
        const rirs::RirsConfig fock("alpha=6,gamma=.35");
        EXPECT_DOUBLE_EQ(4.4, fock.resolved(gamma_point, 0., 104).grid.tail);
    }
}

TEST(RirsConfig, LocalDomainsRequireLargeScreenedRealGammaUnlessExplicit)
{
    const rirs::RirsConfig bare("alpha=6");
    const rirs::RirsConfig large = bare.resolved(true, .11, 2511);
    EXPECT_TRUE(large.linear.enabled);
    EXPECT_FALSE(large.linear.cluster);
    EXPECT_DOUBLE_EQ(0., large.gamma);
    EXPECT_DOUBLE_EQ(large.linear.tail, large.grid.tail);
    EXPECT_FALSE(bare.resolved(false, .11, 2511).linear.enabled);
    EXPECT_FALSE(bare.resolved(true, .11, 104).linear.enabled);
    const rirs::RirsConfig dense("alpha=6,linear=0");
    EXPECT_FALSE(dense.resolved(true, .11, 2511).linear.enabled);
    const rirs::RirsConfig split("alpha=6,gamma=.4");
    EXPECT_FALSE(split.resolved(true, 0., 2511).linear.enabled);
}

TEST(RirsConfig, RejectsInvalidSettings)
{
    for (const std::string& spec : {"", "alpha=3x", "alpha=0", "alpha=4,", "alpha=4,alpha=4",
                                    "alpha=2,compact=true", "alpha=2,g_tol=1e-5a", "alpha=1,unknown=1",
                                    "alpha=2,q_group_size=4a", "alpha=2,linear=atom:tail=.4",
                                    "alpha=2,linear=atom:cluster", "alpha=2,linear=atom:rq=1:rq=2",
                                    "alpha=2,linear=atom:it=2x", "alpha=2,linear=atom:tol=nan",
                                    "alpha=2,linear=1,gamma=.4", "alpha=3,split_gmax=4"})
        EXPECT_THROW((void)rirs::RirsConfig(spec), std::invalid_argument) << spec;
}
