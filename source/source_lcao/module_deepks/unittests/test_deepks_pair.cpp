#include "npy.hpp"
#include "source_lcao/module_deepks/deepks_pair.h"
#include "source_lcao/module_deepks/lcao_deepks_io.h"
#include <complex>
#include <cstdio>
#include <fstream>
#include <gtest/gtest.h>
#include <iostream>
#include <sstream>
#include <vector>

namespace
{
class GradientLabels : public testing::Test
{
  protected:
    std::string prefix;
    std::string property;
    std::string directory;
    std::ostringstream log;
    void SetUp() override
    {
        directory = testing::TempDir();
        property = testing::UnitTest::GetInstance()->current_test_info()->name();
        prefix = LCAO_deepks_io::get_filename(property, directory, 1, -1, false, -1);
    }
    void TearDown() override
    {
        for (const char *suffix : {"_delta.npy", "_metric.npy", "_projection.npy"})
        {
            std::remove((prefix + suffix).c_str());
        }
    }
    torch::Tensor load(const std::string &suffix)
    {
        std::vector<unsigned long> shape;
        std::vector<double> values;
        npy::LoadArrayFromNumpy(prefix + suffix, shape, values);
        std::vector<int64_t> dimensions(shape.begin(), shape.end());
        return torch::from_blob(values.data(), dimensions, torch::kFloat64).clone();
    }
};

TEST(DeepksPairDeathTest, RejectsInvalidFixedDensity)
{
    Parallel_Blkcyclic pv;
    pv.set_serial(2, 2);
    K_Vectors kv;
    kv.set_nks(1);
    kv.kvec_d.emplace_back(0.0, 0.0, 0.0);
    const int offsets[] = {0, 2};
    double identity[] = {1.0, 0.0, 0.0, 1.0};
    hamilt::HContainer<double> overlap(1);
    const hamilt::AtomPair<double> onsite(0, 0, offsets, offsets, 1);
    overlap.insert_pair(onsite);
    overlap.allocate(identity, false);

    struct InvalidDensity
    {
        double weight;
        std::vector<std::complex<double>> matrix;
        const char *diagnostic;
    };
    const std::complex<double> imaginary(0.0, 0.25);
    const InvalidDensity cases[] = {
        {1.0, {1.0, 0.0, 0.0}, "Invalid local"},
        {0.0, {1.0, 0.0, 0.0, 1.0}, "positive k-point weights"},
        {1.0, {1.0, 0.5, 0.0, 1.0}, "finite and Hermitian"},
        {1.0, {2.1, 0.0, 0.0, -0.1}, "occupations"},
        {1.0, {1.0, imaginary, -imaginary, 1.0}, "time-reversal"},
        {1.0, {1.0, 0.0, 0.0, 0.5}, "does not match nelec"},
    };
    for (const InvalidDensity &input : cases)
    {
        kv.wk = {input.weight};
        const std::vector<std::vector<std::complex<double>>> dmk = {input.matrix};
        EXPECT_EXIT(
            {
                std::streambuf *diagnostics = std::cerr.rdbuf();
                std::cout.rdbuf(diagnostics);
                DeePKS_domain::validate_pair_density(dmk, overlap, pv, kv, 2.0);
            },
            testing::ExitedWithCode(1), input.diagnostic);
    }
}

TEST(DeepksPair, FilenameIdentifiesEachElectronicState)
{
    using LCAO_deepks_io::get_filename;
    EXPECT_EQ(get_filename("hr_metric", "/output/", 1, 1, false, -1), "/output/deepks_hr_metric_e1");
    EXPECT_EQ(get_filename("dm_eig", "/output/", 1, 5, false, 0), "/output/deepks_dm_eig_e5_exx0");
    EXPECT_EQ(get_filename("dm_eig", "/output/", 1, 5, false, 2), "/output/deepks_dm_eig_e5_exx2");
    EXPECT_EQ(get_filename("dm_eig", "/output/", 1, 5, false, -1), "/output/deepks_dm_eig_e5");
    EXPECT_EQ(get_filename("hr_metric", "/output/", 1, -1, false, -1), "/output/deepks_hr_metric");
    EXPECT_EQ(get_filename("hr_metric", "/output/", 1, -1, true, -1), "/output/deepks_hr_metric_efinal");
    EXPECT_EQ(get_filename("etot", "/output/", 2, -1, false, -1), "/output/deepks_energy");
}

TEST(DeepksPair, IndependentElectronicAndExxSampling)
{
    using LCAO_deepks_io::is_sample_due;
    EXPECT_FALSE(is_sample_due(1, 0, true, 0, 0));
    EXPECT_FALSE(is_sample_due(3, -1, true, 0, 1));
    EXPECT_TRUE(is_sample_due(1, -1, false, 5, 0));
    EXPECT_TRUE(is_sample_due(5, -1, false, 5, 0));
    EXPECT_TRUE(is_sample_due(1, 2, false, 5, 0));
    EXPECT_TRUE(is_sample_due(5, 2, false, 5, 0));
    EXPECT_FALSE(is_sample_due(3, 2, true, 5, 0));
    EXPECT_FALSE(is_sample_due(1, 0, false, 0, 1));
    EXPECT_TRUE(is_sample_due(3, 0, true, 0, 1));
    EXPECT_TRUE(is_sample_due(3, 2, true, 0, 1));
    EXPECT_FALSE(is_sample_due(3, 0, true, 0, 2));
    EXPECT_TRUE(is_sample_due(3, 1, true, 0, 2));
    EXPECT_FALSE(is_sample_due(3, 2, true, 0, 2));
    EXPECT_TRUE(is_sample_due(5, 1, true, 5, 2));
    EXPECT_TRUE(is_sample_due(5, 1, false, 5, 2));
    EXPECT_TRUE(is_sample_due(3, 1, true, 5, 2));
    EXPECT_FALSE(is_sample_due(3, 1, false, 5, 2));
}

TEST_F(GradientLabels, WritesMetricAndProjectionWithoutUnitRescaling)
{
    // Includes a zero column and signed values: do not assume full rank.
    const torch::Tensor a = torch::tensor({{1., -2., 0.}, {3., 4., 0.}}, torch::kFloat64);
    const torch::Tensor x = torch::tensor({0.25, -0.5}, torch::kFloat64);
    const torch::Tensor expected_metric =
        torch::tensor({{10., 10., 0.}, {10., 20., 0.}, {0., 0., 0.}}, torch::kFloat64);
    const torch::Tensor expected_projection = torch::tensor({-1.25, -2.5, 0.}, torch::kFloat64);
    DeePKS_domain::write_pair_property(property, directory, expected_metric, expected_projection, true, 0, log);
    EXPECT_FALSE(std::ifstream(prefix + "_delta.npy").good());
    const torch::Tensor metric = load("_metric.npy");
    const torch::Tensor projection = load("_projection.npy");
    EXPECT_TRUE(torch::equal(metric, expected_metric));
    EXPECT_TRUE(torch::equal(projection, expected_projection));
    torch::Tensor g =
        torch::tensor({0.2, -0.3, 1.7}, torch::TensorOptions().dtype(torch::kFloat64).requires_grad(true));
    const torch::Tensor direct = (a.mv(g) - x).square().sum();
    const torch::Tensor quadratic = g.dot(metric.mv(g)) - 2 * g.dot(projection);
    EXPECT_NEAR((direct - quadratic).item<double>(), x.dot(x).item<double>(), 1e-14);
    const torch::Tensor dg = torch::autograd::grad({direct}, {g})[0];
    const torch::Tensor qg = torch::autograd::grad({quadratic}, {g})[0];
    EXPECT_TRUE(torch::allclose(dg, qg, 1e-12, 1e-14));
}

TEST_F(GradientLabels, DirectOutputPreservesHartreeValuesAndShape)
{
    const torch::Tensor x = torch::tensor({{0.25, -0.5}, {0.75, 1.}}, torch::kFloat64);
    DeePKS_domain::write_pair_property(property, directory, {}, x, false, 0, log);
    EXPECT_TRUE(torch::equal(load("_delta.npy"), x));
    EXPECT_NE(log.str().find(prefix + "_delta.npy"), std::string::npos);
    EXPECT_FALSE(std::ifstream(prefix + "_metric.npy").good());
    EXPECT_FALSE(std::ifstream(prefix + "_projection.npy").good());
}

TEST_F(GradientLabels, NonRootDoesNotWrite)
{
    DeePKS_domain::write_pair_property(property, directory, {}, {}, true, 1, log);
    DeePKS_domain::write_pair_property(property, directory, {}, {}, false, 1, log);
    EXPECT_TRUE(log.str().empty());
    EXPECT_FALSE(std::ifstream(prefix + "_delta.npy").good());
    EXPECT_FALSE(std::ifstream(prefix + "_metric.npy").good());
    EXPECT_FALSE(std::ifstream(prefix + "_projection.npy").good());
}

} // namespace
