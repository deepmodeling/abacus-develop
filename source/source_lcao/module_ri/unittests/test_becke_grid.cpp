#include "source_lcao/module_ri/streaming/becke_sampling.h"
#include "source_lcao/module_ri/streaming/quadrature_library.h"
#include <gtest/gtest.h>

TEST(BeckeGrid, EqualRadiiForceAndVirial)
{
    using namespace rirs;
    QuadratureLibrary library;
    const char* path = std::getenv("RIRS_LIB");
    library.open(path);
    BeckeBatch batch = reinterpret_cast<BeckeBatch>(dlsym(library.lib.get(), "becke_batch"));
    ASSERT_NE(nullptr, batch);

    const Points centers = {{0., 0., 0.}, {1.6, .3, 0.}, {-.1, 1.2, .6}, {.2, .2, -2.5}, {2.98, 0., .1}};
    const std::vector<int> owners = {0, 1, 2, 0, 1};
    const Row radii;
    const double radius = 3.;
    const PartitionSites sites(centers, owners, radii, radius, Partition::becke2, 0.);
    const Row points = {.6, .3, -.4, .8, -.1, .6, .9, -.65, .2, .1, -1.2, .2,
                        0., 0., 0., .5, 3., 0., 0., .3, 2.9999, 0., 0., .9};
    const Row adjoint = {-.2, .7, 1., .33, -.25, -.3};
    const int count = adjoint.size();
    Buffer images;
    Buffer q;
    Buffer bars;
    Buffer result;
    Row packed(2);
    append_becke_images(packed, 0, sites);
    images.load(packed);
    q.load(points);
    bars.load(adjoint);
    Row values(count);
    result.reserve(18);
    batch(radius, count, 0, images.data, q.data, nullptr, result.data);
    const size_t bytes = values.size() * sizeof(double);
    ASSERT_EQ(cudaSuccess, cudaMemcpy(values.data(), result.data, bytes, cudaMemcpyDeviceToHost));
    PartitionPoint point;
    Row expected(18);
    for (int i = 0; i < count; ++i)
    {
        const double* p = points.data() + 4 * i;
        const Point xyz(p[0], p[1], p[2]);
        const double weighted = p[3] * adjoint[i];
        const double own = point.weight<3>(sites, xyz, 3, weighted, &expected);
        EXPECT_LT(std::abs(own - values[i]), 1.e-12) << i;
    }
    for (const int stress : {0, 9})
    {
        Row actual(9 + stress);
        result.load(actual);
        batch(radius, count, stress, images.data, q.data, bars.data, result.data);
        const size_t length = actual.size() * sizeof(double);
        ASSERT_EQ(cudaSuccess, cudaMemcpy(actual.data(), result.data, length, cudaMemcpyDeviceToHost));
        double maximum = 0.;
        for (size_t i = 0; i < actual.size(); ++i)
        {
            const double difference = std::abs(actual[i] - expected[i]);
            EXPECT_LT(difference, 1.e-12) << i;
            maximum = std::max(maximum, difference);
        }
        std::printf("Becke components %zu, max absolute error %.16g\n", actual.size(), maximum);
    }
}
