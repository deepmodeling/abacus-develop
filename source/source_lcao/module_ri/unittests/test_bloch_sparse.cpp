#include "../ri_rs/bloch_samples.h"
#include "../ri_rs/kernels.h"
#include "../ri_rs/distributed_matrix.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>
#include <cmath>

namespace
{
class BlochSparse : public testing::Test
{
  protected:
    void SetUp() override
    {
        int rank;
        int ranks;
        BlacsConnector::pinfo(rank, ranks);
        int devices = 0;
        ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
        ASSERT_GT(devices, 0);
        const int device = rank % devices;
        ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    }
};

TEST_F(BlochSparse, RepeatedForwardProducts)
{
    rirs::SparseWorkspace workspace;
    const int inner = 257;
    const int columns = 37;
    for (int parts = 1; parts <= 2; ++parts)
    {
        rirs::OrbitalImage orbital;
        rirs::Matrix row(inner);
        orbital.append(row.data(), inner, parts);
        for (int i = 0; i < inner; ++i)
        {
            const double imag = parts == 2 ? .25 / (i + 1) : 0.;
            row[i] = rirs::Complex(std::cos(i), imag);
        }
        orbital.append(row.data(), inner, parts);
        rirs::DeviceImage image;
        image.load(orbital, inner, parts);
        for (bool right : {false, true})
        {
            const size_t input_size = inner * columns * parts;
            rirs::Row source(input_size);
            const size_t output_size = 2 * columns * parts;
            rirs::Row reference(output_size);
            for (int j = 0; j < columns; ++j)
            {
                rirs::Complex result;
                for (int i = 0; i < inner; ++i)
                {
                    const int offset = right ? j + columns * i : i + inner * j;
                    const double x = std::sin(i + j);
                    source[parts * offset] = x;
                    result += row[i] * x;
                }
                const int out = right ? columns + j : 1 + 2 * j;
                reference[parts * out] = result.real();
                if (parts == 2) reference[parts * out + 1] = result.imag();
            }
            rirs::Buffer input;
            input.load(source);
            rirs::Buffer output;
            rirs::Row first;
            for (int pass = 0; pass < 3; ++pass)
            {
                rirs::zero_buffer(output, reference.size());
                rirs::sparse_multiply(workspace, image.direct, columns, false, right, input.data, output.data);
                rirs::Row actual(reference.size());
                rirs::distributed::download(actual.data(), output.data, actual.size());
                if (!pass) first = actual;
                EXPECT_EQ(first, actual);
                for (size_t i = 0; i < actual.size(); ++i)
                    EXPECT_NEAR(reference[i], actual[i], 1.e-12);
            }
        }
    }
}

// The only owned diagonal is in the second launch. A complex density
// with a self-inverse q still has a real Gram matrix.
TEST_F(BlochSparse, TwistedDensityAcrossColumnBoundary)
{
    const int columns = 65536;
    const int boundary = columns - 1;
    const size_t components = size_t(2) * columns;
    rirs::Row overlaps(components);
    overlaps[0] = -2.;
    overlaps[2 * boundary] = 3.;
    overlaps[2 * boundary + 1] = 4.;
    rirs::Row diagonal(columns);
    diagonal[boundary] = -1.;
    rirs::Buffer ids;
    rirs::Buffer a;
    rirs::Buffer gram;
    rirs::Buffer scale;
    rirs::Buffer correction;
    ids.load({double(boundary)});
    a.load(overlaps);
    correction.load(diagonal);
    rirs::zero_buffer(gram, columns);
    rirs::zero_buffer(scale, columns);
    rirs::project_overlap(1, columns, 0, ids.data, a.data, gram.data, nullptr, scale.data,
                          1., 0., true, false, false);
    rirs::Row projected(columns);
    rirs::Row normalization(columns);
    rirs::distributed::download(projected.data(), gram.data, columns);
    rirs::distributed::download(normalization.data(), scale.data, columns);
    EXPECT_DOUBLE_EQ(projected.front(), 4.);
    EXPECT_DOUBLE_EQ(projected.back(), 25.);
    EXPECT_DOUBLE_EQ(normalization.front(), 0.);
    EXPECT_DOUBLE_EQ(normalization.back(), .2);

    rirs::project_overlap(1, columns, 0, ids.data, a.data, gram.data, correction.data, nullptr,
                          .5, 0., true, false, true);
    rirs::distributed::download(overlaps.data(), a.data, components);
    EXPECT_DOUBLE_EQ(overlaps[0], -4.);
    EXPECT_DOUBLE_EQ(overlaps[2 * boundary], 34.5);
    EXPECT_DOUBLE_EQ(overlaps[2 * boundary + 1], 46.);
}
} // namespace
