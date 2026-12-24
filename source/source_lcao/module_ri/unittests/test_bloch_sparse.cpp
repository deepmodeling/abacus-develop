#include "source_lcao/module_ri/streaming/bloch_samples.h"
#include <gtest/gtest.h>

TEST(BlochSparse, RepeatedForwardProducts)
{
    int rank;
    int ranks;
    BlacsConnector::pinfo(rank, ranks);
    int devices = 0;
    ASSERT_EQ(cudaGetDeviceCount(&devices), cudaSuccess);
    ASSERT_GT(devices, 0);
    const int device = rank % devices;
    ASSERT_EQ(cudaSetDevice(device), cudaSuccess);
    rirs::QuadratureLibrary library;
    library.open(std::getenv("RIRS_LIB"));
    const rirs::SparseMultiply multiply =
        reinterpret_cast<rirs::SparseMultiply>(dlsym(library.lib.get(), "sparse_multiply"));
    ASSERT_NE(multiply, nullptr);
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
            rirs::Row source(inner * columns * parts);
            rirs::Row reference(2 * columns * parts);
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
                multiply(workspace, image.direct, columns, false, right, input.data, output.data);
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
