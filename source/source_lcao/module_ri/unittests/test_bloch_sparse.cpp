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

// One sample and one AO on a three-cell mesh. A zero D block leaves a
// hole in XD, and the second q must still see the original overlap.
TEST_F(BlochSparse, CachedAndStreamedOverlapAdjoints)
{
    struct Cell
    {
        struct Atom
        {
            int nw = 1;
        };
        Atom atoms[1];
        int iat2it[1] = {};
        int nat = 1;
        double lat0 = 1.;
        ModuleBase::Matrix3 latvec{1., 0., 0., 0., 1., 0., 0., 0., 1.};
        int get_index_abfs_size(int) const { return 1; }
    } cell;
    const rirs::Geometry geometry(cell, cell);
    const rirs::Point origin;
    const rirs::Mesh mesh({3, 1, 1}, origin);
    rirs::BlochSamples samples(mesh, geometry, 1);
    samples.rows = 1;
    samples.n = 1;
    samples.m = 1;
    samples.stride = 1;
    samples.ids.load({0.});
    samples.all = std::vector<rirs::DeviceImage>(mesh.count);
    samples.slab = std::vector<rirs::DeviceImage>(mesh.count);
    for (int r = 0; r < mesh.count; ++r)
    {
        const rirs::Complex orbital = r == 0 ? 1.25 : 0.;
        rirs::OrbitalImage image;
        image.append(&orbital, 1, 1);
        samples.all[r].load(image, 1, 1);
        samples.slab[r].load(image, 1, 1);
    }
    rirs::SpinDensity density;
    density.words = 1;
    density.blocks = {{.75}, {0.}, {-.2}};
    const Parallel::ParaWorld group = Parallel::ParaWorld::make_mpi("test", MPI_COMM_SELF);
    const std::vector<int> occupied = {1, 0, 1};
    rirs::Row reference;
    constexpr size_t ample = size_t(8) << 30;
    for (const size_t budget : {size_t(0), ample})
    {
        samples.contract_density(density, 0, 1, MPI_COMM_SELF);
        EXPECT_EQ(samples.support, occupied);
        rirs::BlochSamples::GramSlab cache;
        samples.cache_overlaps(cache, budget);
        ASSERT_EQ(cache.stride != 0, budget == ample);
        rirs::Row observables;
        for (int q = 0; q < 2; ++q)
        {
            rirs::Matrix gram;
            rirs::Row scale;
            samples.overlap(q, true, gram, scale, nullptr, group, cache);
            observables.insert(observables.end(), {gram[0].real(), gram[0].imag(), scale[0]});
            const rirs::Row diagonal = {.17};
            samples.overlap(q, true, gram, scale, &diagonal, group, cache);
        }
        for (int r = 0; cache.stride && r < mesh.count; ++r)
        {
            const double* derivative = cache.adjoints.data + r * cache.stride;
            samples.back_project(r, derivative);
        }
        rirs::Row response(mesh.count);
        rirs::distributed::download(response.data(), samples.adjoint.data, mesh.count);
        observables.insert(observables.end(), response.begin(), response.end());
        if (!budget) reference = observables;
        else
            for (size_t j = 0; j < reference.size(); ++j)
                EXPECT_NEAR(observables[j], reference[j], 1.e-13) << j;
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
