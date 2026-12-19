#include "../sto_wfc_output.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_global.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <gtest/gtest.h>
#include <sstream>
#include <type_traits>
#include <unistd.h>
#include <vector>

namespace
{
std::vector<char> read_record(std::ifstream &stream)
{
    int size = 0;
    stream.read(reinterpret_cast<char *>(&size), sizeof(size));
    EXPECT_TRUE(stream.good());
    if (!stream || size < 0)
    {
        return {};
    }
    std::vector<char> record(size);
    stream.read(record.data(), size);
    int end = 0;
    stream.read(reinterpret_cast<char *>(&end), sizeof(end));
    EXPECT_TRUE(stream.good());
    EXPECT_EQ(end, size);
    return record;
}

void check_file(
    const std::string &path,
    const int format,
    const int rows,
    const int ik,
    const double offset)
{
    std::ifstream stream(path, std::ios::binary);
    ASSERT_TRUE(stream.good()) << path;
    int ng = 0;
    int nbands = 0;
    std::string line;
    if (format == 1)
    {
        std::getline(stream, line);
        std::getline(stream, line);
        std::istringstream header(line);
        double ignored = 0;
        for (int i = 0; i < 6; ++i)
        {
            header >> ignored;
        }
        header >> ng >> nbands;
        ASSERT_TRUE(header.good());
    }
    else
    {
        const std::vector<char> header = read_record(stream);
        ASSERT_EQ(header.size(), 72u);
        std::memcpy(&ng, header.data() + 40, sizeof(ng));
        std::memcpy(&nbands, header.data() + 44, sizeof(nbands));
        const std::vector<char> lattice = read_record(stream);
        EXPECT_EQ(lattice.size(), 72u);
        const std::vector<char> gvectors = read_record(stream);
        EXPECT_EQ(gvectors.size(), 3 * ng * sizeof(int));
    }
    ASSERT_GT(ng, 0);
    ASSERT_EQ(nbands, rows);
    for (int band = 0; band < rows; ++band)
    {
        const std::complex<double> expected(10 * ik + band + 1 + offset, 0.25);
        if (format == 1)
        {
            const std::string tag = "< Band " + std::to_string(band + 1) + " >";
            while (std::getline(stream, line) && line != tag)
            {
            }
            ASSERT_TRUE(stream.good());
            for (int ig = 0; ig < ng; ++ig)
            {
                double real = 0;
                double imag = 0;
                stream >> real >> imag;
                ASSERT_FALSE(stream.fail());
                EXPECT_DOUBLE_EQ(real, expected.real());
                EXPECT_DOUBLE_EQ(imag, expected.imag());
            }
            std::getline(stream, line);
            while (std::getline(stream, line) && line.empty())
            {
            }
            EXPECT_EQ(line, tag);
        }
        else
        {
            const std::vector<char> record = read_record(stream);
            ASSERT_EQ(record.size(), ng * sizeof(std::complex<double>));
            for (int ig = 0; ig < ng; ++ig)
            {
                std::complex<double> actual;
                std::memcpy(&actual, record.data() + ig * sizeof(actual), sizeof(actual));
                EXPECT_EQ(actual, expected);
            }
        }
    }
}

template <typename Device>
void fill_wavefunction(psi::Psi<std::complex<double>, Device> &wavefunction, const double offset)
{
    const int stride = wavefunction.get_nbasis();
    const int bands = wavefunction.get_nbands();
    std::vector<std::complex<double>> host(wavefunction.size());
    for (int ik = 0; ik < wavefunction.get_nk(); ++ik)
    {
        for (int band = 0; band < bands; ++band)
        {
            for (int ig = 0; ig < stride; ++ig)
            {
                host[(ik * bands + band) * stride + ig] = std::complex<double>(10 * ik + band + 1 + offset, 0.25);
            }
        }
    }
    if (!host.empty())
    {
        const std::size_t count = host.size();
        std::complex<double> *destination = wavefunction.get_pointer();
        const std::complex<double> *origin = host.data();
        base_device::memory::synchronize_memory_op<std::complex<double>, Device, base_device::DEVICE_CPU>()(
            destination, origin, count);
    }
}

struct CpuOutput
{
    using type = base_device::DEVICE_CPU;
};
struct GpuOutput
{
    using type = base_device::DEVICE_GPU;
};
template <typename Device>
class StoWfcOutputTest : public testing::Test
{
};
#if defined(__CUDA) || defined(__ROCM)
typedef testing::Types<CpuOutput, GpuOutput> OutputDevices;
#else
typedef testing::Types<CpuOutput> OutputDevices;
#endif
TYPED_TEST_SUITE(StoWfcOutputTest, OutputDevices);

TYPED_TEST(StoWfcOutputTest, SelectedRowsTextBinaryAndEmptyGroups)
{
    using Device = typename TypeParam::type;
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("world", MPI_COMM_WORLD);
    const Parallel::ParaWorld pool = Parallel::ParaWorld::make_mpi("pool", POOL_WORLD);
    const int group = world.rank() / pool.size();
    Input_para input;
    input.kpar = 1;
    // Band-group naming is covered by the integration cases; the KS dump is
    // only available with bndpar = 1, so the unit test keeps one band group.
    input.bndpar = 1;
    input.nspin = 1;
    input.ecutwfc = 8;
    input.nbands = 6;
    input.nbands_sto = 6;
    K_Vectors kv;
    kv.set_nks(2);
    kv.set_nkstot(2);
    kv.ik2iktot = {0, 1};
    kv.kvec_d = {{0, 0, 0}, {0.1, 0.2, 0.3}};
    kv.wk = {0.5, 0.5};
    ModulePW::PW_Basis_K basis;
    const int pool_size = pool.size();
    const int pool_rank = pool.rank();
    basis.initmpi(pool_size, pool_rank, POOL_WORLD);
    const ModuleBase::Matrix3 lattice(1, 0, 0, 0, 1, 0, 0, 0, 1);
    basis.initgrids(5, lattice, 32);
    const ModuleBase::Vector3<double> *kpoints = kv.kvec_d.data();
    basis.initparameters(false, 8, 2, kpoints);
    basis.setuptransform();
    basis.collect_local_pw();
    kv.kvec_c = {basis.kvec_c[0], basis.kvec_c[1]};
    kv.ngk = {basis.npwk[0], basis.npwk[1]};
    psi::Psi<std::complex<double>, Device> ks(2, 6, basis.npwk_max, kv.ngk, true);
    fill_wavefunction(ks, 2000.0);
    for (int empty = 0; empty < 2; ++empty)
    {
        const int rows = empty && group == 0 ? 0 : 6;
        Stochastic_WF<std::complex<double>, Device> stochastic;
        stochastic.nchip = new int[2]{rows, rows};
        stochastic.nchip_max = rows;
        stochastic.chi0 = new psi::Psi<std::complex<double>, Device>(2, rows, basis.npwk_max, kv.ngk, true);
        // The CPU owner normally aliases chi0_cpu; GPU owns chi0 separately.
        if (std::is_same<Device, base_device::DEVICE_CPU>::value)
        {
            stochastic.chi0_cpu = reinterpret_cast<psi::Psi<std::complex<double>> *>(stochastic.chi0);
        }
        stochastic.shchi = new psi::Psi<std::complex<double>, Device>(2, rows, basis.npwk_max, kv.ngk, true);
        stochastic.chiortho = new psi::Psi<std::complex<double>, Device>(2, rows, basis.npwk_max, kv.ngk, true);
        // chi0 and chiortho carry different values, so the test notices if the
        // writer dumps the wrong buffer for the selected nbands branch.
        fill_wavefunction(*stochastic.chi0, 0.0);
        fill_wavefunction(*stochastic.shchi, 0.0);
        fill_wavefunction(*stochastic.chiortho, 1000.0);
        const std::string directory = testing::TempDir() + "abacus_sto_wfc_" + std::to_string(group) + "/";
        std::ofstream log;
        const ModuleIO::OutputContext output{directory, log, world.rank(), 0, group};
        // nbands > 0 writes the plain KS orbitals plus the stochastic
        // orbitals orthogonalized against them, nbands == 0 only the raw
        // stochastic orbitals.
        const int nband_values[2] = {6, 0};
        for (int i = 0; i < 2; ++i)
        {
            input.nbands = nband_values[i];
            const int expected_rows = std::min(rows, input.nbands > 0 ? 2 : 4);
            const double expected_offset = (input.nbands > 0) ? 1000.0 : 0.0;
            for (int format = 1; format <= 2; ++format)
            {
                // out_app_flag = 2 embeds the one-based ionic step; SDFT never
                // writes an electronic-step block.
                for (int app_flag = 0; app_flag <= 2; app_flag += 2)
                {
                    input.out_wfc_pw = format;
                    input.out_app_flag = app_flag;
                    const int istep = (app_flag == 2) ? 2 : -1;
                    const int append_step = (app_flag == 2) ? 2 : -1;
                    ModuleIO::write_sto_wfc(output, input, kv, basis, ks, stochastic, istep, append_step);
                    Parallel::barrier(pool);
                    if (pool.rank() == 0)
                    {
                        const std::string step = (app_flag == 2) ? "g3" : "";
                        const std::string extension = format == 1 ? ".txt" : ".dat";
                        for (int ik = 0; ik < 2; ++ik)
                        {
                            const std::string ktag = directory + "wf" + "k" + std::to_string(ik + 1) + step;
                            if (input.nbands > 0)
                            {
                                const std::string ks_path = ktag + "_pw" + extension;
                                check_file(ks_path, format, ks.get_nbands(), ik, 2000.0);
                                std::remove(ks_path.c_str());
                                const std::string sto_path = ktag + "_sto_ortho_pw" + extension;
                                check_file(sto_path, format, expected_rows, ik, expected_offset);
                                std::remove(sto_path.c_str());
                            }
                            else
                            {
                                const std::string sto_path = ktag + "_sto_pw" + extension;
                                check_file(sto_path, format, expected_rows, ik, expected_offset);
                                std::remove(sto_path.c_str());
                            }
                        }
                        rmdir(directory.c_str());
                    }
                    Parallel::barrier(pool);
                }
            }
        }
    }
}
} // namespace

int main(int argc, char **argv)
{
    int size = 1;
    int threads = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, size, threads, rank);
    const int groups = size > 1 ? 2 : 1;
    int group_size = 0;
    int group_rank = 0;
    int group = 0;
    int pool_size = 0;
    int pool_rank = 0;
    int pool = 0;
    Parallel_Global::divide_pools(size, rank, groups, 1, group_size, group_rank, group, pool_size, pool_rank, pool);
    int diagonal_rank = 0;
    int diagonal_size = 0;
    int diagonal_group = 0;
    int grid_rank = 0;
    int grid_size = 0;
    Parallel_Global::split_diag_world(1, size, rank, diagonal_rank, diagonal_size, diagonal_group);
    Parallel_Global::split_grid_world(1, size, rank, grid_rank, grid_size);
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
