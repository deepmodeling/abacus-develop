#include "source_base/parallel_common.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_lcao/module_lr/utils/lr_util.h"
#include "source_lcao/module_lr/utils/lr_util_hcontainer.h"
#include <algorithm>
#include <complex>
#include <cstdio>
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <map>
#include <sstream>
#include <unistd.h>
#include <vector>

namespace
{
const int test_size = 10;
const int test_nw = 10;
class LRDMTest : public testing::Test
{
protected:
    std::vector<Atom> atoms;
    UnitCell ucell;
    Parallel_Orbitals distribution;
    Parallel_Orbitals* paraV = nullptr;

    void SetUp() override
    {
        atoms.resize(1);
        ucell.atoms = atoms.data(); // Borrowed by the mock UnitCell; vector owns the atoms.
        ucell.ntype = 1;
        ucell.nat = test_size;
        ucell.iat2it.assign(test_size, 0);
        ucell.iat2ia.resize(test_size);
        atoms[0].na = test_size;
        atoms[0].nw = test_nw;
        atoms[0].tau.resize(test_size);
        atoms[0].iw2l.assign(test_nw, 0);
        atoms[0].iw2m.assign(test_nw, 0);
        atoms[0].iw2n.assign(test_nw, 0);
        for (int atom = 0; atom < test_size; ++atom)
        {
            ucell.iat2ia[atom] = atom;
        }
        ucell.set_iat2iwt(1);
        const int dimension = test_size * test_nw;
#ifdef __MPI
        distribution.para_2d().init(dimension, dimension, 2, MPI_COMM_WORLD, false);
#else
        distribution.para_2d().set_serial(dimension, dimension);
#endif
        distribution.set_atomic_trace(ucell.get_iat2iwt(), test_size, dimension);
        paraV = &distribution;
    }
};
}

TEST_F(LRDMTest, LRDotRCountsEachImageOnce)
{
    hamilt::HContainer<double> h1(paraV);
    hamilt::HContainer<double> h2(paraV);
    for (int r = -1; r <= 1; ++r)
    {
        hamilt::AtomPair<double> a(0, 1, r, 0, 0, paraV);
        const int opposite_r = -r;
        hamilt::AtomPair<double> b(0, 1, opposite_r, 0, 0, paraV);
        h1.insert_pair(a);
        h2.insert_pair(b);
    }
    h1.allocate(nullptr, true);
    h2.allocate(nullptr, true);
    double expected = 0.0;
    for (int r = -1; r <= 1; ++r)
    {
        hamilt::BaseMatrix<double>& a = h1.find_pair(0, 1)->get_HR_values(r, 0, 0);
        hamilt::BaseMatrix<double>& b = h2.find_pair(0, 1)->get_HR_values(r, 0, 0);
        const int size = a.get_row_size() * a.get_col_size();
        for (int i = 0; i < size; ++i)
        {
            const double x = r + 2.0;
            const double y = i + 1.0;
            a.get_pointer()[i] = x;
            b.get_pointer()[i] = y;
            expected += x * y;
        }
    }
    EXPECT_DOUBLE_EQ(LR_Util::dot_R_matrix(h1, h2), expected);
}

TEST_F(LRDMTest, LRTransposePreservesAtomIndices)
{
    const int n = test_size * test_nw;
    const std::vector<ModuleBase::Vector3<double>> kvec(1);
    module_dm::DensityMatrix<double, double> dm(paraV, 1, kvec, 1);
    hamilt::HContainer<double> hr(paraV);
    for (int ia = 0; ia < test_size; ++ia)
    {
        for (int ja = 0; ja < test_size; ++ja)
        {
            hamilt::AtomPair<double> pair(ia, ja, paraV);
            hr.insert_pair(pair);
        }
    }
    hr.allocate(nullptr, true);
    hr.fix_gamma();
    dm.init_dmr(hr);
    std::vector<double>& dk = dm.get_dmk_vec()[0];
    for (int j = 0; j < paraV->para_2d().ncloc(); ++j)
    {
        for (int i = 0; i < paraV->para_2d().nrloc(); ++i)
        {
            const int mu = paraV->para_2d().irglb(i);
            const int nu = paraV->para_2d().icglb(j);
            dk[j * paraV->para_2d().nrloc() + i] = mu * n + nu;
        }
    }
    dm.cal_dmr(-1);
    const int passes = 2;
    for (int pass = 0; pass < passes; ++pass)
    {
        for (int ip = 0; ip < dm.get_dmr_ptr(1)->size_atom_pairs(); ++ip)
        {
            const hamilt::AtomPair<double>& pair = dm.get_dmr_ptr(1)->get_atom_pair(ip);
            double const* values = pair.get_HR_values(0).get_pointer();
            for (int i = 0; i < pair.get_row_size(); ++i)
            {
                for (int j = 0; j < pair.get_col_size(); ++j)
                {
                    const int mu = paraV->para_2d().irglb(pair.get_begin_row() + i);
                    const int nu = paraV->para_2d().icglb(pair.get_begin_col() + j);
                    const double expected = pass == 0 ? mu * n + nu : nu * n + mu;
                    EXPECT_DOUBLE_EQ(values[i * pair.get_col_size() + j], expected);
                }
            }
        }
        if (pass == 0)
        {
            LR_Util::transpose_DMR(dm, *paraV);
        }
    }
}

#ifdef __EXX
namespace RI_2D_Comm
{
// Observe the adapter's spin/k input before the expensive RI redistribution.
template <>
std::vector<std::map<TA, std::map<TAC, RI::Tensor<double>>>>
split_m2D_ktoR<double, std::vector<double>>(
    const UnitCell&, const K_Vectors&, const std::vector<const std::vector<double>*>& mks,
    const Parallel_Blkcyclic&, const int nspin, const bool)
{
    EXPECT_EQ(nspin, 2);
    EXPECT_EQ(mks.size(), 4U);
    for (std::size_t ik = 0; ik < mks.size(); ++ik)
    {
        EXPECT_DOUBLE_EQ(mks[ik]->front(), ik + 1.0);
    }
    return std::vector<std::map<TA, std::map<TAC, RI::Tensor<double>>>>(nspin);
}
}

TEST_F(LRDMTest, LRExxAdapterIncludesBothSpinChannels)
{
    K_Vectors kv;
    kv.set_nks(4);
    kv.kvec_d.resize(4);
    module_dm::DensityMatrix<double, double> dm(paraV, 2, kv.kvec_d, 2);
    hamilt::HContainer<double> hr(paraV);
    hr.allocate(nullptr, true);
    dm.init_dmr(hr);
    std::vector<std::vector<double>>& dmk = dm.get_dmk_vec();
    ASSERT_EQ(dmk.size(), 4U);
    for (std::size_t ik = 0; ik < dmk.size(); ++ik)
    {
        std::fill(dmk[ik].begin(), dmk[ik].end(), ik + 1.0);
    }
    const auto ds = LR_Util::get_exx_Ds_gs(dm, ucell, kv, *paraV);
    EXPECT_EQ(ds.size(), 2U);
}
#endif

// The shared R-coordinate implementation also contains an unused TD cleanup path.
int elecstate::TDFieldManager::gauge() const { return 0; }

TEST_F(LRDMTest, SparseWriterKeepsSpinFilesAndDisjointRankKeys)
{
    const int rank = paraV->para_2d().irproc() * paraV->para_2d().ncproc() + paraV->para_2d().icproc();
    const int process_count = paraV->para_2d().nrproc() * paraV->para_2d().ncproc();
    const int active_ranks = std::max(1, process_count - 1);
    GlobalV::DRANK = rank; // The common writer uses the existing diagonal-grid output rank.
    hamilt::HContainer<double> structure(paraV);
    const int zero_image = 99;
    hamilt::AtomPair<double> zero(0, 0, zero_image, 0, 0, paraV);
    structure.insert_pair(zero);
    const int image = rank + 1;
    if (rank < active_ranks)
    {
        hamilt::AtomPair<double> pair(0, 0, image, 0, 0, paraV);
        structure.insert_pair(pair);
    }
    structure.allocate(nullptr, true);
    const std::vector<ModuleBase::Vector3<double>> kvec(1);
    module_dm::DensityMatrix<double, double> dm(paraV, 2, kvec, 1);
    dm.init_dmr(structure);
    ASSERT_EQ(dm.get_dmr_vec().size(), 2);
    for (int spin = 0; spin < 2; ++spin)
    {
        if (rank < active_ranks)
        {
            hamilt::BaseMatrix<double>& block = dm.get_dmr_vec()[spin]->find_pair(0, 0)->get_HR_values(image, 0, 0);
            const int count = block.get_row_size() * block.get_col_size();
            const double value = (spin + 1) * image;
            std::fill(block.get_pointer(), block.get_pointer() + count, value);
        }
    }
    std::string filename;
    if (rank == 0)
    {
        filename = testing::TempDir() + "lr_sparse_spins_" + std::to_string(getpid());
    }
#ifdef __MPI
    Parallel_Common::bcast_string(filename);
#endif
    const std::string out_dir;
    const double threshold = 1e-10;
    std::ostringstream running_log;
    LR_Util::save_DMR(dm, filename, *paraV, out_dir, threshold, running_log);
    if (rank == 0)
    {
        const int dimension = test_size * test_nw;
        for (int spin = 0; spin < 2; ++spin)
        {
            const std::string spin_file = filename + "_s" + std::to_string(spin);
            std::ifstream input(spin_file);
            ASSERT_TRUE(input.is_open());
            std::string line;
            std::getline(input, line);
            // Header step is one-based per governance rule 22 (writer receives istep = 0).
            EXPECT_EQ(line.compare(0, 12, "Ionic_Step 1"), 0);
            std::getline(input, line);
            EXPECT_EQ(line, "Matrix Dimension of EDM(R): " + std::to_string(dimension));
            std::getline(input, line);
            EXPECT_EQ(line, "Matrix number of EDM(R): " + std::to_string(active_ranks));
            for (int expected_image = 1; expected_image <= active_ranks; ++expected_image)
            {
                int rx = 0;
                int ry = 0;
                int rz = 0;
                int count = 0;
                input >> rx >> ry >> rz >> count;
                ASSERT_FALSE(input.fail());
                EXPECT_EQ(rx, expected_image);
                EXPECT_EQ(ry, 0);
                EXPECT_EQ(rz, 0);
                ASSERT_GT(count, 0);
                for (int i = 0; i < count; ++i)
                {
                    double value = 0.0;
                    input >> value;
                    const double expected_value = (spin + 1) * expected_image;
                    EXPECT_DOUBLE_EQ(value, expected_value);
                }
                int index = 0;
                for (int i = 0; i < count + dimension + 1; ++i)
                {
                    input >> index;
                }
                ASSERT_FALSE(input.fail());
            }
            input >> std::ws;
            EXPECT_TRUE(input.eof());
            input.close();
            std::remove(spin_file.c_str());
            EXPECT_NE(running_log.str().find(spin_file), std::string::npos);
        }
    }
}

namespace
{
using PlotValue = std::complex<double>;

void check_plot_state(const Parallel_Blkcyclic &grid, const int nvirt, const int nocc)
{
    Parallel_Blkcyclic px;
#ifdef __MPI
    const int context = grid.ictxt();
    px.set(nvirt, nocc, 1, context);
#else
    px.set_serial(nvirt, nocc);
#endif
    const int nk = 3;
    const int nstates = 4;
    const int last = nstates - 1;
    const int stride = nk * nocc * nvirt;
    const std::size_t nloc = nk * px.size();
    const std::size_t local_size = nstates * nloc;
    std::vector<PlotValue> local(local_size);
    const int global_size = nstates * stride;
    std::vector<PlotValue> reference(global_size);
    for (int i = 0; i < global_size; ++i)
    {
        const double real = i + 1;
        const double imag = 3 - 2 * i;
        reference[i] = PlotValue(real, imag);
    }
    for (int block = 0; block < nstates * nk; ++block)
    {
        for (int lo = 0; lo < px.ncloc(); ++lo)
        {
            for (int lv = 0; lv < px.nrloc(); ++lv)
            {
                const int global = (block * nocc + px.icglb(lo)) * nvirt + px.irglb(lv);
                local[block * px.size() + lo * px.nrloc() + lv] = reference[global];
            }
        }
    }

    const bool empty = grid.irproc() >= nvirt || grid.icproc() >= nocc;
    EXPECT_EQ(local.empty(), empty);
    const PlotValue *src = local.empty() ? nullptr : local.data();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const PlotValue poison(nan, nan);
    std::vector<PlotValue> full(stride, poison);
    const PlotValue *selected = nullptr;
    for (const int state : {0, 1, last})
    {
        const bool ok = LR_Util::select_plot_state(src, state, nloc, selected);
        ASSERT_TRUE(ok);
        LR_Util::gather_plot_state(selected, px, nk, full);
        ASSERT_EQ(full.size(), stride);
        for (int i = 0; i < stride; ++i)
        {
            EXPECT_EQ(full[i], reference[state * stride + i]);
        }
    }

    // Only the owner corrupts the last state. All ranks must reject it.
    const double inf = std::numeric_limits<double>::infinity();
    const PlotValue bad_real(inf, 0.0);
    const PlotValue bad_imag(0.0, nan);
    const int row_off = nvirt > 1 ? 1 : 0;
    const int col_off = nocc > 1 ? 1 : 0;
    for (const int off : {0, 1})
    {
        const int row = off * row_off;
        const int col = off * col_off;
        const bool owner = px.in_this_processor(row, col);
        const std::size_t index = owner ? last * nloc + px.icloc(col) * px.nrloc() + px.irloc(row) : 0;
        for (const PlotValue bad : {bad_real, bad_imag, PlotValue(-inf, 0.0)})
        {
            if (owner)
            {
                local[index] = bad;
            }
            EXPECT_FALSE(LR_Util::select_plot_state(src, last, nloc, selected));
            if (owner)
            {
                local[index] = reference[last * stride + col * nvirt + row];
            }
        }
    }
}

#ifdef __MPI
// Independent factorization for the reference P = B B^H.
// B_h = C_occ X^H and B_e = C_virt X.
template <typename T>
std::vector<T> plot_factors(
    const T *x,
    const T *c,
    const int naos,
    const int nocc,
    const int nvirt,
    const bool hole)
{
    const int columns = hole ? nvirt : nocc;
    const int count = naos * columns;
    std::vector<T> b(count);
    for (int mu = 0; mu < naos; ++mu)
    {
        for (int i = 0; i < nocc; ++i)
        {
            for (int a = 0; a < nvirt; ++a)
            {
                const T value = x[i * nvirt + a];
                if (hole)
                {
                    b[mu * columns + a] += c[i * naos + mu] * LR_Util::get_conj(value);
                }
                else
                {
                    b[mu * columns + i] += c[(nocc + a) * naos + mu] * value;
                }
            }
        }
    }
    return b;
}

template <typename T>
void check_plot_dmk(
    Parallel_Orbitals &pmat,
    const int nvirt,
    const int nocc,
    const T imaginary_unit)
{
    const Parallel_Blkcyclic &pa = pmat.para_2d();
    const int naos = pa.nrglb();
    const int nbands = nocc + nvirt;
    const int nk = 3;
    const int context = pa.ictxt();
    const int block_size = pa.nb();
    Parallel_Blkcyclic px;
    px.set(nvirt, nocc, block_size, context);
    pmat.set_wfc_and_mo_layouts(naos, nbands);
    const Parallel_Blkcyclic &pc = pmat.wfc_layout();
    const std::size_t nx = nk * px.size();
    const std::size_t nc = nk * pc.size();
    std::vector<T> x(nx);
    std::vector<T> c(nc);
    const int pairs = nvirt * nocc;
    const int coeffs = naos * nbands;
    const int total_pairs = nk * pairs;
    const int total_coeffs = nk * coeffs;
    std::vector<T> full_x(total_pairs);
    std::vector<T> full_c(total_coeffs);
    for (int i = 0; i < total_pairs; ++i)
    {
        full_x[i] = (1.0 + i % 7) / 8.0 + imaginary_unit * ((i % 5 - 2) / 4.0);
    }
    for (int i = 0; i < total_coeffs; ++i)
    {
        full_c[i] = (i % 11 - 5) / 8.0 + imaginary_unit * ((i % 13 - 6) / 16.0);
    }
    for (int k = 0; k < nk; ++k)
    {
        const T *xk = full_x.data() + k * pairs;
        const T *ck = full_c.data() + k * coeffs;
        T *local_c = c.data() + k * pc.size();
        LR_Util::scatter_full_to_2d(pc, ck, local_c, false);
        if (!x.empty())
        {
            T *block = x.data() + k * px.size();
            LR_Util::scatter_full_to_2d(px, xk, block, false);
        }
    }

    const std::vector<ModuleBase::Vector3<double>> kvec(nk);
    module_dm::DensityMatrix<T, double> dm(&pmat, 1, kvec, nk);
    const T *local_x = x.empty() ? nullptr : x.data();
    for (const bool hole : {false, true})
    {
        LR_Util::cal_plot_dmk_pblas(local_x, px, c.data(), pc, pa, hole, dm.get_dmk_vec());
        const int columns = hole ? nvirt : nocc;
        for (int k = 0; k < nk; ++k)
        {
            const T *xk = full_x.data() + k * pairs;
            const T *ck = full_c.data() + k * coeffs;
            const std::vector<T> b = plot_factors(xk, ck, naos, nocc, nvirt, hole);
            const T *dk = dm.get_dmk_ptr(k);
            for (int j = 0; j < pa.ncloc(); ++j)
            {
                for (int i = 0; i < pa.nrloc(); ++i)
                {
                    T expected = T();
                    for (int l = 0; l < columns; ++l)
                    {
                        const T right = b[pa.icglb(j) * columns + l];
                        expected += b[pa.irglb(i) * columns + l] * LR_Util::get_conj(right);
                    }
                    const double error = std::abs(dk[j * pa.nrloc() + i] - expected);
                    EXPECT_LT(error, 1.e-12) << "hole=" << hole << " k=" << k << " i=" << i << " j=" << j;
                }
            }
        }
    }
}
#endif

void check_plot_grid(const int rows, const int cols, const bool swap_grid)
{
    const int naos = 7;
    Parallel_Orbitals pmat;
    Parallel_Blkcyclic &grid = pmat.para_2d();
#ifdef __MPI
    grid.init(naos, naos, 1, MPI_COMM_WORLD, swap_grid);
#else
    (void)swap_grid;
    grid.set_serial(naos, naos);
#endif
    ASSERT_EQ(grid.nrproc(), rows);
    ASSERT_EQ(grid.ncproc(), cols);
    check_plot_state(grid, 5, 3);
    check_plot_state(grid, 4, 1);
    check_plot_state(grid, 1, 3);

#ifdef __MPI
    const PlotValue imaginary_unit(0.0, 1.0);
    check_plot_dmk(pmat, 3, 2, imaginary_unit);
    check_plot_dmk(pmat, 4, 1, imaginary_unit);
    check_plot_dmk(pmat, 1, 3, imaginary_unit);
    check_plot_dmk(pmat, 3, 2, 0.0);
#endif

    // The one-rank DMK reference is deliberately neither symmetric nor Hermitian.
    const int count = naos * naos;
    std::vector<PlotValue> full(count);
    for (int i = 0; i < count; ++i)
    {
        const double imag = 100 - i;
        full[i] = PlotValue(i, imag);
    }
    module_dm::DensityMatrix<PlotValue, double> dm(&pmat, 1);
    PlotValue *data = full.data();
#ifdef __MPI
    PlotValue *block = dm.get_dmk_ptr(0);
    LR_Util::scatter_full_to_2d(grid, data, block, false);
#else
    dm.set_dmk_ptr(0, data);
#endif
    const PlotValue *local = dm.get_dmk_ptr(0);
    for (int j = 0; j < grid.ncloc(); ++j)
    {
        for (int i = 0; i < grid.nrloc(); ++i)
        {
            const int offset = grid.icglb(j) * naos + grid.irglb(i);
            EXPECT_EQ(local[j * grid.nrloc() + i], full[offset]);
        }
    }
}
} // namespace

TEST(LRPlotterWiring, SelectedStateAndEffectiveDmk)
{
#ifdef __MPI
    const int np = Parallel_Common::comm_size(MPI_COMM_WORLD);
    if (np == 2)
    {
        check_plot_grid(1, 2, false);
        check_plot_grid(2, 1, true);
        return;
    }
    if (np == 4)
    {
        check_plot_grid(2, 2, false);
        return;
    }
    if (np != 1)
    {
        GTEST_SKIP() << "Plotter grids require one, two or four processes.";
    }
#endif
    check_plot_grid(1, 1, false);
}

TEST(XcKernelNames, CanonicalizesOnlyActualBuiltinAliases)
{
    EXPECT_EQ(LR_Util::canonical_xc_name("PZ"), "lda");
    EXPECT_EQ(LR_Util::canonical_xc_name("SLAPZNOGXNOGC"), "lda");
    EXPECT_EQ(LR_Util::canonical_xc_name("SLAPWPBXPBC"), "pbe");
    EXPECT_EQ(LR_Util::canonical_xc_name("NOX+NOC"), "none");
    EXPECT_EQ(LR_Util::canonical_xc_name("RPA"), "rpa");
    EXPECT_EQ(LR_Util::canonical_xc_name("OPT_ORB"), "opt_orb");
    EXPECT_EQ(LR_Util::canonical_xc_name("Unknown"), "unknown");
}

TEST(XcKernelNames, PreservesTheExistingCanonicalKernelCatalogue)
{
    EXPECT_TRUE(LR_Util::has_local_xc("lda"));
    EXPECT_TRUE(LR_Util::has_local_xc("pwlda"));
    EXPECT_TRUE(LR_Util::has_local_xc("pbe"));
    EXPECT_EQ(LR_Util::hybrid_xc_list().size(), 9u);
    for (const std::string &name : LR_Util::hybrid_xc_list())
    {
        EXPECT_EQ(LR_Util::has_local_xc(name), name != "hf");
    }
    for (const std::string &name : {"rpa",
             "none",
             "pz",
             "pbesol",
             "scan",
             "blyp_lr",
             "muller"})
    {
        EXPECT_FALSE(LR_Util::has_local_xc(name));
    }
}
