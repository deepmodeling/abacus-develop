#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_cell/atom_spec.h"
#include "source_cell/qlist.h"
#include "source_pw/module_dfpt/dfpt_hamilt_shift.h"
#include "source_pw/module_dfpt/dfpt_nscf.h"
#include "source_pw/module_dfpt/dfpt_pw_impl.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace ModuleDFPT
{
void DFPTResponseTest::SetUp()
{
    previous_symmetry_ = ModuleSymmetry::Symmetry::symm_flag;
    ModuleSymmetry::Symmetry::symm_flag = -1;
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    const std::string pattern = ::testing::TempDir() + "/dfpt-response-XXXXXX";
    std::vector<char> path(pattern.begin(), pattern.end());
    path.push_back('\0');
    char *created = mkdtemp(path.data());
    ASSERT_NE(created, nullptr);
    scratch_ = created;
    qfile_ = scratch_ + "/QFILE";
    std::ofstream qout(qfile_);
    qout << "Q_POINTS\n2\nDirect\n0 0 0 1\n0.125 0 0 1\n";
    qout.close();
    ASSERT_FALSE(qout.fail());

    ModuleBase::Matrix3 lattice;
    dfpt_test::setup_cell(cell_, lattice);
    const double edge = 3.0; // in units of lat0
    cell_.latvec = ModuleBase::Matrix3(edge, 0, 0, 0, edge, 0, 0, 0, edge);
    cell_.GT = cell_.latvec.Inverse();
    cell_.G = cell_.GT.Transpose();
    cell_.omega = edge * edge * edge * cell_.lat0 * cell_.lat0 * cell_.lat0;
    cell_.atoms[0].tau[0] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    cell_.atoms[0].ncpp.zv = 0.2;
    const ModuleBase::Vector3<double> gamma;
    const int nbands = 2;
    const int gamma_k = 0;
    const double nelec = 2.0;
    ModuleBase::Vector3<double> q_cart;
    ModuleCell::QList qlist;
    DFPT_PW_Data basis_data;
    dfpt_test::setup_bases(rho_, wfc_, qlist, basis_data, cell_, gamma, gamma, nbands, q_cart);
    std::vector<double> veff_r(rho_.nrxx);
    // Unequal Fourier components leave inversion intact and split the first excited shell.
    for (int ir = 0; ir < rho_.nrxx; ++ir)
    {
        const int ix = ir / rho_.nz / rho_.ny;
        const int iy = ir / rho_.nz % rho_.ny;
        const int iz = ir % rho_.nz;
        const double phase_x = ModuleBase::TWO_PI * ix / rho_.nx;
        const double phase_y = ModuleBase::TWO_PI * iy / rho_.ny;
        const double phase_z = ModuleBase::TWO_PI * iz / rho_.nz;
        veff_r[ir] = 0.15 * std::cos(phase_x) + 0.11 * std::cos(phase_y) + 0.07 * std::cos(phase_z);
    }
    DFPT_Pert perturbation;
    perturbation.init(cell_, &rho_, &wfc_, structure_);
    DFPT_HamiltShift hamiltonian(cell_, &rho_, &wfc_, veff_r, &perturbation);
    hamiltonian.set_context(gamma, gamma_k);
    hamiltonian.set_shift(0.0);
    const int dimension = hamiltonian.dimension();
    std::vector<double> preconditioner(dimension);
    for (int ig = 0; ig < dimension; ++ig)
    {
        preconditioner[ig] = cell_.tpiba2 * hamiltonian.basis().get_gk2(ig) + 0.1;
    }
    std::vector<std::vector<std::complex<double>>> eigenvectors;
    std::vector<double> eigenvalues;
    const int max_iter = 200;
    const double eig_tol = 1e-12;
    const int eig_status =
        DFPT_NSCF::lowest_eigpairs(hamiltonian, preconditioner, nbands, max_iter, eig_tol, eigenvectors, eigenvalues);
    ASSERT_EQ(eig_status, 0);
    ASSERT_EQ(eigenvalues.size(), 2u);
    ASSERT_GT(eigenvalues[1] - eigenvalues[0], 0.1);
    const int nk = 1;
    states_.resize(nk, nbands, wfc_.npwk_max);
    weights_.create(nk, nbands);
    energies_.create(nk, nbands);
    weights_(gamma_k, 0) = nelec;
    weights_(gamma_k, 1) = 0.0;
    for (int band = 0; band < nbands; ++band)
    {
        energies_(gamma_k, band) = eigenvalues[band];
        for (int ig = 0; ig < dimension; ++ig)
        {
            states_(gamma_k, band, ig) = eigenvectors[band][ig];
        }
    }
    driver_.set_qfile(qfile_);
    const bool electric_field = false;
    driver_.set_compute_q0(electric_field);
    driver_.set_max_iter(100);
    driver_.set_conv_thr(1e-6);
    driver_.set_lin_max_iter(200);
    driver_.set_lin_conv_thr(1e-10);
    driver_.set_mix_type("rho_broyden");
    driver_.set_mix_beta(0.2);
    // This model screens with Hartree alone unless the test specifies a local XC derivative.
    const int lda = 1;
    const double zero_kernel = 0.0;
    xc_kernel_.ground_basis = &rho_;
    xc_kernel_.func_type = lda;
    xc_kernel_.k_rr.assign(rho_.nrxx, zero_kernel);
    DFPT_PW_InitContext context{};
    context.xc = &xc_kernel_;
    context.ucell = &cell_;
    context.psi = &states_;
    context.pw_rho = &rho_;
    context.pw_wfc = &wfc_;
    context.sf = &structure_;
    context.veff_r = &veff_r;
    context.wg = &weights_;
    context.eig = &energies_;
    context.nelec = nelec;
    context.ecutwfc = dfpt_test::ecutwfc;
    driver_.init(context);
    // A threadsafe death-test child re-enters SetUp and exits without
    // TearDown. The driver owns the parsed q list after initialization.
    ASSERT_EQ(std::remove(qfile_.c_str()), 0);
    ASSERT_EQ(rmdir(scratch_.c_str()), 0);
    qfile_.clear();
    scratch_.clear();
    const int gamma_q = 0;
    impl().proj_gamma_occ(gamma_q);
}

void DFPTResponseTest::TearDown()
{
    ModuleSymmetry::Symmetry::symm_flag = previous_symmetry_;
    if (!scratch_.empty())
    {
        std::remove(qfile_.c_str());
        rmdir(scratch_.c_str());
    }
    delete[] cell_.atoms;
    cell_.atoms = nullptr;
}

DFPT_PW::Impl &DFPTResponseTest::impl() { return *driver_.pimpl_; }
DFPT_PW_Data &DFPTResponseTest::data() { return impl().data_; }

void DFPTResponseTest::prepare_joint_response()
{
    // The prescribed even potential and the origin atom admit this
    // nontrivial subgroup. Supplying its mode action isolates the
    // coupled response from crystal-search and MPI concerns.
    const int nops = 2;
    const int nat = 1;
    const ModuleBase::Matrix3 rotations[nops] = {{}, {-1, 0, 0, 0, -1, 0, 0, 0, -1}};
    const ModuleBase::Vector3<double> translations[nops];
    const std::vector<std::vector<int>> atom_images = {{0}, {0}};
    DFPT_PW::Impl &solver = impl();
    solver.orbit_ops_ = build_mode_images(cell_.latvec, rotations, translations, atom_images, nops, nat);
    ASSERT_EQ(solver.orbit_ops_.size(), 2u);
    const int absent_pw = -1;
    solver.orbit_ixyz2ipw_.assign(rho_.fftnxyz, absent_pw);
    for (int ig = 0; ig < rho_.npw; ++ig)
    {
        const int isz = rho_.ig2isz[ig];
        const int iz = isz % rho_.nz;
        const int stick = isz / rho_.nz;
        const int ixy = rho_.is2fftixy[stick];
        const int fft_slot = ixy * rho_.fftnz + iz;
        solver.orbit_ixyz2ipw_[fft_slot] = ig;
    }
    solver.orbit_ready_ = true;
    cell_.symm.nrotk = nops;
    ModuleSymmetry::Symmetry::symm_flag = 1;
}

DFPT_PW::ResponseResult DFPTResponseTest::run_gamma_disp()
{
    const int gamma_q = 0;
    const int first_irrep = 0;
    // A previous run may have ended at finite q. Restore the Gamma projector.
    impl().proj_gamma_occ(gamma_q);
    return impl().run_displacement_irrep_pass(gamma_q, first_irrep, nullptr);
}
DFPT_PW::ResponseResult DFPTResponseTest::run_gamma_field()
{
    const int gamma_q = 0;
    const bool electric_field = true;
    return impl().solve_response_orbit(gamma_q, electric_field, nullptr);
}

void DFPTResponseTest::expect_failure(const DFPT_PW::ResponseResult &result, const std::string &reason)
{
    ASSERT_FALSE(result.ok);
    EXPECT_NE(result.message.find(reason), std::string::npos) << result.message;
}

void DFPTResponseTest::set_q_complete(int iq)
{
    const int first_irrep = 0;
    const bool converged = true;
    data().set_converged(iq, first_irrep, converged);
    ModuleBase::ComplexMatrix matrix(3, 3);
    matrix.zero_out();
    data().set_dynmat_raw(iq, matrix);
    data().set_phon_freq(iq, {0.0, 1.0, 2.0});
}

void DFPTResponseTest::seed_q_results()
{
    const int gamma_q = 0;
    const int finite_q = 1;
    set_q_complete(gamma_q);
    set_q_complete(finite_q);
}
} // namespace ModuleDFPT
