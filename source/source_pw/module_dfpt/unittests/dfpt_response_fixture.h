#ifndef DFPT_RESPONSE_FIXTURE_H
#define DFPT_RESPONSE_FIXTURE_H

#include "dfpt_test_tool.h"
#include "source_base/constants.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/atom_spec.h"
#include "source_cell/qlist.h"
#include "source_cell/stru_fac.h"
#include "source_pw/module_dfpt/dfpt_hamilt_shift.h"
#include "source_pw/module_dfpt/dfpt_nscf.h"
#include "source_pw/module_dfpt/dfpt_pw_impl.h"
#include "gtest/gtest.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <unistd.h>

namespace ModuleDFPT
{

// A finite plane-wave well with a nonconstant occupied eigenstate. All
// response operators and iterations are production implementations; only
// the input potential and ionic charge are prescribed rather than SCF-built.
class DFPTResponseTest : public ::testing::Test
{
  protected:
    UnitCell cell_;
    ModulePW::PW_Basis rho_;
    ModulePW::PW_Basis_K wfc_;
    ModuleCell::QList qlist_;
    DFPT_PW_Data unused_data_;
    Structure_Factor structure_;
    DFPT_PW driver_;
    std::string scratch_;
    std::string qfile_;
    std::vector<double> potential_;
    psi::Psi<std::complex<double>> states_;
    ModuleBase::matrix weights_;
    ModuleBase::matrix energies_;
    int previous_symmetry_ = 0;

    void SetUp() override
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
        cell_.latvec = ModuleBase::Matrix3(3.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 3.0);
        cell_.GT = cell_.latvec.Inverse();
        cell_.G = cell_.GT.Transpose();
        cell_.omega = 27.0 * cell_.lat0 * cell_.lat0 * cell_.lat0;
        cell_.atoms[0].tau[0] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
        cell_.atoms[0].ncpp.zv = 0.2;
        const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
        ModuleBase::Vector3<double> q_cart;
        dfpt_test::setup_bases(rho_, wfc_, qlist_, unused_data_, cell_, zero, zero, 2, q_cart);
        potential_.resize(rho_.nrxx);
        for (int ix = 0; ix < rho_.nx; ++ix)
        {
            for (int iy = 0; iy < rho_.ny; ++iy)
            {
                for (int iz = 0; iz < rho_.nz; ++iz)
                {
                    const int index = (ix * rho_.ny + iy) * rho_.nz + iz;
                    potential_[index] = 0.15 * std::cos(ModuleBase::TWO_PI * ix / rho_.nx) +
                                        0.11 * std::cos(ModuleBase::TWO_PI * iy / rho_.ny) +
                                        0.07 * std::cos(ModuleBase::TWO_PI * iz / rho_.nz);
                }
            }
        }
        DFPT_Pert perturbation;
        perturbation.init(cell_, &rho_, &wfc_, structure_);
        DFPT_HamiltShift hamiltonian(cell_, &rho_, &wfc_, potential_, &perturbation);
        hamiltonian.set_context(zero, 0);
        hamiltonian.set_shift(0.0);
        const int dimension = hamiltonian.dimension();
        std::vector<double> preconditioner(dimension);
        for (int ig = 0; ig < dimension; ++ig)
        {
            preconditioner[ig] = cell_.tpiba2 * hamiltonian.basis().get_gk2(ig) + 0.1;
        }
        std::vector<std::vector<std::complex<double>>> eigenvectors;
        std::vector<double> eigenvalues;
        const int result =
            DFPT_NSCF::lowest_eigpairs(hamiltonian, preconditioner, 2, 200, 1e-12, eigenvectors, eigenvalues);
        ASSERT_EQ(result, 0);
        ASSERT_EQ(eigenvalues.size(), 2u);
        ASSERT_GT(eigenvalues[1] - eigenvalues[0], 0.1);
        states_.resize(1, 2, wfc_.npwk_max);
        weights_.create(1, 2);
        energies_.create(1, 2);
        weights_(0, 0) = 2.0;
        weights_(0, 1) = 0.0;
        for (int band = 0; band < 2; ++band)
        {
            energies_(0, band) = eigenvalues[band];
            for (int ig = 0; ig < dimension; ++ig)
            {
                states_(0, band, ig) = eigenvectors[band][ig];
            }
        }
        driver_.set_qfile(qfile_);
        driver_.set_compute_q0(false);
        driver_.set_max_iter(100);
        driver_.set_conv_thr(1e-6);
        driver_.set_lin_max_iter(200);
        driver_.set_lin_conv_thr(1e-10);
        driver_.set_mix_type("rho_broyden");
        driver_.set_mix_beta(0.2);
        driver_.init(
            cell_, states_, &rho_, &wfc_, &structure_, potential_, weights_, energies_, nullptr, 2.0,
            dfpt_test::ecutwfc, nullptr, 0);
        // A threadsafe death-test child re-enters SetUp and exits without
        // TearDown. The driver owns the parsed q list after initialization.
        ASSERT_EQ(std::remove(qfile_.c_str()), 0);
        ASSERT_EQ(rmdir(scratch_.c_str()), 0);
        qfile_.clear();
        scratch_.clear();
        ASSERT_TRUE(impl().build_occ_kq(0).ok);
    }

    void TearDown() override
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

    DFPT_PW::Impl &impl() { return *driver_.pimpl_; }
    DFPT_PW_Data &data() { return impl().data_; }

    void prepare_joint_response()
    {
        // The prescribed even potential and the origin atom admit this
        // nontrivial subgroup. Supplying its mode action isolates the
        // coupled response from crystal-search and MPI concerns.
        const ModuleBase::Matrix3 rotations[2] = {ModuleBase::Matrix3(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
            ModuleBase::Matrix3(-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0)};
        const ModuleBase::Vector3<double> translations[2];
        const std::vector<std::vector<int>> atom_images = {{0}, {0}};
        impl().orbit_ops_ = build_mode_images(cell_.latvec, rotations, translations, atom_images, 2, 1);
        ASSERT_EQ(impl().orbit_ops_.size(), 2u);
        impl().orbit_ixyz2ipw_.assign(rho_.fftnxyz, -1);
        for (int ig = 0; ig < rho_.npw; ++ig)
        {
            const int isz = rho_.ig2isz[ig];
            const int iz = isz % rho_.nz;
            const int stick = isz / rho_.nz;
            const int ixy = rho_.is2fftixy[stick];
            const int ix = ixy / rho_.fftny;
            const int iy = ixy % rho_.fftny;
            const int index = (ix * rho_.fftny + iy) * rho_.fftnz + iz;
            impl().orbit_ixyz2ipw_[index] = ig;
        }
        impl().orbit_ready_ = true;
        cell_.symm.nrotk = 2;
        ModuleSymmetry::Symmetry::symm_flag = 1;
    }

    DFPT_PW::ResponseResult run_displacement_pass() { return impl().run_displacement_irrep_pass(0, 0, nullptr); }
    DFPT_PW::ResponseResult run_field_orbit() { return impl().solve_response_orbit(0, true, nullptr); }

    void expect_failure(const DFPT_PW::ResponseResult &result, const std::string &reason)
    {
        ASSERT_FALSE(result.ok);
        EXPECT_NE(result.message.find(reason), std::string::npos) << result.message;
    }

    void set_q_complete(int iq)
    {
        data().set_converged(iq, 0, true);
        ModuleBase::ComplexMatrix matrix(3, 3);
        matrix.zero_out();
        data().set_dynmat_raw(iq, matrix);
        data().set_phon_freq(iq, {0.0, 1.0, 2.0});
    }

    void set_complete_results()
    {
        set_q_complete(0);
        set_q_complete(1);
    }
};
} // namespace ModuleDFPT

#endif
