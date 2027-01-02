#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/libm/libm.h"
#include "source_base/module_device/device.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/kernels/vnl_op.h"
#include "vnl_pw.h"
#include "vnl_pw_qrad.h"

#include <algorithm>
#include <cmath>

/**
 * @file vnl_pw_deeq.cpp
 * @brief Update the effective D coefficients (deeq / deeq_nc) for USPP
 *        self-consistent iterations.
 *
 * This file contains:
 * - cal_effective_D(): main entry, dispatch between KB and USPP paths
 * - newq(): compute integral of V_eff * Q via FFT + gemm
 * - newd_so(): rotate deeq into deeq_nc for SOC case
 * - newd_nc(): rotate deeq into deeq_nc for non-collinear case
 */

/**
 * @brief Recalculate effective coefficient matrix for non-local pseudopotential.
 *
 * For norm-conserving (KB) pseudopotentials, copy dvan into deeq directly.
 * For Vanderbilt USPP, call newq() to add the augmentation contribution,
 * then rotate into deeq_nc if SOC/non-collinear is enabled.
 *
 * @param veff     effective potential on real-space grid
 * @param rho_basis plane-wave basis for charge density FFT
 * @param cell     unit cell (read-only, but passed by reference for compatibility)
 */
void pseudopot_cell_vnl::cal_effective_D(
    const ModuleBase::matrix &veff, const ModulePW::PW_Basis *rho_basis, UnitCell &cell)
{
    ModuleBase::TITLE("pseudopot_cell_vnl", "cal_effective_D");

    /*
    recalculate effective coefficient matrix for non-local pseudo-potential
    1. assign to each atom from element;
    2. extend to each spin when nspin larger than 1
    3. rotate to effective matrix when spin-orbital coupling is used
    */

    if (!PARAM.globalv.use_uspp)
    {
        for (int iat = 0; iat < cell.nat; iat++)
        {
            const int it = cell.iat2it[iat];
            const int nht = cell.atoms[it].ncpp.nh;
            // nht: number of beta functions per atom type
            for (int is = 0; is < PARAM.inp.nspin; is++)
            {
                for (int ih = 0; ih < nht; ih++)
                {
                    for (int jh = ih; jh < nht; jh++)
                    {
                        if (PARAM.inp.lspinorb)
                        {
                            this->deeq_nc(is, iat, ih, jh) = this->dvan_so(is, it, ih, jh);
                            this->deeq_nc(is, iat, jh, ih) = this->dvan_so(is, it, jh, ih);
                        }
                        else if (PARAM.inp.nspin == 4)
                        {
                            if (is == 0)
                            {
                                this->deeq_nc(is, iat, ih, jh) = this->dvan(it, ih, jh);
                                this->deeq_nc(is, iat, jh, ih) = this->dvan(it, ih, jh);
                            }
                            else if (is == 1)
                            {
                                this->deeq_nc(is, iat, ih, jh) = std::complex<double>(0.0, 0.0);
                                this->deeq_nc(is, iat, jh, ih) = std::complex<double>(0.0, 0.0);
                            }
                            else if (is == 2)
                            {
                                this->deeq_nc(is, iat, ih, jh) = std::complex<double>(0.0, 0.0);
                                this->deeq_nc(is, iat, jh, ih) = std::complex<double>(0.0, 0.0);
                            }
                            else if (is == 3)
                            {
                                this->deeq_nc(is, iat, ih, jh) = this->dvan(it, ih, jh);
                                this->deeq_nc(is, iat, jh, ih) = this->dvan(it, ih, jh);
                            }
                        }
                        else
                        {
                            this->deeq(is, iat, ih, jh) = this->dvan(it, ih, jh);
                            this->deeq(is, iat, jh, ih) = this->dvan(it, ih, jh);
                            // in most of pseudopotential files, number of projections of one orbital is only one,
                            // which lead to diagonal matrix of dion
                            // when number larger than 1, non-diagonal dion should be calculated.
                            if (ih != jh && std::fabs(this->deeq(is, iat, ih, jh)) > 0.0)
                            {
                                this->multi_proj = true;
                            }
                        }
                    }
                }
            }
        }
    }
    else
    {
        newq(veff, rho_basis, cell);

        for (int iat = 0; iat < cell.nat; iat++)
        {
            int it = cell.iat2it[iat];
            if (PARAM.inp.noncolin)
            {
                if (cell.atoms[it].ncpp.has_so)
                {
                    this->newd_so(iat, cell);
                }
                else
                {
                    this->newd_nc(iat, cell);
                }
            }
            else
            {
                for (int is = 0; is < PARAM.inp.nspin; is++)
                {
                    for (int ih = 0; ih < cell.atoms[it].ncpp.nh; ih++)
                    {
                        for (int jh = ih; jh < cell.atoms[it].ncpp.nh; jh++)
                        {
                            deeq(is, iat, ih, jh) += this->dvan(it, ih, jh);
                            deeq(is, iat, jh, ih) = deeq(is, iat, ih, jh);
                        }
                    }
                }
            }
        }
    }
    if (this->use_gpu_)
    {
        if (PARAM.globalv.has_float_data)
        {
            castmem_d2s_h2d_op()(this->s_deeq, this->deeq.ptr, PARAM.inp.nspin * cell.nat * this->nhm * this->nhm);
            castmem_z2c_h2d_op()(
                this->c_deeq_nc, this->deeq_nc.ptr, PARAM.inp.nspin * cell.nat * this->nhm * this->nhm);
        }
        // Keep the double-precision force view current in single-precision runs.
        syncmem_z2z_h2d_op()(this->z_deeq_nc, this->deeq_nc.ptr, PARAM.inp.nspin * cell.nat * this->nhm * this->nhm);
        syncmem_d2d_h2d_op()(this->d_deeq, this->deeq.ptr, PARAM.inp.nspin * cell.nat * this->nhm * this->nhm);
    }
    else
    {
        if (PARAM.globalv.has_float_data)
        {
            castmem_d2s_h2h_op()(this->s_deeq, this->deeq.ptr, PARAM.inp.nspin * cell.nat * this->nhm * this->nhm);
            castmem_z2c_h2h_op()(
                this->c_deeq_nc, this->deeq_nc.ptr, PARAM.inp.nspin * cell.nat * this->nhm * this->nhm);
        }
        // There's no need to synchronize double precision pointers while in a CPU environment.
    }
}

ModuleBase::ComplexMatrix pw::uspp::weighted_fourier_potential(
    const ModulePW::PW_Basis &basis, const ModuleBase::matrix &potential)
{
    // Empty local partitions must still participate in the collective FFT.
    const int columns = std::max(1, basis.npw);
    ModuleBase::ComplexMatrix reciprocal(potential.nr, columns);
    for (int spin = 0; spin < potential.nr; ++spin)
    {
        const double *const real_space = potential.c + spin * potential.nc;
        std::complex<double> *const spectrum = &reciprocal(spin, 0);
        basis.real2recip(real_space, spectrum);
    }
    if (basis.gamma_only)
    {
        // The real FFT truncates just one axis. The zero and (for even
        // sizes) Nyquist planes retain both conjugate modes across the
        // pool. Only interior planes need their missing partner's weight.
        const int extent = basis.xprime ? basis.nx : basis.ny;
        for (int k = 0; k < basis.npw; ++k)
        {
            const ModuleBase::Vector3<double> &g = basis.gdirect[k];
            const int index = static_cast<int>(basis.xprime ? g.x : g.y);
            if (index > 0 && 2 * index < extent)
            {
                for (int spin = 0; spin < potential.nr; ++spin)
                {
                    reciprocal(spin, k) *= 2.0;
                }
            }
        }
    }
    return reciprocal;
}

// D^I_ij - D^0_ij = Omega Re sum_G [ V(G) exp(i G.R_I) conj(Q_ij(G)) ].
// Interleaved real/imaginary components turn this real inner product into
// a real matrix product. The potential already includes FFT multiplicities.
void pseudopot_cell_vnl::newq(const ModuleBase::matrix &veff, const ModulePW::PW_Basis *basis, UnitCell &cell)
{
    ModuleBase::TITLE("pseudopot_cell_vnl", "newq");
    deeq.zero_out();
    const pw::uspp::AugmentationGrid grid(*this, basis->npw, cell.tpiba, basis->gcar);
    const ModuleBase::ComplexMatrix potential = pw::uspp::weighted_fourier_potential(*basis, veff);
    const int width = 2 * grid.npw;
    const std::complex<double> phase_unit = ModuleBase::IMAG_UNIT * ModuleBase::TWO_PI;
    for (int itype = 0; itype < cell.ntype; ++itype)
    {
        const Atom &species = cell.atoms[itype];
        const int nh = species.ncpp.nh;
        if (!species.ncpp.tvanp || nh == 0 || grid.npw == 0)
        {
            continue;
        }
        const int pairs = nh * (nh + 1) / 2;
        ModuleBase::ComplexMatrix transforms(pairs, grid.npw);
        grid.transform_pairs(*this, itype, nh, transforms);
        const double *const q = reinterpret_cast<const double *>(transforms.c);

        ModuleBase::ComplexMatrix translated(veff.nr, grid.npw);
        ModuleBase::matrix projections(veff.nr, pairs);
        const double *const v = reinterpret_cast<const double *>(translated.c);
        for (int site = 0; site < species.na; ++site)
        {
            const int atom = cell.itia2iat(itype, site);
            for (int ig = 0; ig < grid.npw; ++ig)
            {
                const double cycles = grid.gcar[ig] * species.tau[site];
                const std::complex<double> angle = phase_unit * cycles;
                const std::complex<double> phase = ModuleBase::libm::exp(angle);
                for (int spin = 0; spin < veff.nr; ++spin)
                {
                    translated(spin, ig) = phase * potential(spin, ig);
                }
            }
            BlasConnector::gemm(
                'N', 'T', veff.nr, pairs, width, cell.omega, v, width, q, width, 0.0, projections.c, pairs);
            for (int spin = 0; spin < veff.nr; ++spin)
            {
                int ijh = 0;
                for (int ih = 0; ih < nh; ++ih)
                {
                    for (int jh = ih; jh < nh; ++jh)
                    {
                        const double element = projections(spin, ijh);
                        deeq(spin, atom, ih, jh) = element;
                        deeq(spin, atom, jh, ih) = element;
                        ++ijh;
                    }
                }
            }
        }
    }
    const int entries = deeq.getSize();
    Parallel_Reduce::reduce_pool(deeq.ptr, entries);
}

/**
 * @brief Rotate deeq into deeq_nc for spin-orbit coupling case.
 *
 * Uses the SOC rotation coefficients soc.fcoef to transform the scalar
 * and magnetic (x, y, z) components of deeq into the full 2x2 spinor deeq_nc.
 *
 * @param iat  atom index
 * @param cell unit cell
 */
void pseudopot_cell_vnl::newd_so(const int &iat, UnitCell &cell)
{
    ModuleBase::TITLE("pseudopot_cell_vnl", "newd_so");

    const int it = cell.iat2it[iat];
    Atom_pseudo *upf = &cell.atoms[it].ncpp;
    int ijs = 0;
    for (int is1 = 0; is1 < 2; is1++)
    {
        for (int is2 = 0; is2 < 2; is2++)
        {
            for (int ih = 0; ih < upf->nh; ih++)
            {
                for (int jh = 0; jh < upf->nh; jh++)
                {
                    deeq_nc(ijs, iat, ih, jh) = dvan_so(ijs, it, ih, jh);

                    for (int kh = 0; kh < upf->nh; kh++)
                    {
                        for (int lh = 0; lh < upf->nh; lh++)
                        {
                            const std::complex<double> spin_uu =
                                soc.fcoef(it, is1, 0, ih, kh) * soc.fcoef(it, 0, is2, lh, jh);
                            const std::complex<double> spin_dd =
                                soc.fcoef(it, is1, 1, ih, kh) * soc.fcoef(it, 1, is2, lh, jh);
                            const std::complex<double> scalar_term = deeq(0, iat, kh, lh) * (spin_uu + spin_dd);

                            if (PARAM.globalv.domag)
                            {
                                const std::complex<double> spin_ud =
                                    soc.fcoef(it, is1, 0, ih, kh) * soc.fcoef(it, 1, is2, lh, jh);
                                const std::complex<double> spin_du =
                                    soc.fcoef(it, is1, 1, ih, kh) * soc.fcoef(it, 0, is2, lh, jh);
                                const std::complex<double> mag_x_term = deeq(1, iat, kh, lh) * (spin_ud + spin_du);
                                const std::complex<double> mag_y_term =
                                    ModuleBase::NEG_IMAG_UNIT * deeq(2, iat, kh, lh) * (spin_ud - spin_du);
                                const std::complex<double> mag_z_term = deeq(3, iat, kh, lh) * (spin_uu - spin_dd);

                                deeq_nc(ijs, iat, ih, jh) += scalar_term + mag_x_term + mag_y_term + mag_z_term;
                            }
                            else
                            {
                                deeq_nc(ijs, iat, ih, jh) += scalar_term;
                            }
                        }
                    }
                }
            }
            ijs++;
        }
    }
}

/**
 * @brief Rotate deeq into deeq_nc for non-collinear magnetic case.
 *
 * Combines the scalar deeq components into the Pauli-matrix representation
 * of deeq_nc for non-collinear magnetism without SOC.
 *
 * @param iat  atom index
 * @param cell unit cell
 */
void pseudopot_cell_vnl::newd_nc(const int &iat, UnitCell &cell)
{
    ModuleBase::TITLE("pseudopot_cell_vnl", "newd_nc");

    const int it = cell.iat2it[iat];
    Atom_pseudo *upf = &cell.atoms[it].ncpp;

    for (int ih = 0; ih < upf->nh; ih++)
    {
        for (int jh = 0; jh < upf->nh; jh++)
        {
            if (PARAM.inp.lspinorb)
            {
                deeq_nc(0, iat, ih, jh) = dvan_so(0, it, ih, jh) + deeq(0, iat, ih, jh) + deeq(3, iat, ih, jh);
                deeq_nc(3, iat, ih, jh) = dvan_so(3, it, ih, jh) + deeq(0, iat, ih, jh) - deeq(3, iat, ih, jh);
            }
            else
            {
                deeq_nc(0, iat, ih, jh) = dvan(it, ih, jh) + deeq(0, iat, ih, jh) + deeq(3, iat, ih, jh);
                deeq_nc(3, iat, ih, jh) = dvan(it, ih, jh) + deeq(0, iat, ih, jh) - deeq(3, iat, ih, jh);
            }
            deeq_nc(1, iat, ih, jh) = deeq(1, iat, ih, jh) + ModuleBase::NEG_IMAG_UNIT * deeq(2, iat, ih, jh);
            deeq_nc(2, iat, ih, jh) = deeq(1, iat, ih, jh) + ModuleBase::IMAG_UNIT * deeq(2, iat, ih, jh);
        }
    }
}
