#ifndef DIRECT_2D_COULOMB_EWALD_HPP
#define DIRECT_2D_COULOMB_EWALD_HPP

// Direct mixed-Fourier evaluation of the reader-v1 full Coulomb matrix of a
// slab. Ewald_Vq is a template, so this member is defined in a header. The
// dense matrices are handed to a callback: the RI layer must not depend on
// the RPA output layer that owns the reader-v1 file format.

#include "direct_2d_coulomb.h"

#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <map>
#include <mpi.h>
#include <stdexcept>
#include <string>
#include <vector>

template <typename Tdata>
Direct2dCoulomb::MethodMetadata Ewald_Vq<Tdata>::output_direct_2d_coulomb(
    const UnitCell& ucell,
    const double ecut_ry,
    const int kz_order,
    const int gamma_order,
    const int nq_in,
    const std::function<void(const Direct2dCoulomb::QResult&)>& write_q)
{
    if (this->ewald_dimension != 2)
    {
        throw std::invalid_argument("Direct mixed-Fourier Coulomb requires exx_ewald_dim=2.");
    }
    if (!(ecut_ry > 0.0) || !std::isfinite(ecut_ry) || kz_order <= 0 || gamma_order <= 0
        || gamma_order % 2 != 0)
    {
        throw std::invalid_argument("Direct mixed-Fourier Coulomb received invalid quadrature controls.");
    }

    const std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                   std::vector<std::map<std::string, std::string>>>::const_iterator fock_params
        = this->coulomb_param.find(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    if (fock_params == this->coulomb_param.end() || fock_params->second.empty())
    {
        throw std::runtime_error("Direct mixed-Fourier Coulomb could not find the Ewald Fock parameters.");
    }
    const double chi = this->get_singular_chi(ucell, fock_params->second, 2.0, nullptr);
    const double alpha = this->bare_multipole_scale;
    if (alpha <= 0.0)
    {
        throw std::runtime_error("Direct mixed-Fourier Coulomb requires a positive total Ewald Fock alpha.");
    }

    std::vector<std::vector<std::size_t>> type_traversal_to_local(this->abfs.size());
    for (std::size_t type = 0; type < this->abfs.size(); ++type)
    {
        for (std::size_t l = 0; l < this->abfs[type].size(); ++l)
        {
            for (std::size_t n = 0; n < this->abfs[type][l].size(); ++n)
            {
                for (std::size_t m = 0; m < 2 * l + 1; ++m)
                {
                    type_traversal_to_local[type].push_back(this->index_abfs[type][l][n][m]);
                }
            }
        }
    }
    std::vector<int> atom_types(static_cast<std::size_t>(ucell.nat));
    for (int atom = 0; atom < ucell.nat; ++atom)
    {
        atom_types[static_cast<std::size_t>(atom)] = ucell.iat2it[atom];
    }
    const std::vector<std::size_t> global_indices
        = Direct2dCoulomb::atom_global_indices(atom_types, type_traversal_to_local);

    std::vector<Direct2dCoulomb::BasisFunction> basis;
    basis.reserve(global_indices.size());
    std::size_t traversal = 0;
    for (int atom = 0; atom < ucell.nat; ++atom)
    {
        const int type = ucell.iat2it[atom];
        const int atom_in_type = ucell.iat2ia[atom];
        const ModuleBase::Vector3<double> tau = ucell.atoms[type].tau[atom_in_type];
        for (std::size_t l = 0; l < this->abfs[static_cast<std::size_t>(type)].size(); ++l)
        {
            for (std::size_t n = 0; n < this->abfs[static_cast<std::size_t>(type)][l].size(); ++n)
            {
                const Numerical_Orbital_Lm& orbital = this->abfs[static_cast<std::size_t>(type)][l][n];
                const Direct2dCoulomb::RadialTable radial{static_cast<int>(l),
                                                          orbital.getDk(),
                                                          orbital.getPsif(),
                                                          static_cast<std::size_t>(orbital.getNk())};
                for (std::size_t m = 0; m < 2 * l + 1; ++m)
                {
                    basis.push_back({radial,
                                     static_cast<int>(m),
                                     global_indices.at(traversal),
                                     tau});
                    ++traversal;
                }
            }
        }
    }
    if (traversal != global_indices.size())
    {
        throw std::runtime_error("Direct mixed-Fourier Coulomb auxiliary traversal is inconsistent.");
    }
    std::vector<int> atom_naux(static_cast<std::size_t>(ucell.nat), 0);
    for (int atom = 0; atom < ucell.nat; ++atom)
    {
        atom_naux[static_cast<std::size_t>(atom)]
            = static_cast<int>(type_traversal_to_local[static_cast<std::size_t>(ucell.iat2it[atom])].size());
    }

    int mpi_rank = 0;
    MPI_Comm_rank(this->mpi_comm, &mpi_rank);
    // reader-v1 labels the q points by the local k index and the rank, as in
    // RPA_LRI::out_coulomb_k_v1. Use the same list so the direct and the Ewald
    // paths produce the same set of V_full_* files.
    const int nq = nq_in;
    const double lz_bohr = ucell.a3.norm() * ucell.lat0;
    for (int ik = 0; ik < nq; ++ik)
    {
        const ModuleBase::Vector3<double> q_cart = this->p_kv->kvec_c[static_cast<std::size_t>(ik)];
        const ModuleBase::Vector3<double> q_direct
            = Direct2dCoulomb::cartesian_to_direct(ucell.G, q_cart);
        if (std::abs(q_direct.z) > 1.0e-12)
        {
            throw std::runtime_error("Direct mixed-Fourier Coulomb requires q_z = 0.");
        }
        const std::vector<Direct2dCoulomb::ReciprocalLine2D> lines
            = Direct2dCoulomb::enumerate_reciprocal_lines(ucell.G, q_direct, ucell.tpiba, ecut_ry);
        std::vector<Direct2dCoulomb::ReciprocalLine2D> regular_lines;
        regular_lines.reserve(lines.size());
        for (const Direct2dCoulomb::ReciprocalLine2D& line : lines)
        {
            if (line.k_parallel_bohr > 1.0e-14)
            {
                regular_lines.push_back(line);
            }
        }
        std::vector<Direct2dCoulomb::MixedFourierPoint> points
            = Direct2dCoulomb::expand_mixed_fourier_points(regular_lines, ucell.tpiba, kz_order);
        const bool is_gamma = q_cart.norm2() <= 1.0e-20;
        if (is_gamma)
        {
            const std::vector<Direct2dCoulomb::InPlaneQuadraturePoint> gamma_plane
                = Direct2dCoulomb::gamma_plane_quadrature(
                    ucell.G, ucell.tpiba, this->nmp, gamma_order, chi);
            const std::vector<Direct2dCoulomb::MixedFourierPoint> gamma_points
                = Direct2dCoulomb::expand_gamma_zero_line(gamma_plane, ucell.tpiba, ecut_ry, kz_order);
            points.insert(points.end(), gamma_points.begin(), gamma_points.end());
        }
        Direct2dCoulomb::QResult q_result;
        q_result.iq = ik + 1;
        q_result.atom_naux = atom_naux;
        q_result.q_direct = q_direct;
        q_result.q_cart = q_cart;
        q_result.result = Direct2dCoulomb::build_gram_matrix(basis, points, ucell.omega, lz_bohr, alpha);
        write_q(q_result);
        if (mpi_rank == 0)
        {
            std::cout << "Direct mixed-Fourier Coulomb: iq=" << q_result.iq
                      << " naux=" << q_result.result.matrix.dimension
                      << " ecut_ry=" << ecut_ry << " kz_order=" << kz_order
                      << " hermitian_residual=" << q_result.result.hermitian_residual
                      << std::endl;
        }
    }

    Direct2dCoulomb::MethodMetadata metadata;
    metadata.method = "direct_mixed_fourier";
    metadata.ecut_ry = ecut_ry;
    metadata.kz_order = kz_order;
    metadata.gamma_order = gamma_order;
    metadata.nq = nq;
    metadata.naux = basis.size();
    return metadata;
}

#endif
