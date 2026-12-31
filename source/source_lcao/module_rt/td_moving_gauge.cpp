#include "source_lcao/module_rt/td_moving_gauge.h"

#include "source_base/module_external/scalapack_connector.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_io/module_parameter/input_parameter.h"
#include "td_folding.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <string>

namespace module_rt
{

namespace
{

// The propagation and force derivatives use the same translation phase as S(k).
void fold_derivative(const hamilt::HContainer<double> &derivative,
                     std::complex<double> *output,
                     const ModuleBase::Vector3<double> &kvec_d,
                     const int ld,
                     const HybridPhaseMap *hybrid)
{
    if (hybrid != nullptr)
    {
        folding_HR_td(derivative, output, kvec_d, *hybrid, ld, 1);
    }
    else
    {
        hamilt::folding_HR(derivative, output, kvec_d, ld, 1);
    }
}

} // namespace

std::unique_ptr<TD_MovingGauge> TD_MovingGauge::create(const Input_para &inp,
                                                       const TD_OverlapGrad &dsr,
                                                       const bool use_tensor)
{
    // With one MD frame the ions stay fixed, even if STRU supplies velocities.
    if (inp.td_moving_gauge == 0 || inp.mdp.md_nstep == 1)
    {
        return nullptr;
    }
#ifdef __MPI
    if (inp.nspin != 1 || use_tensor)
    {
        ModuleBase::WARNING_QUIT("TD_MovingGauge::create", "Moving basis propagation requires CPU and nspin=1.");
    }
    const bool include_force = inp.td_moving_gauge == 2 && inp.cal_force;
    return std::unique_ptr<TD_MovingGauge>(new TD_MovingGauge(dsr, include_force));
#else
    ModuleBase::WARNING_QUIT("TD_MovingGauge::create", "Moving basis propagation requires MPI.");
#endif
}

TD_OverlapGrad::Components *TD_MovingGauge::prepare(const BasisFlattenedIndexing &basis,
                                                    const Parallel_Blkcyclic &layout)
{
    column_atom_.resize(layout.ncloc());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int global_col = layout.icglb(col);
        column_atom_[col] = basis.atom_of(global_col);
    }
    cr_ = {};
    return include_force_ ? &cr_ : nullptr;
}

void TD_MovingGauge::fold_connection(const UnitCell &ucell,
                                     const ModuleBase::Vector3<double> &kvec_d,
                                     const HybridPhaseMap *hybrid,
                                     const std::size_t size,
                                     const int ld,
                                     FoldedGradients &gradients,
                                     std::complex<double> *P_k) const
{
    for (int dir = 0; dir < 3; ++dir)
    {
        gradients[dir].assign(size, std::complex<double>{});
        fold_derivative(dsr_.gradient(dir), gradients[dir].data(), kvec_d, ld, hybrid);
    }
    // P_Ry = -2i B. The ket velocity weights all rows of its column.
    for (std::size_t col = 0; col < column_atom_.size(); ++col)
    {
        const int iat = column_atom_[col];
        const ModuleBase::Vector3<double> &v = ucell.atoms[ucell.iat2it[iat]].vel[ucell.iat2ia[iat]];
        const std::complex<double> vx(0.0, -2.0 * v.x);
        const std::complex<double> vy(0.0, -2.0 * v.y);
        const std::complex<double> vz(0.0, -2.0 * v.z);
        for (int row = 0; row < ld; ++row)
        {
            const std::size_t i = col * ld + row;
            P_k[i] += vx * gradients[0][i] + vy * gradients[1][i] + vz * gradients[2][i];
        }
    }
}

void TD_MovingGauge::get_P_k(
    const UnitCell *ucell,
    const ModuleBase::Vector3<double> &kvec_d,
    std::complex<double> *P_k,
    std::size_t matrix_size,
    int hk_ld,
    const HybridPhaseMap *hybrid) const
{
    FoldedGradients gradients;
    fold_connection(*ucell, kvec_d, hybrid, matrix_size, hk_ld, gradients, P_k);
}

void TD_MovingGauge::add_force_k(
    const UnitCell &ucell,
    const ModuleBase::Vector3<double> &kvec_d,
    const Parallel_Blkcyclic &layout,
    const std::complex<double> *overlap,
    const std::complex<double> *dmk,
    const HybridPhaseMap *hybrid,
    ModuleBase::matrix &force) const
{
#ifdef __MPI
    using Complex = std::complex<double>;
    if (!cr_[0])
    {
        ModuleBase::WARNING_QUIT("TD_MovingGauge::add_force_k", "Missing moving-basis force derivatives.");
    }
    const int n = layout.nrglb();
    const int ld = layout.nrloc();
    const int *desc = layout.desc();
    const std::size_t size = layout.size();
    std::vector<Complex> s(overlap, overlap + size);
    std::vector<Complex> q(size);
    FoldedGradients gradients;
    fold_connection(ucell, kvec_d, hybrid, size, ld, gradients, q.data());
    // P_Ry = -2i B. Solve S Q = B once for all force components.
    for (Complex &value : q)
    {
        value *= Complex(0.0, 0.5);
    }
    std::vector<int> ipiv(ld + layout.nb());
    int info = 0;
    ScalapackConnector::gesv(n, n, s.data(), 1, 1, desc, ipiv.data(), q.data(), 1, 1, desc, &info);
    if (info != 0)
    {
        const std::string message = "Moving-basis overlap solve failed, PZGESV info=" + std::to_string(info);
        ModuleBase::WARNING_QUIT("TD_MovingGauge::add_force_k", message);
    }

    // DMK is P = C W C^H in AO order. Form Q P once for all BB contractions.
    std::vector<Complex> q_rho(size);
    ScalapackConnector::gemm('N', 'N', n, n, n, 1.0, q.data(), 1, 1, desc, dmk, 1, 1, desc,
                             0.0, q_rho.data(), 1, 1, desc);
    // Reuse the solve workspace for C. The BB trace needs the same folded
    // gradient as propagation. Only columns belonging to atom I enter F_I.
    std::vector<Complex> &c = s;
    for (int dir = 0; dir < 3; ++dir)
    {
        std::fill(c.begin(), c.end(), Complex{});
        fold_derivative(*cr_[dir], c.data(), kvec_d, ld, hybrid);
        for (std::size_t col = 0; col < column_atom_.size(); ++col)
        {
            const int iat = column_atom_[col];
            Complex bb{};
            Complex cc{};
            for (int row = 0; row < ld; ++row)
            {
                const std::size_t i = col * ld + row;
                bb += std::conj(gradients[dir][i]) * q_rho[i];
                // Tr(P C_I) needs P(col,row) = conj(P(row,col)) for Hermitian P.
                cc += std::conj(dmk[i]) * c[i];
            }
            // Twice the imaginary part for each antisymmetric pair, then Ha -> Ry.
            force(iat, dir) += 4.0 * (bb.imag() + cc.imag());
        }
    }
#endif
}

} // namespace module_rt
