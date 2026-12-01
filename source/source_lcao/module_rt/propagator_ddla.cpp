#include "propagator.h"

#include "source_base/block_cyclic_distribution.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"

#include <ddla/ddla.h>
#endif

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <fstream>
#include <memory>
#include <vector>

namespace module_rt
{
#ifdef __MPI
namespace
{
using Complex = std::complex<double>;
using ModuleBase::ddla_linalg::ResidentLU;
using ModuleBase::ddla_linalg::ResidentMatrix;

// matrix(i, i) += 1 in the memory of the matrix's LibDDLA handle.
void add_identity(ResidentMatrix<Complex>& matrix)
{
#ifdef __DDLA
    const Complex one(1.0, 0.0);
    ddla::pdam(matrix.context()->handle(), one, matrix.data(), matrix.desc(), matrix.desc()[2]);
#else
    (void)matrix;
    ModuleBase::WARNING_QUIT("Propagator::compute_propagator_resident", "ABACUS is built without LibDDLA support!");
#endif
}

// result = 1 + X + X^2/2 + X^3/6 + X^4/24 with S X = coefficient * H. The
// powers and the sum stay in the backend; x, power_a and power_b are work
// matrices of the same layout. ETRS reuses the overlap factorization and the
// work matrices for its two half-step exponentials.
void resident_taylor(const ResidentLU<Complex>& overlap_lu,
                     const ResidentMatrix<Complex>& hamiltonian,
                     const Complex& coefficient,
                     ResidentMatrix<Complex>& x,
                     ResidentMatrix<Complex>& power_a,
                     ResidentMatrix<Complex>& power_b,
                     ResidentMatrix<Complex>& result)
{
    const int n = result.desc()[2];
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    const Complex half(0.5, 0.0);
    const Complex sixth(1.0 / 6.0, 0.0);
    const Complex twenty_fourth(1.0 / 24.0, 0.0);
    ModuleBase::ddla_linalg::geadd('N', n, n, coefficient, hamiltonian, zero, x);
    overlap_lu.solve('L', n, x);
    ModuleBase::ddla_linalg::geadd('N', n, n, one, x, zero, result);
    add_identity(result);
    ModuleBase::ddla_linalg::gemm('N', 'N', n, n, n, one, x, x, zero, power_a);
    ModuleBase::ddla_linalg::geadd('N', n, n, half, power_a, one, result);
    ModuleBase::ddla_linalg::gemm('N', 'N', n, n, n, one, x, power_a, zero, power_b);
    ModuleBase::ddla_linalg::geadd('N', n, n, sixth, power_b, one, result);
    ModuleBase::ddla_linalg::gemm('N', 'N', n, n, n, one, x, power_b, zero, power_a);
    ModuleBase::ddla_linalg::geadd('N', n, n, twenty_fourth, power_a, one, result);
}
} // namespace

void Propagator::compute_propagator_resident(const ResidentMatrix<Complex>& overlap,
                                             const ResidentMatrix<Complex>& hamiltonian,
                                             const ResidentMatrix<Complex>* previous_hamiltonian,
                                             ResidentMatrix<Complex>& U_operator) const
{
    ModuleBase::timer::start("Propagator", "compute_propagator_resident");
    const ModuleBase::DdlaContext* context = U_operator.context();
    const int* desc = U_operator.desc();
    const int n = desc[2];
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    if (ptype == 0)
    {
        // U = (S + i*dt/4*H)^{-1} (S - i*dt/4*H)
        const Complex minus_coef(0.0, -0.25 * this->dt);
        const Complex plus_coef(0.0, 0.25 * this->dt);
        ResidentMatrix<Complex> denominator(context, desc);
        ModuleBase::ddla_linalg::geadd('N', n, n, one, overlap, zero, U_operator);
        ModuleBase::ddla_linalg::geadd('N', n, n, minus_coef, hamiltonian, one, U_operator);
        ModuleBase::ddla_linalg::geadd('N', n, n, one, overlap, zero, denominator);
        ModuleBase::ddla_linalg::geadd('N', n, n, plus_coef, hamiltonian, one, denominator);
        const ResidentLU<Complex> denominator_lu(denominator);
        if (denominator_lu.info() != 0)
        {
            ModuleBase::WARNING_QUIT("Propagator::compute_propagator_resident", "Singular CN2 denominator");
        }
        denominator_lu.solve('L', n, U_operator);
    }
    else if (ptype == 1 || ptype == 2)
    {
        ResidentMatrix<Complex> factor(context, desc);
        ModuleBase::ddla_linalg::geadd('N', n, n, one, overlap, zero, factor);
        const ResidentLU<Complex> overlap_lu(factor);
        if (overlap_lu.info() != 0)
        {
            ModuleBase::WARNING_QUIT("Propagator::compute_propagator_resident", "Singular overlap matrix");
        }
        ResidentMatrix<Complex> x(context, desc);
        ResidentMatrix<Complex> power_a(context, desc);
        ResidentMatrix<Complex> power_b(context, desc);
        if (ptype == 1)
        {
            const Complex coefficient(0.0, -0.5 * this->dt);
            resident_taylor(overlap_lu, hamiltonian, coefficient, x, power_a, power_b, U_operator);
        }
        else
        {
            if (previous_hamiltonian == nullptr)
            {
                ModuleBase::WARNING_QUIT("Propagator::compute_propagator_resident", "ETRS needs H(t)");
            }
            // U = exp(-i*dt/2*H(t+dt)) exp(-i*dt/2*H(t)), each to fourth order
            const Complex coefficient(0.0, -0.25 * this->dt);
            ResidentMatrix<Complex> first(context, desc);
            ResidentMatrix<Complex> second(context, desc);
            resident_taylor(overlap_lu, hamiltonian, coefficient, x, power_a, power_b, first);
            resident_taylor(overlap_lu, *previous_hamiltonian, coefficient, x, power_a, power_b, second);
            ModuleBase::ddla_linalg::gemm('N', 'N', n, n, n, one, first, second, zero, U_operator);
        }
    }
    else
    {
        ModuleBase::WARNING_QUIT("Propagator::compute_propagator_resident", "Method of RT-TDDFT propagator is wrong!");
    }
    ModuleBase::timer::end("Propagator", "compute_propagator_resident");
}

void Propagator::compute_propagator_ddla(const int nlocal,
                                         const std::complex<double>* Stmp,
                                         const std::complex<double>* Htmp,
                                         const std::complex<double>* H_laststep,
                                         std::complex<double>* U_operator,
                                         const ModuleBase::DdlaContext& ddla,
                                         std::ofstream& ofs_running,
                                         const int print_matrix) const
{
    // Diagnostic printing consumes the existing host intermediates explicitly.
    // The normal numerical region uploads S and H once and reads U back once.
    if (print_matrix == 0)
    {
        const int* desc = this->ParaV->para_2d().desc();
        const ResidentMatrix<Complex> overlap(&ddla, Stmp, desc);
        const ResidentMatrix<Complex> hamiltonian(&ddla, Htmp, desc);
        std::unique_ptr<ResidentMatrix<Complex>> previous;
        if (ptype == 2)
        {
            previous.reset(new ResidentMatrix<Complex>(&ddla, H_laststep, desc));
        }
        ResidentMatrix<Complex> result(&ddla, desc);
        compute_propagator_resident(overlap, hamiltonian, previous.get(), result);
        result.copy_to_host(U_operator);
        return;
    }
    const int taylor_tag = 1;
    switch (ptype)
    {
    case 0:
        compute_propagator_cn2_ddla(nlocal, Stmp, Htmp, U_operator, ddla, ofs_running, print_matrix);
        break;
    case 1:
        compute_propagator_taylor(nlocal, Stmp, Htmp, U_operator, ofs_running, print_matrix, taylor_tag, &ddla);
        break;
    case 2:
        compute_propagator_etrs(nlocal, Stmp, Htmp, H_laststep, U_operator, ofs_running, print_matrix, &ddla);
        break;
    default:
        ModuleBase::WARNING_QUIT("Propagator::compute_propagator_ddla", "Method of RT-TDDFT propagator is wrong!");
        break;
    }
}

void Propagator::compute_propagator_cn2_ddla(const int nlocal,
                                             const std::complex<double>* Stmp,
                                             const std::complex<double>* Htmp,
                                             std::complex<double>* U_operator,
                                             const ModuleBase::DdlaContext& ddla,
                                             std::ofstream& ofs_running,
                                             const int print_matrix) const
{
    ModuleBase::timer::start("Propagator", "compute_propagator_cn2_ddla");

    const BlockCyclicDistribution& dist = this->ParaV->para_2d();
    const int* desc = dist.desc();
    using ModuleBase::ddla_linalg::ResidentMatrix;
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    const std::complex<double> minus_coef(0.0, -0.25 * this->dt);
    const std::complex<double> plus_coef(0.0, 0.25 * this->dt);
    const ResidentMatrix<std::complex<double>> overlap(&ddla, Stmp, desc);
    const ResidentMatrix<std::complex<double>> hamiltonian(&ddla, Htmp, desc);
    ResidentMatrix<std::complex<double>> denominator(&ddla, desc);
    ResidentMatrix<std::complex<double>> numerator(&ddla, U_operator, desc, false);
    ModuleBase::ddla_linalg::geadd('N', nlocal, nlocal, one, overlap, zero, numerator);
    ModuleBase::ddla_linalg::geadd('N', nlocal, nlocal, minus_coef, hamiltonian, one, numerator);
    ModuleBase::ddla_linalg::geadd('N', nlocal, nlocal, one, overlap, zero, denominator);
    ModuleBase::ddla_linalg::geadd('N', nlocal, nlocal, plus_coef, hamiltonian, one, denominator);
    const int info = ModuleBase::ddla_linalg::gesv(nlocal, nlocal, denominator, numerator);
    if (info != 0)
    {
        ModuleBase::WARNING_QUIT("Propagator::compute_propagator_cn2_ddla", "Singular CN2 denominator");
    }
    numerator.copy_to_host(U_operator);

    if (print_matrix)
    {
        ofs_running << " U operator (LibDDLA):" << std::endl;
        for (int i = 0; i < dist.nrloc(); i++)
        {
            const int in = i * dist.ncloc();
            for (int j = 0; j < dist.ncloc(); j++)
            {
                double aa = U_operator[in + j].real();
                double bb = U_operator[in + j].imag();
                if (std::abs(aa) < 1e-8)
                {
                    aa = 0.0;
                }
                if (std::abs(bb) < 1e-8)
                {
                    bb = 0.0;
                }
                ofs_running << aa << "+" << bb << "i ";
            }
            ofs_running << std::endl;
        }
    }

    ModuleBase::timer::end("Propagator", "compute_propagator_cn2_ddla");
}
#endif // __MPI
} // namespace module_rt
