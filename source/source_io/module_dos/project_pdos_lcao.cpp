#include "project_pdos_lcao.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/module_parallel/para_mpi_func.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
double conjugate(double value) { return value; }
std::complex<double> conjugate(std::complex<double> value) { return std::conj(value); }
template <typename T> T scalar(std::complex<double> value);
template <> double scalar<double>(std::complex<double> value) { return value.real(); }
template <> std::complex<double> scalar<std::complex<double>>(std::complex<double> value) { return value; }

#ifdef __MPI
void distributed_gemv(int n, const double* s, const double* c, double* b,
                      int band, const int* descriptor)
{
    const char transpose = 'T';
    const int one = 1;
    const double alpha = 1.0;
    const double beta = 0.0;
    pdgemv_(&transpose, &n, &n, &alpha, s, &one, &one, descriptor,
        c, &one, &band, descriptor, &one, &beta, b, &one, &band, descriptor, &one);
}

void distributed_gemv(int n, const std::complex<double>* s, const std::complex<double>* c,
                      std::complex<double>* b, int band, const int* descriptor)
{
    const char transpose = 'T';
    const int one = 1;
    const std::complex<double> alpha(1.0, 0.0);
    const std::complex<double> beta(0.0, 0.0);
    pzgemv_(&transpose, &n, &n, reinterpret_cast<const double*>(&alpha), s, &one, &one, descriptor,
        c, &one, &band, descriptor, &one, reinterpret_cast<const double*>(&beta), b, &one, &band, descriptor, &one);
}
#endif

// Only Löwdin needs a dense matrix. Ordinary Mulliken and Direct retain
// distributed S and wavefunctions and do not diagonalize or gather them.
template <typename T>
std::vector<T> lowdin_matrix(const T* sk, const Parallel_Blkcyclic& layout, int n)
{
    const size_t count = static_cast<size_t>(n) * n;
    if (count > static_cast<size_t>(std::numeric_limits<int>::max() / 2))
    {
        throw std::runtime_error("LCAO Lowdin overlap matrix is too large.");
    }
    std::vector<std::complex<double>> dense(count, 0.0);
    for (int j = 0; j < layout.ncloc(); ++j)
    {
        for (int i = 0; i < layout.nrloc(); ++i)
        {
            dense[layout.irglb(i) + n * layout.icglb(j)] = sk[i + layout.nrloc() * j];
        }
    }
#ifdef __MPI
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("pdos_matrix", layout.comm());
#else
    const Parallel::ParaWorld world = Parallel::ParaWorld::serial("pdos_matrix");
#endif
    const int doubles = 2 * count;
    Parallel::reduce_all(reinterpret_cast<double*>(dense.data()), doubles, world);
    const std::vector<std::complex<double>> root = ModuleBase::overlap_power(dense, n, 0.5);
    std::vector<T> local(layout.size());
    for (int j = 0; j < layout.ncloc(); ++j)
    {
        for (int i = 0; i < layout.nrloc(); ++i)
        {
            const std::complex<double> value = root[layout.irglb(i) + n * layout.icglb(j)];
            // S is real in the Gamma path; its Hermitian square root is real too.
            local[i + layout.nrloc() * j] = scalar<T>(value);
        }
    }
    return local;
}
}

namespace ModuleIO
{
template <typename T>
std::vector<double> project_pdos_lcao(const T* sk, const std::vector<T>& wavefunctions,
    const Parallel_Blkcyclic& layout, int nbands, ModuleBase::PdosMethod method)
{
    const int nlocal = layout.nrglb();
    if (nlocal <= 0 || nbands <= 0 || nbands > layout.ncglb()
        || wavefunctions.size() > layout.size())
    {
        throw std::invalid_argument("Invalid LCAO projection dimensions.");
    }
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int io = 0; io < nlocal; ++io)
        {
            if (layout.in_this_processor(io, ib))
            {
                const size_t index = layout.irloc(io) + layout.nrloc() * layout.icloc(ib);
                if (index >= wavefunctions.size())
                {
                    throw std::invalid_argument("LCAO wavefunction buffer is too small.");
                }
            }
        }
    }
    std::vector<T> projected(layout.size());
    std::vector<double> weights(layout.size(), 0.0);
    const T* matrix = sk;
    std::vector<T> root;
    std::vector<double> norms(nlocal, 1.0);
    if (method == ModuleBase::PdosMethod::Direct)
    {
        std::fill(norms.begin(), norms.end(), 0.0);
        for (int i = 0; i < nlocal; ++i)
        {
            if (layout.in_this_processor(i, i))
            {
                const int index = layout.irloc(i) + layout.nrloc() * layout.icloc(i);
                norms[i] = std::real(sk[index]);
            }
        }
#ifdef __MPI
        const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("pdos_matrix", layout.comm());
#else
        const Parallel::ParaWorld world = Parallel::ParaWorld::serial("pdos_matrix");
#endif
        Parallel::reduce_all(norms.data(), nlocal, world);
        for (double norm : norms)
        {
            if (!(norm > 0.0) || !std::isfinite(norm))
            {
                throw std::runtime_error("Invalid LCAO orbital norm.");
            }
        }
    }
    else if (method == ModuleBase::PdosMethod::Lowdin)
    {
        root = lowdin_matrix(sk, layout, nlocal);
        matrix = root.data();
    }
    std::vector<T> coefficients = wavefunctions;
    for (size_t i = 0; i < coefficients.size(); ++i)
    {
        coefficients[i] = conjugate(wavefunctions[i]);
    }
    for (int ib = 0; ib < nbands; ++ib)
    {
#ifdef __MPI
        const int band = ib + 1;
        distributed_gemv(nlocal, matrix, coefficients.data(), projected.data(), band, layout.desc());
#else
        const T one = 1.0;
        const T zero = 0.0;
        const T* column = coefficients.data() + static_cast<size_t>(ib) * nlocal;
        T* output = projected.data() + static_cast<size_t>(ib) * nlocal;
        BlasConnector::gemv('T', nlocal, nlocal, one, matrix, nlocal,
                            column, 1, zero, output, 1);
#endif
        for (int io = 0; io < nlocal; ++io)
        {
            if (!layout.in_this_processor(io, ib)) { continue; }
            const int index = layout.irloc(io) + layout.nrloc() * layout.icloc(ib);
            const T overlap = conjugate(projected[index]);
            const T coefficient = conjugate(coefficients[index]);
            const double weight = ModuleBase::orbital_projection_weight(overlap, coefficient, norms[io], method);
            weights[index] = weight;
        }
    }
    return weights;
}

template std::vector<double> project_pdos_lcao(const double*, const std::vector<double>&,
    const Parallel_Blkcyclic&, int, ModuleBase::PdosMethod);
template std::vector<double> project_pdos_lcao(const std::complex<double>*,
    const std::vector<std::complex<double>>&, const Parallel_Blkcyclic&, int, ModuleBase::PdosMethod);
}
