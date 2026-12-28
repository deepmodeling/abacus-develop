#ifdef __CUDA
#include "exx_lri_interface.h"
#include "ri_rs/frozen_density.h"
#include "ri_rs/gamma_exchange.h"
#include "ri_rs/virtual_residual.h"
#include "source_lcao/lcao_domain.h"
#include "source_lcao/module_ri/ri_2d_comm.h"
#include "source_base/tool_quit.h"
#include "source_io/module_dm/write_dmr.h"
#include "source_io/module_parameter/input_parameter.h"
#include <cufft.h>
#include <fstream>
#include <iostream>

namespace rirs
{
namespace bands
{
namespace
{
// Use the charge cutoff for pair densities. Allow a reciprocal-cell shift
// in either direction, then round up to an even 2,3,5-smooth FFT size.
int pair_side(const Geometry& g, double cutoff)
{
    double longest = 0.;
    for (int j = 0; j < 3; ++j)
    {
        Point axis;
        axis[j] = 1.;
        const double length = (axis * g.lattice).norm();
        longest = std::max(longest, length);
    }
    const double half = cutoff * longest / (2 * M_PI);
    if (!(half > 0.) || half > std::cbrt(double(std::numeric_limits<int>::max())) / 2)
        throw std::invalid_argument("RI-RS pair mesh exceeds FFT dimensions");
    for (int n = 2 * (int(half) + 2); ; n += 2)
    {
        int factor = n;
        for (int radix : {2, 3, 5})
            while (factor % radix == 0) factor /= radix;
        if (factor == 1) return n;
    }
}

// Cell-periodic part of the Bloch sum. Keep the image phase until after
// summation to support arbitrary target k, including a line segment.
Matrix periodic_aos(const Geometry& g, const Kernel::Basis& basis, const PairMesh& mesh, const Point& k)
{
    const int m = g.ao.back();
    const int n = mesh.length;
    Matrix x(size_t(n)*m);
    std::vector<Complex> phase;
    for (const Image& image : g.images) phase.push_back(Mesh::phase(k, image.second));
    const ImageCells cells(g.centers, g.grid_radius);
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < n; ++j)
    {
        const Point f = mesh.fractional(j);
        const Point p = f * g.lattice;
        const Complex periodic = std::polar(1., -2*M_PI*(f*k));
        const std::vector<size_t> near = cells.within(g.centers, p, g.grid_radius);
        Row phi;
        for (size_t i : near)
        {
            const int a = g.images[i].first;
            const Point delta = p - g.centers[i];
            if (delta.norm() >= g.ao_radius[g.type[a]]) continue;
            const int width = g.width(a);
            phi.assign(width, 0.);
            evaluate(basis[g.type[a]], delta, phi.data(), 1);
            const Complex factor = periodic * phase[i];
            for (int mu = 0; mu < width; ++mu) x[j + size_t(n)*(g.ao[a]+mu)] += factor * phi[mu];
        }
    }
    return x;
}

cuDoubleComplex* device(DeviceBuffer<Complex>& buffer)
{
    return reinterpret_cast<cuDoubleComplex*>(buffer.data);
}

void require_blas(cublasStatus_t status)
{
    if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("RI-RS frozen pair contraction");
}

// Reuse B+'s screened Fourier weights. With the entire AO pair density
// on the mesh the projected and residual terms form one Coulomb norm.
struct PairExchange
{
    BlasHandle blas;
    cufftHandle fft;
    DeviceBuffer<Complex> pair;
    DeviceBuffer<Complex> field;
    DeviceBuffer<Complex> occupation;
    DeviceBuffer<Complex> coefficients;
    DeviceBuffer<Complex> h;
    int m;
    int n;

    PairExchange(int orbitals, int side, int points) : m(orbitals), n(points)
    {
        pair.reserve(size_t(n)*m);
        occupation.reserve(n);
        h.zero(size_t(m)*m);
        int dims[] = {side, side, side};
        if (cufftPlanMany(&fft, 3, dims, nullptr, 1, n, nullptr, 1, n, CUFFT_Z2Z, m) != CUFFT_SUCCESS)
            throw std::runtime_error("RI-RS frozen pair FFT plan");
    }

    PairExchange(const PairExchange&) = delete;
    PairExchange& operator=(const PairExchange&) = delete;
    ~PairExchange() { cufftDestroy(fft); }

    void contract(DeviceBuffer<Complex>& source, DeviceBuffer<Complex>& target, const Matrix& c,
                  const PairMesh& mesh, const Parallel::ParaWorld& world)
    {
        Matrix weights(n);
        for (size_t j = 0; j < mesh.indices.size(); ++j) weights[mesh.indices[j]] = mesh.weights[j];
        field.load(weights);
        coefficients.load(c);
        const cuDoubleComplex one = make_cuDoubleComplex(1., 0.);
        const cuDoubleComplex zero = make_cuDoubleComplex(0., 0.);
        const double ry = -2.; // Exchange sign and Hartree to Ry.
        const double accumulate = 1.;
        for (size_t i = world.rank(); i < c.size()/m; i += world.size())
        {
            // source and coefficients are conjugated so the product is u_i^* u_mu.
            const cuDoubleComplex* column = device(coefficients) + i*m;
            require_blas(cublasZgemv(blas.handle, CUBLAS_OP_N, n, m, &one, device(source), n,
                                     column, 1, &zero, device(occupation), 1));
            require_blas(cublasZdgmm(blas.handle, CUBLAS_SIDE_LEFT, n, m, device(target), n,
                                     device(occupation), 1, device(pair), n));
            if (cufftExecZ2Z(fft, device(pair), device(pair), CUFFT_FORWARD) != CUFFT_SUCCESS)
                throw std::runtime_error("RI-RS frozen pair FFT");
            require_blas(cublasZdgmm(blas.handle, CUBLAS_SIDE_LEFT, n, m, device(pair), n,
                                     device(field), 1, device(pair), n));
            require_blas(cublasZherk(blas.handle, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C, m, n, &ry,
                                     device(pair), n, &accumulate, device(h), m));
        }
    }
};

struct Source
{
    Point k;
    Matrix factor;
};

Matrix frozen_block(const Geometry& g, const Kernel::Basis& basis, double cutoff, double omega,
                    const Point& target, const std::vector<Source>& occupied, const Parallel::ParaWorld& world)
{
    const int m = g.ao.back();
    Matrix hk(size_t(m)*m);
    const int side = pair_side(g, cutoff);
    const size_t plane = checked_product(side, side);
    const size_t points = checked_product(plane, side);
    const int n = dimension(points);
    PairExchange exchange(m, side, n);
    DeviceBuffer<Complex> x;
    DeviceBuffer<Complex> y;
    for (const Source& source : occupied)
    {
        PairMesh mesh;
        mesh.side = side;
        mesh.cutoff = cutoff;
        Point shift = target - source.k;
        for (int j = 0; j < 3; ++j) shift[j] = std::remainder(shift[j], 1.);
        mesh.prepare_weights(g, shift, omega, false);
        // Use equivalent target coordinates to keep q in the first reciprocal cell.
        const Point k = source.k + shift;
        Matrix orbitals = periodic_aos(g, basis, mesh, source.k);
        if (shift.norm2() == 0.) y.load(orbitals);
        else y.load(periodic_aos(g, basis, mesh, k));
        for (Complex& v : orbitals) v = std::conj(v);
        x.load(orbitals);
        exchange.contract(x, y, source.factor, mesh, world);
    }
    distributed::download(hk.data(), exchange.h.data, hk.size());
    return hk;
}
} // namespace
} // namespace bands
} // namespace rirs

template<class T, class Tdata>
std::vector<std::vector<T>> Exx_LRI_Interface<T,Tdata>::frozen_exchange(
    const std::vector<hamilt::HContainer<double>*>& dm, const UnitCell& cell, const Parallel_Orbitals& pv,
    const Input_para& input, const std::string& directory, std::ostream& log) const
{
    using namespace rirs;
    using namespace rirs::bands;
    try
    {
        Exx_LRI<Tdata>& ex = *exx_ptr;
        const K_Vectors& kv = *ex.p_kv;
        const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("rirs", ex.mpi_comm);
        const RirsConfig options(input.exx_rirs);
        check_exchange(input, ex.exx_objs.size(), false);
        const double omega = screening(ex.coulomb_settings);
        if (!(omega > 0.)) throw std::invalid_argument("RI-RS frozen exchange requires screened HSE");
        const double cutoff = std::sqrt(input.ecutrho);
        const std::string filename = directory + "KPT.info";
        std::string text;
        local_projection(world, [&]() {
            if (world.rank()) return;
            std::ifstream file(filename);
            if (!file) throw std::runtime_error("Cannot read SCF mesh from " + filename);
            text.assign(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
            std::cout << " Read SCF mesh from " << filename << std::endl;
            log << " Read SCF mesh from " << filename << std::endl;
        });
        Parallel::bcast_string(text, world);
        std::istringstream stream(text);
        const Mesh mesh = ground_mesh(stream);
        const Kernel::Basis& bare = ex.exx_objs.begin()->second.cv.raw_basis(false);
        const Geometry g(cell, ex.exx_objs.begin()->second.cv, ex.lcaos, bare, 0.);
        const int m = g.ao.back();
        const int nk = kv.get_nks();
        const int side = pair_side(g, cutoff);
        if (!world.rank())
            log << " RI-RS frozen HSE from " << mesh.count << " SCF k points, " << nk << " target k points, "
                << m << " orbitals, " << input.nbands << " bands, pair FFT side " << side << std::endl;
        const std::vector<linear::SpinBlocks> ds =
            RI_2D_Comm::dm_container_to_Ds<double, double>(dm, cell, pv, input.nspin);
        std::vector<std::vector<T>> local(nk);
        for (int spin = 0; spin < input.nspin; ++spin)
        {
            std::vector<Source> occupied;
            for (const Point& q : mesh.transfers)
            {
                const Point k = mesh.origin + q;
                Matrix d = density_at(ds[spin], g.ao, mesh, k);
                sum_matrix(d.data(), d.size(), ex.mpi_comm);
                Source source;
                source.k = k;
                const double entry_error = mesh.count * ModuleIO::dmr_csr_threshold;
                source.factor = occupied_factor(std::move(d), m, entry_error);
                for (Complex& v : source.factor) v = std::conj(v);
                occupied.push_back(std::move(source));
            }
            for (int ik = 0; ik < nk; ++ik)
            {
                if (kv.isk[ik] != spin) continue;
                Matrix hk;
                local_projection(world, [&]() {
                    hk = frozen_block(g, ex.lcaos, cutoff, omega, kv.kvec_d[ik], occupied, world);
                });
                sum_matrix(hk.data(), hk.size(), ex.mpi_comm);
                local[ik].resize(pv.para_2d().size());
                const double alpha = info_global.hybrid_alpha / mesh.count;
                for (int j = 0; j < m; ++j)
                {
                    if (pv.para_2d().icloc(j) < 0) continue;
                    for (int i = 0; i < m; ++i)
                    {
                        if (pv.para_2d().irloc(i) < 0) continue;
                        const Complex element = i <= j ? hk[i+size_t(m)*j] : std::conj(hk[j+size_t(m)*i]);
                        const T value = alpha * RI::Global_Func::convert<T>(element);
                        LCAO_domain::set_mat2d(i, j, value, pv, local[ik].data());
                    }
                }
            }
        }
        return local;
    }
    catch (const std::exception& error)
    {
        ModuleBase::WARNING_QUIT("RI-RS frozen exchange", error.what());
        return {};
    }
}

using C = std::complex<double>;
using Containers = std::vector<hamilt::HContainer<double>*>;
template std::vector<std::vector<double>> Exx_LRI_Interface<double, double>::frozen_exchange(
    const Containers&, const UnitCell&, const Parallel_Orbitals&, const Input_para&, const std::string&, std::ostream&) const;
template std::vector<std::vector<double>> Exx_LRI_Interface<double, C>::frozen_exchange(
    const Containers&, const UnitCell&, const Parallel_Orbitals&, const Input_para&, const std::string&, std::ostream&) const;
template std::vector<std::vector<C>> Exx_LRI_Interface<C, double>::frozen_exchange(
    const Containers&, const UnitCell&, const Parallel_Orbitals&, const Input_para&, const std::string&, std::ostream&) const;
template std::vector<std::vector<C>> Exx_LRI_Interface<C, C>::frozen_exchange(
    const Containers&, const UnitCell&, const Parallel_Orbitals&, const Input_para&, const std::string&, std::ostream&) const;
#endif
