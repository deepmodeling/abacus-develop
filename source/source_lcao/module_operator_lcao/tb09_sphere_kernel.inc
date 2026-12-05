// Include this file in the existing anonymous namespace, under __LIBXC, in
// place of the old add_sphere_xc definition. Do not compile it separately.
// Required includes OUTSIDE the namespace:
//   "source_base/module_external/blas_connector.h"
//   <algorithm>, <cmath>, <cstddef>, <limits>, <stdexcept>, <vector>
//   <xc.h>, <xc_funcs.h>
// Sphere, Vec, and ModuleBase::e2 must already be declared.

// The smooth grid and both one-center representations use the same total-density integrand.
double sphere_gradient_integral(const Sphere& sphere, const std::vector<double>& total_occupation, int np)
{
    constexpr int block_size = 128;
    std::vector<double> projected(block_size * np);
    double integral = 0.0;
    for (std::size_t first = 0; first < sphere.core.size(); first += block_size)
    {
        const int count = std::min<std::size_t>(block_size, sphere.core.size() - first);
        const double* phi = sphere.phi.data() + first * np;
        multiply('N', 'T', count, np, np, phi, np, total_occupation.data(), np, 0.0, projected.data());
        for (int i = 0; i < count; ++i)
        {
            const auto& core = sphere.core[first + i];
            double density = core.rho;
            Vec gradient = core.grad;
            for (int p = 0; p < np; ++p)
            {
                const int k = i * np + p;
                density += phi[k] * projected[k];
                gradient += sphere.grad[(first + i) * np + p] * (2.0 * projected[k]);
            }
            integral += core.weight * XC_Functional_Libxc::tb09_gradient_ratio(density, gradient.norm2());
        }
    }
    return integral;
}

class Tb09SphereFunctional
{
public:
    Tb09SphereFunctional() : function_{}, initialized_(false) {}

    ~Tb09SphereFunctional()
    {
        if (initialized_)
        {
            xc_func_end(&function_);
        }
    }

    Tb09SphereFunctional(const Tb09SphereFunctional&) = delete;
    Tb09SphereFunctional& operator=(const Tb09SphereFunctional&) = delete;

    void initialize(int functional, const char* message, int polarization = XC_UNPOLARIZED)
    {
        if (xc_func_init(&function_, functional, polarization) != 0)
        {
            throw std::runtime_error(message);
        }
        initialized_ = true;
    }

    xc_func_type* get() { return &function_; }

private:
    xc_func_type function_;
    bool initialized_;
};

struct Tb09SphereWorkspace
{
    Tb09SphereFunctional exchange;
    Tb09SphereFunctional correlation;
    Tb09SphereFunctional pbe_exchange;
    Tb09SphereFunctional pbe_correlation;
    std::vector<double> packed;
    std::vector<double> projected;
    std::vector<double> weighted;
    std::vector<double> correction;
    std::vector<double> rho;
    std::vector<double> sigma;
    std::vector<double> lapl;
    std::vector<double> tau;
    std::vector<double> local;
    std::vector<double> vrho;
    std::vector<double> vsigma;
    std::vector<double> vlapl;
    std::vector<double> vtau;
    std::vector<double> gradient_prefactor;
    std::vector<Vec> gradient;

    Tb09SphereWorkspace()
    {
        exchange.initialize(XC_MGGA_X_TB09, "Libxc failed to initialize TB09 exchange");
        correlation.initialize(XC_LDA_C_PW, "Libxc failed to initialize PW92 LDA correlation");
        pbe_exchange.initialize(XC_GGA_X_PBE, "Could not initialize PBE exchange for one-center XC");
        pbe_correlation.initialize(XC_GGA_C_PBE, "Could not initialize PBE correlation for one-center XC");
    }

    void resize(std::size_t points, std::size_t projectors, std::size_t matrix_size)
    {
        const std::size_t feature_size = 4 * points * projectors;
        const std::size_t weighted_size = points * projectors;
        packed.resize(feature_size);
        projected.resize(feature_size);
        weighted.resize(weighted_size);
        correction.resize(matrix_size);
        std::fill(correction.begin(), correction.end(), 0.0);
        rho.resize(points);
        sigma.resize(points);
        lapl.resize(points);
        tau.resize(points);
        local.resize(points);
        vrho.resize(points);
        vsigma.resize(points);
        vlapl.resize(points);
        vtau.resize(points);
        gradient_prefactor.resize(points);
        gradient.resize(points);
    }
};

void add_sphere_xc(const Sphere& sphere, const std::vector<double>& occupation, int nproj,
                   double c, double sign, std::vector<double>& matrix)
{
    if (!std::isfinite(c))
    {
        throw std::invalid_argument("TB09 requires a finite c");
    }
    if (nproj <= 0)
    {
        throw std::invalid_argument("One-center TB09 needs a positive projector count");
    }
    const std::size_t projectors = static_cast<std::size_t>(nproj);
    const std::size_t count = sphere.core.size();
    const std::size_t maximum_size = std::numeric_limits<std::size_t>::max();
    if (projectors > maximum_size / projectors || count > maximum_size / projectors)
    {
        throw std::invalid_argument("One-center TB09 dimensions overflow the workspace size");
    }
    const std::size_t matrix_size = projectors * projectors;
    const std::size_t sphere_size = count * projectors;
    if (occupation.size() != matrix_size || matrix.size() != matrix_size
        || sphere.phi.size() != sphere_size || sphere.grad.size() != sphere_size
        || sphere.lapl.size() != sphere_size)
    {
        throw std::invalid_argument("Inconsistent one-center TB09 projector dimensions");
    }
    if (count == 0)
    {
        return;
    }

    // Each caller thread owns its Libxc objects and high-water-mark buffers.
    // No scratch allocation or functional initialization is done per atom once
    // the largest projector set has been seen on that thread.
    constexpr std::size_t block_limit = 256;
    const std::size_t block_capacity = std::min(count, block_limit);
    const std::size_t feature_rows = 4 * block_capacity;
    if (projectors > maximum_size / feature_rows)
    {
        throw std::invalid_argument("One-center TB09 feature dimensions overflow");
    }
    static thread_local Tb09SphereWorkspace workspace;
    workspace.resize(block_capacity, projectors, matrix_size);
    xc_func_type* const exchange = workspace.exchange.get();
    xc_func_type* const correlation = workspace.correlation.get();
    xc_func_type* const pbe_exchange = workspace.pbe_exchange.get();
    xc_func_type* const pbe_correlation = workspace.pbe_correlation.get();
    xc_func_set_ext_params_name(exchange, "c", c);
    const double* const density_matrix = occupation.data();
    const double* const phi = sphere.phi.data();
    const double minus_two_e2 = -2.0 * ModuleBase::e2;

    for (std::size_t first = 0; first < count;)
    {
        const std::size_t remaining = count - first;
        const std::size_t points = std::min(remaining, block_capacity);
        const int block_points = static_cast<int>(points);
        const int contraction_rows = 4 * block_points;
        const std::size_t plane_size = points * projectors;
        const std::size_t sphere_offset = first * projectors;
        const double* const block_phi = phi + sphere_offset;
        double* const packed = workspace.packed.data();
        double* const packed_x = packed + plane_size;
        double* const packed_y = packed_x + plane_size;
        double* const packed_z = packed_y + plane_size;
        double* const projected = workspace.projected.data();
        const double* const projected_x = projected + plane_size;
        const double* const projected_y = projected_x + plane_size;
        const double* const projected_z = projected_y + plane_size;
        double* const weighted = workspace.weighted.data();

        // Row-major [phi; dx(phi); dy(phi); dz(phi)] times D^T gives
        // sum_q D[p,q] phi[q] and its three gradient counterparts. Using
        // D^T deliberately preserves the original behavior even for a
        // slightly nonsymmetric occupation matrix; do not replace by DSYMM.
        for (std::size_t index = 0; index < plane_size; ++index)
        {
            const std::size_t source = sphere_offset + index;
            const Vec& grad = sphere.grad[source];
            packed[index] = sphere.phi[source];
            packed_x[index] = grad.x;
            packed_y[index] = grad.y;
            packed_z[index] = grad.z;
        }
        BlasConnector::gemm('N', 'T', contraction_rows, nproj, nproj,
                            1.0, packed, nproj, density_matrix, nproj,
                            0.0, projected, nproj);

        for (std::size_t i = 0; i < points; ++i)
        {
            const std::size_t point = first + i;
            const std::size_t row = i * projectors;
            const std::size_t source = point * projectors;
            const Sample& core = sphere.core[point];
            double n = core.rho;
            double lap = core.lapl;
            double kinetic = 0.0;
            Vec d = core.grad;
            for (int p = 0; p < nproj; ++p)
            {
                const std::size_t index = row + p;
                const std::size_t orbital = source + p;
                const double dphi = projected[index];
                const Vec& grad = sphere.grad[orbital];
                const double kinetic_x = grad.x * projected_x[index];
                const double kinetic_y = grad.y * projected_y[index];
                const double kinetic_z = grad.z * projected_z[index];
                const double twice_dphi = 2.0 * dphi;
                const double lap_term = 2.0 * sphere.lapl[orbital] * dphi;
                n += sphere.phi[orbital] * dphi;
                d += grad * twice_dphi;
                lap += lap_term;
                kinetic += 0.5 * (kinetic_x + kinetic_y + kinetic_z);
            }
            workspace.rho[i] = n;
            workspace.sigma[i] = d.norm2();
            workspace.lapl[i] = lap + 4.0 * kinetic;
            const double raw_tau = core.tau + kinetic;
            workspace.tau[i] = XC_Functional_Libxc::tb09_kinetic_density(n, workspace.sigma[i], raw_tau);
            workspace.gradient[i] = d;
            if (!(workspace.rho[i] > 0.0) || !(raw_tau >= 0.0)
                || !std::isfinite(workspace.lapl[i]) || !std::isfinite(workspace.sigma[i]))
            {
                // The caller's matrix is untouched until all blocks succeed.
                throw std::runtime_error("Nonphysical one-center TB09 density matrix");
            }
        }

        // Same functionals, parameters, default cutoffs, and Ry conversion as
        // v_xc_tb09(1,...), but without per-call vector allocation or init/end.
        const double* const rho = workspace.rho.data();
        const double* const sigma = workspace.sigma.data();
        const double* const lapl = workspace.lapl.data();
        const double* const tau = workspace.tau.data();
        double* const local = workspace.local.data();
        double* const vrho = workspace.vrho.data();
        double* const vsigma = workspace.vsigma.data();
        double* const vlapl = workspace.vlapl.data();
        double* const vtau = workspace.vtau.data();
        xc_mgga_vxc(exchange, points, rho, sigma, lapl, tau, local, vsigma, vlapl, vtau);
        xc_lda_vxc(correlation, points, rho, vrho);
        for (std::size_t i = 0; i < points; ++i)
        {
            local[i] = ModuleBase::e2 * (local[i] + vrho[i]);
            workspace.gradient_prefactor[i] = 0.0;
        }
        xc_func_type* const pbe_functionals[2] = {pbe_exchange, pbe_correlation};
        for (xc_func_type* functional : pbe_functionals)
        {
            xc_gga_vxc(functional, points, rho, sigma, vrho, vsigma);
            for (std::size_t i = 0; i < points; ++i)
            {
                local[i] -= ModuleBase::e2 * vrho[i];
                workspace.gradient_prefactor[i] += minus_two_e2 * vsigma[i];
            }
        }

        // A[i,p] = w[i] * (v[i]*phi[i,p]/2
        //                       + g[i] * grad(n)[i].grad(phi)[i,p]).
        // Phi^T A + A^T Phi is exactly the original local + GGA matrix.
        // Only one GEMM is needed: form Phi^T A here and add its transpose
        // at the end. The factor 1/2 only splits the local term between
        // the two transpose-related contributions; it is not a unit change.
        for (std::size_t i = 0; i < points; ++i)
        {
            const std::size_t point = first + i;
            const std::size_t row = i * projectors;
            const std::size_t source = point * projectors;
            const double weight = sphere.core[point].weight;
            const double weighted_local = 0.5 * weight * local[i];
            const double weighted_gradient = weight * workspace.gradient_prefactor[i];
            const Vec& d = workspace.gradient[i];
            for (int p = 0; p < nproj; ++p)
            {
                const std::size_t index = row + p;
                const std::size_t orbital = source + p;
                const double gradient_product = d * sphere.grad[orbital];
                weighted[index] = weighted_local * sphere.phi[orbital]
                                  + weighted_gradient * gradient_product;
            }
        }
        double* const correction = workspace.correction.data();
        BlasConnector::gemm('T', 'N', nproj, nproj, block_points,
                            1.0, block_phi, nproj, weighted, nproj,
                            1.0, correction, nproj);
        first += points;
    }

    for (int p = 0; p < nproj; ++p)
    {
        const std::size_t row = static_cast<std::size_t>(p) * projectors;
        for (int q = 0; q <= p; ++q)
        {
            const std::size_t lower = row + q;
            const std::size_t upper = static_cast<std::size_t>(q) * projectors + p;
            const double integral = workspace.correction[lower] + workspace.correction[upper];
            const double contribution = sign * integral;
            matrix[lower] += contribution;
            if (p != q)
            {
                matrix[upper] += contribution;
            }
        }
    }
}
