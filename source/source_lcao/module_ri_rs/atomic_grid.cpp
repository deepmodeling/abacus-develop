#include "atomic_grid.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_math/math_ylmreal.h"
#include "source_base/tool_quit.h"
#include <cstdio>
#include <cmath>
#include <deque>
#include <numeric>

namespace rirs
{
namespace atomic
{
namespace
{
// Four-point cubic interpolation on the .orb mesh, with the same polynomial
// for the value and derivative.
double interp_radial(const NaoShell& s, double radius, double& slope)
{
    const double u = radius / s.dr;
    const int last = dimension(s.psi.size()) - 1;
    slope = 0.;
    if (u >= last) return 0.;
    const int index = int(u);
    const double x = u - index;
    const double psi_lo = s.psi[index];
    const double psi_hi = s.psi[index+1];
    const double left = index ? (psi_hi-s.psi[index-1])*.5 : psi_hi-psi_lo;
    const double right = index+1 < last ? (s.psi[index+2]-psi_lo)*.5 : psi_hi-psi_lo;
    const double quadratic = 3*(psi_hi-psi_lo) - 2*left - right;
    const double cubic = left + right - 2*(psi_hi-psi_lo);
    slope = (left + x*(2*quadratic + 3*cubic*x)) / s.dr;
    return psi_lo + x*(left + x*(quadratic + cubic*x));
}

// A homonuclear reference at D, with no dependence on the actual lattice.
// Expand the translated s shell in partial waves about the first atom.
// Averaging over bond directions leaves one radial function per (L,M),
// f_L(r) = 1/2 integral[-1,1] f(|r-D|) P_L(cos theta) d cos theta.
void add_dimer(NaoShells& basis, double cutoff)
{
    constexpr double bond_fraction = .60; // Reference bond length in units of the NAO cutoff.
    const double distance = bond_fraction*cutoff;
    const NaoShell* ref = nullptr;
    double peak = -1.;
    for (const NaoShell& s : basis)
    {
        if (s.l != 0) continue;
        const double middle = .5*distance;
        double slope;
        const double midpoint = interp_radial(s, middle, slope);
        const double amplitude = std::abs(midpoint);
        if (amplitude > peak)
        {
            peak = amplitude;
            ref = &s;
        }
    }
    if (!ref) throw std::invalid_argument("RI-RS dimer requires an s shell");
    constexpr int order = 48; // Gauss-Legendre nodes for each translated radial sample.
    constexpr int neighbor_lmax = 4; // Resolve the translated s shell through g waves.
    double x[order];
    double w[order];
    ModuleBase::Integral::Gauss_Legendre_grid_and_weight(order, x, w);
    NaoShells translated;
    for (int l = 0; l <= neighbor_lmax; ++l)
    {
        const NaoShell wave{l, ref->dr, RealArray(ref->psi.size())};
        translated.push_back(wave);
    }
    for (size_t j = 0; j < ref->psi.size(); ++j)
    {
        const double r = j*ref->dr;
        for (int k = 0; k < order; ++k)
        {
            const double delta = r*r + distance*distance - 2*r*distance*x[k];
            const double s = std::sqrt(delta);
            double slope;
            const double value = .5*w[k]*interp_radial(*ref, s, slope);
            double prev = 0.;
            double p = 1.;
            for (NaoShell& wave : translated)
            {
                const int l = wave.l;
                wave.psi[j] += value*p;
                const double next = ((2*l+1)*x[k]*p - l*prev)/(l+1);
                prev = p;
                p = next;
            }
        }
    }
    basis.insert(basis.end(), translated.begin(), translated.end());
}

struct NaoSamples
{
    RealArray phi;
    Vec3List grad_phi;

    NaoSamples(const NaoShells& basis, const Vec3List& points, int nao)
    {
        int nl = 0;
        for (const NaoShell& s : basis)
        {
            const int n = s.l + 1;
            nl = std::max(nl, n);
        }
        const int np = dimension(points.size());
        const int ny = nl*nl;
        ModuleBase::matrix y(ny, np);
        ModuleBase::matrix dx(ny, np);
        ModuleBase::matrix dy(ny, np);
        ModuleBase::matrix dz(ny, np);
        ModuleBase::YlmReal::grad_Ylm_Real(ny, np, points.data(), y, dx, dy, dz);
        const size_t count = points.size()*nao;
        phi.reserve(count);
        grad_phi.reserve(count);
        for (int i = 0; i < np; ++i)
        {
            const double r = points[i].norm();
            constexpr double origin_tol = 1.e-10; // No preferred radial direction at the origin (bohr).
            const Vec3d unit = r > origin_tol ? points[i]/r : Vec3d();
            for (const NaoShell& s : basis)
            {
                double slope;
                const double f = interp_radial(s, r, slope);
                for (int m = 0; m <= 2*s.l; ++m)
                {
                    const int h = s.l*s.l + m;
                    const Vec3d angular(dx(h, i), dy(h, i), dz(h, i));
                    const double value = f*y(h, i);
                    const Vec3d gradient = f*angular + slope*y(h, i)*unit;
                    phi.push_back(value);
                    grad_phi.push_back(gradient);
                }
            }
        }
    }
};

struct SeedOrbitals
{
    const RealArray& samples;
    int nao;

    RealArray operator()(size_t row) const
    {
        const RealArray::const_iterator first = samples.begin() + row*nao;
        const RealArray::const_iterator last = first + nao;
        RealArray phi(first, last);
        constexpr double exponent = -.35; // Reduce bias toward high-density shells.
        constexpr double density_floor = 1.e-16;
        constexpr double zero = 0.;
        const double density = std::inner_product(first, last, first, zero) + density_floor;
        const double scale = std::pow(density, exponent);
        for (double& value : phi) value *= scale;
        return phi;
    }
};

double point_dot(const Vec3List& a, const Vec3List& b)
{
    double d = 0.;
    for (size_t i = 0; i < a.size(); ++i) d += a[i]*b[i];
    return d;
}

void point_axpy(Vec3List& x, double scale, const Vec3List& v)
{
    for (size_t i = 0; i < x.size(); ++i) x[i] += scale*v[i];
}

struct LbfgsStep
{
    Vec3List dx;
    Vec3List dg;
    double curvature;
};

// L-BFGS two-loop recursion. Normalize the first trial to compensate for
// the nearly exact on-site fits at high sampling density.
Vec3List lbfgs_dir(const Vec3List& grad, const std::deque<LbfgsStep>& history)
{
    Vec3List d = grad;
    RealArray alpha(history.size());
    for (size_t k = history.size(); k-- > 0;)
    {
        const LbfgsStep& s = history[k];
        alpha[k] = point_dot(s.dx, d) / s.curvature;
        const double scale = -alpha[k];
        point_axpy(d, scale, s.dg);
    }
    if (!history.empty())
    {
        const LbfgsStep& s = history.back();
        const double gamma = s.curvature / point_dot(s.dg, s.dg);
        for (Vec3d& p : d) p *= gamma;
    }
    for (size_t k = 0; k < history.size(); ++k)
    {
        const LbfgsStep& s = history[k];
        const double scale = alpha[k] - point_dot(s.dg, d) / s.curvature;
        point_axpy(d, scale, s.dx);
    }
    double peak = 0.;
    for (const Vec3d& p : d)
    {
        const double length = p.norm();
        peak = std::max(peak, length);
    }
    constexpr double max_step = .18; // Largest displacement in one trial, in bohr.
    const bool limit_step = history.empty() || peak > max_step;
    const double scale = peak > 0. && limit_step ? -max_step / peak : -1.;
    for (Vec3d& p : d) p *= scale;
    return d;
}
} // namespace

// U is (nao^2 x np), Z solves (U' U + lambda I) Z = U' B. At this
// stationary Z the derivative with respect to U is 2 (U Z - B) Z'.
double fit_loss(const NaoShells& basis, const PairMoments& targets, const Vec3List& points, Vec3List& gradient)
{
    const int nao = targets.nao;
    const int nao_pairs = nao*nao;
    const int nfit = dimension(points.size());
    const int naux = targets.naux;
    const NaoSamples ao(basis, points, nao);
    const size_t pair_elems = size_t(nao_pairs)*nfit;
    RealArray products(pair_elems);
    for (int i = 0; i < nfit; ++i)
        for (int mu = 0; mu < nao; ++mu)
            for (int nu = 0; nu < nao; ++nu)
                products[i*nao_pairs + mu*nao+nu] = ao.phi[i*nao+mu] * ao.phi[i*nao+nu];
    const size_t gram_elems = size_t(nfit)*nfit;
    const size_t fit_elems = size_t(nfit)*naux;
    RealArray gram(gram_elems);
    RealArray z(fit_elems);
    const double one = 1.;
    const double zero = 0.;
    constexpr double ridge = 1.e-7; // Regularize redundant on-site product samples.
    dgemm_("T", "N", &nfit, &nfit, &nao_pairs, &one, products.data(), &nao_pairs, products.data(), &nao_pairs, &zero, gram.data(), &nfit);
    dgemm_("T", "N", &nfit, &naux, &nao_pairs, &one, products.data(), &nao_pairs, targets.moments.data(), &nao_pairs, &zero, z.data(), &nfit);
    for (int i = 0; i < nfit; ++i) gram[i*nfit+i] += ridge;
    int info = 0;
    dpotrf_("L", &nfit, gram.data(), &nfit, &info);
    if (info) throw std::runtime_error("RI-RS atomic Gram factorization");
    dtrsm_("L", "L", "N", "N", &nfit, &naux, &one, gram.data(), &nfit, z.data(), &nfit);
    dtrsm_("L", "L", "T", "N", &nfit, &naux, &one, gram.data(), &nfit, z.data(), &nfit);
    RealArray residual = targets.moments;
    const double minus = -1.;
    dgemm_("N", "N", &nao_pairs, &naux, &nfit, &one, products.data(), &nao_pairs, z.data(), &nfit, &minus, residual.data(), &nao_pairs);
    const double loss = std::inner_product(residual.begin(), residual.end(), residual.begin(), zero)
                      + ridge * std::inner_product(z.begin(), z.end(), z.begin(), zero);
    dgemm_("N", "T", &nao_pairs, &nfit, &naux, &one, residual.data(), &nao_pairs, z.data(), &nfit, &zero, products.data(), &nao_pairs);
    const Vec3d origin;
    gradient.assign(nfit, origin);
    for (int i = 0; i < nfit; ++i)
        for (int mu = 0; mu < nao; ++mu)
        {
            double weight = 0.;
            for (int nu = 0; nu < nao; ++nu) weight += products[i*nao_pairs + mu*nao+nu]*ao.phi[i*nao+nu];
            gradient[i] += 4.*weight*ao.grad_phi[i*nao+mu];
        }
    return loss;
}

Vec3List fit_atom_grid(const NaoShells& orbitals, int alpha)
{
    validate_shells(orbitals);
    if (alpha < 1)
        throw std::invalid_argument("RI-RS atomic density");
    NaoShells basis = orbitals;
    int nao = 0;
    int lmax = 0;
    for (const NaoShell& s : basis)
    {
        lmax = std::max(lmax, s.l);
        nao += 2*s.l+1;
    }
    const size_t count = size_t(nao)*alpha;
    const double cutoff = (basis.front().psi.size()-1)*basis.front().dr;
    add_dimer(basis, cutoff);
    const PairMoments targets = coulomb_targets(basis);
    constexpr double seed_fraction = .43; // Initial shell radius relative to the NAO support.
    constexpr int auxiliary_lmax = 3; // Training multipoles through f.
    const double radius = seed_fraction*cutoff;
    const Vec3d origin;
    Vec3List trial_sites = seed_sites(origin, nao, alpha, lmax, auxiliary_lmax, radius);
    // Incommensurate rotations avoid repeating Lebedev spokes on adjacent shells.
    constexpr double twist = 9.; // Azimuthal rotation in radians per bohr.
    constexpr double golden_ratio = 1.61803398875; // Ratio of tilt to azimuthal rotation.
    for (Vec3d& v : trial_sites)
    {
        const double angle = twist*v.norm();
        const double x = std::cos(angle)*v.x - std::sin(angle)*v.y;
        const double y = std::sin(angle)*v.x + std::cos(angle)*v.y;
        const double tilt = golden_ratio*angle;
        v.x = x;
        v.y = std::cos(tilt)*y - std::sin(tilt)*v.z;
        v.z = std::sin(tilt)*y + std::cos(tilt)*v.z;
    }
    const NaoSamples seed_nao(basis, trial_sites, targets.nao);
    const SeedOrbitals sample_phi{seed_nao.phi, targets.nao};
    Vec3List points = pivot_sites(trial_sites, count, sample_phi);
    if (points.size() != count) throw std::runtime_error("RI-RS atomic candidate count");
    const Vec3List seed = points;
    Vec3List grad;
    double loss = fit_loss(basis, targets, points, grad);
    std::deque<LbfgsStep> history;
    constexpr int max_iterations = 32; // Bound optimization work per species.
    constexpr size_t memory = 7; // L-BFGS curvature pairs.
    constexpr double max_shift = .55; // Trust radius around each seed, in bohr.
    constexpr double contraction = .5; // Backtrack by halving the step.
    constexpr double min_step = 1./128; // Smallest fraction of the trial displacement.
    constexpr double armijo = 1.e-4; // Required fraction of the predicted decrease.
    for (int iteration = 0; iteration < max_iterations; ++iteration)
    {
        const Vec3List direction = lbfgs_dir(grad, history);
        const double descent = point_dot(direction, grad);
        if (!(descent < 0.)) break;
        Vec3List trial;
        Vec3List trial_grad;
        double value = loss;
        for (double step = 1.; step >= min_step; step *= contraction)
        {
            trial = points;
            point_axpy(trial, step, direction);
            for (size_t i = 0; i < trial.size(); ++i)
            {
                const Vec3d shift = trial[i] - seed[i];
                const double distance = shift.norm();
                if (distance > max_shift) trial[i] = seed[i] + (max_shift/distance)*shift;
            }
            value = fit_loss(basis, targets, trial, trial_grad);
            if (value <= loss + armijo*step*descent) break;
        }
        if (!(value < loss)) break;
        LbfgsStep s{trial, trial_grad, 0.};
        constexpr double subtract = -1.;
        point_axpy(s.dx, subtract, points);
        point_axpy(s.dg, subtract, grad);
        s.curvature = point_dot(s.dx, s.dg);
        if (s.curvature > 0.) history.push_back(std::move(s));
        if (history.size() > memory) history.pop_front();
        points.swap(trial);
        grad.swap(trial_grad);
        loss = value;
    }
    return points;
}

#ifdef __MPI
Vec3List share_atom_grid(const NaoShells& shells, int alpha, bool owner, size_t count, MPI_Comm comm)
{
    // Exchange the failure flag before reducing the offsets so every rank
    // leaves the collective together if one species cannot be fitted.
    Vec3List points;
    double grid_failed = 0.;
    if (owner)
    {
        try
        {
            points = fit_atom_grid(shells, alpha);
            if (points.size() != count) throw std::invalid_argument("RI-RS atomic basis width");
        }
        catch (const std::exception& error)
        {
            std::fprintf(stderr, "RI-RS grid generation failed: %s\n", error.what());
            grid_failed = 1.;
        }
    }
    constexpr int one_flag = 1;
    sum_matrix(&grid_failed, one_flag, comm);
    if (grid_failed) ModuleBase::WARNING_QUIT("RI-RS", "Grid generation failed on the owning rank.");
    if (!owner) points.resize(count);
    static_assert(sizeof(Vec3d) == 3 * sizeof(double), "packed offsets");
    double* coordinates = reinterpret_cast<double*>(points.data());
    const size_t length = 3*count;
    sum_matrix(coordinates, length, comm);
    return points;
}
#endif

} // namespace atomic
} // namespace rirs
