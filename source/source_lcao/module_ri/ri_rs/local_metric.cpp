#include "local_metric.h"
#include "coulomb_metric.h"
#include "source_base/sph_bessel_tf.h"
#include "source_base/timer.h"
#include "source_base/ylm.h"
#include "source_basis/module_nao/real_gaunt_table.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace rirs
{
namespace linear
{
namespace
{
struct Shell
{
    int l;
    int offset;
    Row spectrum;
};

// Ylm uses 0, +1, -1, +2, -2, ... within each shell.
int magnetic(int index)
{
    return index % 2 ? (index + 1) / 2 : -index / 2;
}

double tail_radius(double omega)
{
    double distance = 5. / omega;
    while (std::erfc(omega * distance) > 1.e-15 * distance) distance += .25 / omega;
    return distance;
}

using Shells = std::vector<Shell>;

// Compute the same Simpson transform as GammaRadials, in the standard
// sqrt(2/pi) SBT normalization. Reuse the bare orbital's mesh when possible.
Shells spectra(const LocalBasis::value_type& species, const Row& q, ModuleBase::SphericalBesselTransformer& sbt)
{
    Shells shells;
    int offset = 0;
    const int nq = dimension(q.size());
    for (int l = 0; l < int(species.size()); ++l)
        for (const Numerical_Orbital_Lm& orbital : species[l])
        {
            Shell shell{l, offset, Row(nq)};
            const Row& psif = orbital.get_psif();
            const double dk = orbital.getDk();
            const int stride = dk > 0 ? std::lround(q[1] / dk) : 0;
            if (stride > 0 && std::abs(stride * dk - q[1]) < 1.e-14 && size_t(stride) * (nq - 1) < psif.size())
            {
                for (int k = 0; k < nq; ++k) shell.spectrum[k] = psif[stride * k];
            }
            else
            {
                const int nr = orbital.getNr();
                const double* r = orbital.get_r_radial().data();
                const double* psi = orbital.getPsi();
                sbt.direct(l, nr, r, psi, nq, q.data(), shell.spectrum.data());
            }
            offset += 2 * l + 1;
            shells.push_back(std::move(shell));
        }
    return shells;
}

// A common interpolation stencil for every channel at the same separation.
// Differentiate the polynomial itself so that the force uses exactly the
// interpolated energy. Extend through the origin by j_L(-x)=(-1)^L j_L(x).
struct Stencil
{
    static constexpr int width = 10;
    int first;
    double value[width];
    double slope[width];

    Stencil(double r, double step)
    {
        const double bin = r / step;
        first = int(bin) - width / 2 + 1;
        const double t = bin - first;
        for (int i = 0; i < width; ++i)
        {
            double w = 1.;
            double dw = 0.;
            for (int j = 0; j < width; ++j)
            {
                if (i == j) continue;
                dw = (dw * (t - j) + w) / (i - j);
                w *= (t - j) / (i - j);
            }
            value[i] = w;
            slope[i] = dw / step;
        }
    }
};

struct ImageRange
{
    Point norm;
    ModuleBase::Matrix3 inverse;

    explicit ImageRange(const ModuleBase::Matrix3& lattice)
    {
        inverse = lattice.Inverse();
        const ModuleBase::Matrix3 dual = inverse.Transpose();
        for (int i = 0; i < 3; ++i)
        {
            Point axis;
            axis[i] = 1.;
            norm[i] = (axis * dual).norm();
        }
    }

    template<class Integrate>
    void sum(const ModuleBase::Matrix3& lattice, const Point& delta, double radius, Integrate integrate) const
    {
        // |(R_B - R_A + T) . b_i| <= radius |b_i| also for a skew cell.
        const Point fractional = delta * inverse;
        int lo[3];
        int hi[3];
        for (int i = 0; i < 3; ++i)
        {
            lo[i] = std::ceil(-fractional[i] - radius * norm[i]);
            hi[i] = std::floor(-fractional[i] + radius * norm[i]);
        }
        for (int i = lo[0]; i <= hi[0]; ++i)
            for (int j = lo[1]; j <= hi[1]; ++j)
                for (int k = lo[2]; k <= hi[2]; ++k)
                {
                    const Point d = delta + Point(i, j, k) * lattice;
                    if (d.norm2() <= radius * radius) integrate(d);
                }
    }
};
} // namespace

void LocalMetric::tabulate(const LocalBasis& basis, double omega, double qmax)
{
    ModuleBase::timer::Scope timer("LocalMetric", "tabulate");
    if (!(omega > 0. && qmax > 0.) || !std::isfinite(omega) || basis.empty())
        throw std::invalid_argument("invalid screened RI-RS metric");
    const Row radii = radial_extent(basis);
    const double tail = tail_radius(omega);
    const double range = 2 * *std::max_element(radii.begin(), radii.end()) + tail;
    const double max_spacing = M_PI / (range + 8.);
    const double dq = std::min(.04, max_spacing);
    // FFTW takes a signed int for the length of the even/odd extension.
    if (!(dq > 0.) || !(qmax / dq < INT_MAX / 2))
        throw std::overflow_error("RI-RS radial transform exceeds FFTW dimensions");
    const int nq = int(std::floor(qmax / dq)) + 1;
    if (nq < 2) throw std::invalid_argument("insufficient RI-RS radial mesh");
    // Zero padding controls the real-space spacing without more orbital SBTs.
    int n = 1;
    while (n < nq || n * dq < 80.)
    {
        if (n > INT_MAX / 4) throw std::overflow_error("RI-RS radial transform exceeds FFTW dimensions");
        n *= 2;
    }
    const int nodes = n + 1;
    const double cutoff = n * dq;
    dr = M_PI / cutoff;
    Row q(nq);
    Row kernel(nq);
    for (int k = 0; k < nq; ++k)
    {
        q[k] = k * dq;
        const double q2 = q[k] * q[k];
        // 4 pi from the plane-wave expansion. Undo the inverse SBT prefactor.
        kernel[k] = 4 * M_PI * std::sqrt(M_PI / 2) * short_range(q2, omega).value;
    }
    ModuleBase::SphericalBesselTransformer sbt(true);
    std::vector<Shells> shells;
    int lmax = 0;
    for (const LocalBasis::value_type& species : basis)
    {
        const int last = int(species.size()) - 1;
        lmax = std::max(lmax, last);
        shells.push_back(spectra(species, q, sbt));
    }
    ModuleBase::Ylm::set_coefficients();
    RealGauntTable& gaunt = RealGauntTable::instance();
    gaunt.build(lmax);

    pairs.assign(basis.size(), std::vector<Pair>(basis.size()));
    Row product(nodes);
    Row transformed(nodes);
    // Keep L outermost to reuse the transformer's small-radius Bessel cache.
    for (int l = 0; l <= 2 * lmax; ++l)
        for (size_t a = 0; a < basis.size(); ++a)
            for (size_t b = 0; b < basis.size(); ++b)
            {
                Pair& pair = pairs[a][b];
                pair.radius = radii[a] + radii[b] + tail;
                for (const Shell& left : shells[a])
                    for (const Shell& right : shells[b])
                    {
                        const int diff = left.l - right.l;
                        if (l < std::abs(diff) || l > left.l + right.l || (l - diff) % 2) continue;
                        // GammaProjector uses exp(-i q.R - i l pi/2). With R=B-A
                        // its product has phase i^(l_A-l_B-L), as in TwoCenterIntegrator.
                        const int sign = (diff - l) % 4 == 0 ? 1 : -1;
                        const int first = dimension(pair.terms.size());
                        for (int i = 0; i <= 2 * left.l; ++i)
                            for (int j = 0; j <= 2 * right.l; ++j)
                                for (int m = 0; m <= 2 * l; ++m)
                                {
                                    const int ma = magnetic(i);
                                    const int mb = magnetic(j);
                                    const int ml = magnetic(m);
                                    const double gc = gaunt(left.l, right.l, l, ma, mb, ml);
                                    if (gc != 0.)
                                        pair.terms.push_back({left.offset + i, right.offset + j, l*l + m, sign * gc});
                                }
                        const int end = dimension(pair.terms.size());
                        pair.channels.push_back({l, first, end});
                        pair.lmax = l;
                        for (int k = 0; k < nq; ++k)
                            product[k] = kernel[k] * left.spectrum[k] * right.spectrum[k];
                        sbt.radrfft(l, nodes, cutoff, product.data(), transformed.data());
                        const int last = int(pair.radius / dr) + Stencil::width / 2;
                        for (int i = 1 - Stencil::width / 2; i <= last; ++i)
                        {
                            const double value = transformed[std::abs(i)];
                            const double extended = i < 0 && l % 2 ? -value : value;
                            pair.samples.push_back(extended);
                        }
                    }
            }
}

void LocalMetric::local_v_metric(const Geometry& g, const LinearLayout& layout, SparseBlocks& metric) const
{
    ModuleBase::timer::Scope timer("LocalMetric", "local_v_metric");
    Row unused;
    metric.resize(layout.local_blocks.size());
    contract(g, layout, &metric, nullptr, unused);
}

Row LocalMetric::derivative(const Geometry& g, const LinearLayout& layout, const SparseBlocks& adjoint, bool strain) const
{
    ModuleBase::timer::Scope timer("LocalMetric", "derivative");
    if (adjoint.size() != layout.local_blocks.size()) throw std::invalid_argument("RI-RS metric adjoint rows");
    Row response(size_t(3) * layout.nat + (strain ? 9 : 0), 0.);
    contract(g, layout, nullptr, &adjoint, response);
    return response;
}

void LocalMetric::contract(const Geometry& g, const LinearLayout& layout, SparseBlocks* metric,
                           const SparseBlocks* adjoint, Row& response) const
{
    const ImageRange range(g.lattice);
    Row y;
    Row dy;
    for (size_t lg = 0; lg < layout.local_blocks.size(); ++lg)
    {
        const int blk = layout.local_blocks[lg];
        const BlockInfo& left = layout.blocks[blk];
        const std::vector<int>& neighbors = layout.q_nbrs[blk];
        if (metric) (*metric)[lg].resize(neighbors.size());
        if (adjoint && (*adjoint)[lg].size() != neighbors.size())
            throw std::invalid_argument("RI-RS metric adjoint neighbors");
        for (size_t k = 0; k < neighbors.size(); ++k)
        {
            const BlockInfo& right = layout.blocks[neighbors[k]];
            const size_t area = size_t(left.ncols) * right.ncols;
            if (metric) (*metric)[lg][k].assign(area, 0.);
            if (adjoint && (*adjoint)[lg][k].size() != area)
                throw std::invalid_argument("RI-RS metric adjoint shape");
            for (size_t ia = 0; ia < left.atoms.size(); ++ia)
                for (size_t ib = 0; ib < right.atoms.size(); ++ib)
                {
                    const int a = left.atoms[ia];
                    const int b = right.atoms[ib];
                    const Pair& pair = pairs[g.type[a]][g.type[b]];
                    const Point delta = g.centers[g.origins[b]] - g.centers[g.origins[a]];
                    const size_t offset = left.col_off[ia] + size_t(left.ncols) * right.col_off[ib];
                    double* block = metric ? (*metric)[lg][k].data() + offset : nullptr;
                    const double* bar = adjoint ? (*adjoint)[lg][k].data() + offset : nullptr;
                    const size_t ny = (pair.lmax + 1) * (pair.lmax + 1);
                    y.resize(ny);
                    dy.resize(3 * ny);
                    const int stride = int(pair.radius / dr) + Stencil::width;

                    range.sum(g.lattice, delta, pair.radius, [&](const Point& d) {
                        const double r = d.norm();
                        const Stencil stencil(r, dr);
                        const Point u = r ? d / r : Point();
                        if (bar)
                            ModuleBase::Ylm::grad_rl_sph_harm(pair.lmax, u.x, u.y, u.z, y.data(), dy.data());
                        else
                            ModuleBase::Ylm::rl_sph_harm(pair.lmax, u.x, u.y, u.z, y);
                        size_t start = int(r / dr);
                        Point grad;
                        double along = 0.;
                        for (const Channel& channel : pair.channels)
                        {
                            const double* radial = pair.samples.data() + start;
                            double value = 0.;
                            double slope = 0.;
                            for (int p = 0; p < Stencil::width; ++p)
                            {
                                value += radial[p] * stencil.value[p];
                                if (bar) slope += radial[p] * stencil.slope[p];
                            }
                            start += stride;
                            if (!bar)
                            {
                                for (int t = channel.first; t < channel.end; ++t)
                                {
                                    const Coupling& term = pair.terms[t];
                                    const int i = term.row + left.ncols * term.col;
                                    block[i] += term.gaunt * y[term.lm] * value;
                                }
                                continue;
                            }
                            // Separate the radial derivative from the gradient of
                            // the solid harmonic. At coincidence only L=1 survives.
                            const double angular = r ? value / r : (channel.l == 1 ? slope : 0.);
                            const double radial_part = slope - channel.l * angular;
                            for (int t = channel.first; t < channel.end; ++t)
                            {
                                const Coupling& term = pair.terms[t];
                                const int i = term.row + left.ncols * term.col;
                                const double w = term.gaunt * bar[i];
                                along += w * y[term.lm] * radial_part;
                                for (int j = 0; j < 3; ++j)
                                    grad[j] += w * angular * dy[3 * term.lm + j];
                            }
                        }
                        if (bar)
                        {
                            grad += along * u;
                            add_image_force(response, layout.nat, a, b, d, grad);
                        }
                    });
                }
        }
    }
}
} // namespace linear
} // namespace rirs
