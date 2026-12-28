#ifdef __CUDA
#include "virtual_bands.h"
#include "exx_lri_interface.h"
#include "ri_rs/gamma_exchange.h"
#include "ri_rs/virtual_fit.h"
#include "ri_rs/virtual_residual.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/tool_quit.h"
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <sstream>

namespace rirs
{
namespace bands
{
// Environment variables may differ across ranks. Reject any disagreement
// before a rank can skip a collective or start another projection.
const char* collective_option(const char* name, const Parallel::ParaWorld& world)
{
    const char* value = std::getenv(name);
    const std::string local = value ? std::string("=") + value : std::string();
    std::string root = local;
    Parallel::bcast_string(root, world);
    int mismatch = root != local;
    Parallel::reduce_max(mismatch, world);
    if (mismatch)
        throw std::invalid_argument(std::string(name) + " must agree across MPI ranks");
    return value;
}

struct Options
{
    std::vector<int> windows;
    std::vector<Augmentation> fits;
    int alpha = 0;

    explicit Options(const std::string& request, int nk)
    {
        std::istringstream sizes(request);
        int count = 0;
        while (sizes >> count)
        {
            if (count < 1) throw std::invalid_argument("RIRS_VIRTUAL_BANDS expects positive sizes");
            windows.push_back(count);
        }
        if (!sizes.eof() || windows.empty()) throw std::invalid_argument("invalid RIRS_VIRTUAL_BANDS");
        const char* text = std::getenv("RIRS_VIRTUAL_FIT");
        if (!text) return;
        std::istringstream list(text);
        double eta = 0.;
        while (list >> eta)
        {
            if (!(list >> count) || count < 1 || !std::isfinite(eta) || eta < 0.)
                throw std::invalid_argument("RIRS_VIRTUAL_FIT expects eta and training window pairs");
            fits.push_back({eta, count, 0., std::vector<Block>(nk)});
        }
        if (!list.eof() || fits.empty()) throw std::invalid_argument("invalid RIRS_VIRTUAL_FIT");
        const char* density = std::getenv("RIRS_VIRTUAL_ALPHA");
        if (!density) return;
        std::istringstream points(density);
        if (!(points >> alpha) || !(points >> std::ws).eof() || alpha <= 0)
            throw std::invalid_argument("RIRS_VIRTUAL_ALPHA requires a positive integer");
    }
};

template<class T, class D>
Orbitals extract(const psi::Psi<T>& wf, const elecstate::ElecState& state, const K_Vectors& kv, const Mesh& mesh,
                 const UnitCell& cell, const Parallel_Orbitals& pv, const Exx_LRI<D>& ex, int requested,
                 int spin, MPI_Comm comm)
{
    Orbitals mo;
    const Parallel_Blkcyclic& dist = pv.para_2d();
    const int nk = mesh.count;
    const int spins = ex.Hexxs.size();
    const int total = kv.get_nks();
    mo.m = dist.nrglb();
    const int columns = dist.ncglb();
    const int nb = physical_bands(state.ekb, state.wg, total, columns);
    mo.real = nk == 1;
    for (int ik = 0; ik < total; ++ik)
        if (spins == 1 || kv.isk.at(ik) == spin) mo.spin_k.push_back(ik);
    if (int(mo.spin_k.size()) != nk || mesh.origin.norm2() > 1.e-20)
        throw std::invalid_argument("virtual bands require a complete Gamma-centered mesh per spin");
    int invalid = wf.get_nk() != total || wf.get_nbasis() != dist.nrloc() || columns != mo.m;
    for (int b = 0; b < nb; ++b)
        if (dist.icloc(b) >= wf.get_nbands()) invalid = 1;
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("virtual bands", comm);
    Parallel::reduce_max(invalid, world);
    if (invalid) throw std::invalid_argument("inconsistent distributed wavefunction storage");
    double vbm = -std::numeric_limits<double>::infinity();
    double cbm = std::numeric_limits<double>::infinity();
    for (int k = 0; k < nk; ++k)
    {
        const int ik = mo.spin_k[k];
        Levels weights(nb);
        Levels levels(nb);
        for (int j = 0; j < nb; ++j)
        {
            weights[j] = state.wg(ik, j);
            levels[j] = state.ekb(ik, j);
        }
        const double full = 2. / (nk * spins);
        const int no = occupied(weights, full);
        if (k && no != mo.no) throw std::invalid_argument("nonuniform occupied band count");
        vbm = std::max(vbm, levels[no - 1]);
        cbm = std::min(cbm, levels[no]);
        mo.no = no;
        mo.occupations.push_back(weights);
        mo.occupied_levels.emplace_back(levels.begin(), levels.begin() + no);
        levels.erase(levels.begin(), levels.begin() + no);
        mo.empty.push_back(levels);
        const int width = window(levels, requested);
        mo.nv = std::max(width, mo.nv);
        CellIndex index;
        for (int j = 0; j < 3; ++j) index[j] = std::lround(kv.kvec_d[ik][j] * mesh.period[j]);
        mo.indices.push_back(mesh.index(index));
    }
    if (!(cbm > vbm)) throw std::invalid_argument("occupied and virtual bands overlap");
    // A single common upper bound is needed for batching. Recheck every
    // boundary after any extension so a second k point cannot lose its partner.
    for (bool changed = true; changed;)
    {
        changed = false;
        for (const Levels& e : mo.empty)
        {
            const int width = window(e, mo.nv);
            if (width > mo.nv)
            {
                mo.nv = width;
                changed = true;
            }
        }
    }
    mo.sampled.resize(nk);
    for (int k = 0; k < nk; ++k)
    {
        mo.empty[k].resize(mo.nv);
        const int m = mo.m;
        const int ik = mo.spin_k[k];
        Block c(size_t(m) * (mo.no + mo.nv));
        for (int j = 0; j < mo.no + mo.nv; ++j)
        {
            const int col = dist.icloc(j);
            if (col < 0) continue;
            for (int i = 0; i < dist.nrloc(); ++i)
            {
                const int mu = dist.irglb(i);
                c[mu + size_t(j) * m] = wf(ik, col, i);
            }
        }
        sum_matrix(c.data(), c.size(), comm);
        for (const Scalar& value : c)
            if (value.imag() != 0.) mo.real = false;
        // C^H S C = I for the converged generalized eigenvectors. H is a
        // covariant AO matrix, so no extra S or S^{-1} belongs in C^H H C.
        Block h(dist.size());
        RI_2D_Comm::add_Hexx(cell, kv, ik, 1., ex.Hexxs, pv, h.data());
        Block old(size_t(mo.nv) * mo.nv);
        for (int b = 0; b < mo.nv; ++b)
        {
            Block hc(dist.nrloc());
            for (int j = 0; j < dist.ncloc(); ++j)
                for (int i = 0; i < dist.nrloc(); ++i)
                    hc[i] += h[i + size_t(j) * dist.nrloc()] * c[dist.icglb(j) + size_t(b + mo.no) * m];
            for (int a = 0; a < mo.nv; ++a)
                for (int i = 0; i < dist.nrloc(); ++i)
                    old[a + size_t(b) * mo.nv] += std::conj(c[dist.irglb(i) + size_t(a + mo.no) * m]) * hc[i];
        }
        sum_matrix(old.data(), old.size(), comm);
        mo.old_k.push_back(std::move(old));
        mo.c.push_back(std::move(c));
    }
    return mo;
}

template<class T>
void check_state(const Orbitals& mo, const psi::Psi<T>& wf, const elecstate::ElecState& state,
                 const Parallel_Blkcyclic& dist, const Parallel::ParaWorld& world)
{
    double energy = 0.;
    double weight = 0.;
    double coefficient = 0.;
    const int nk = wf.get_nk();
    const int columns = dist.ncglb();
    const int nb = physical_bands(state.ekb, state.wg, nk, columns);
    for (size_t k = 0; k < mo.spin_k.size(); ++k)
    {
        const int ik = mo.spin_k[k];
        for (int b = 0; b < nb; ++b)
        {
            const double dw = std::abs(state.wg(ik, b) - mo.occupations[k][b]);
            weight = std::max(weight, dw);
            if (b < mo.no)
            {
                const double de = std::abs(state.ekb(ik, b) - mo.occupied_levels[k][b]);
                energy = std::max(energy, de);
            }
            const int col = dist.icloc(b);
            if (b >= mo.no + mo.nv || col < 0) continue;
            for (int j = 0; j < dist.nrloc(); ++j)
            {
                const double dc = std::abs(wf(ik, col, j) - mo.c[k][dist.irglb(j) + size_t(b) * mo.m]);
                coefficient = std::max(coefficient, dc);
            }
        }
    }
    Parallel::reduce_max(energy, world);
    Parallel::reduce_max(weight, world);
    Parallel::reduce_max(coefficient, world);
    if (!world.rank()) std::printf("RIRS_VIRTUAL_STATE,%.17g,%.17g,%.17g\n", energy, weight, coefficient);
}

inline void emit(const Orbitals& mo, const std::vector<Block>& op, const Augmentation* fit, const char* method,
                 const std::vector<int>& windows, double alpha)
{
    const double eta = fit ? fit->eta : -1.;
    const int trained = fit ? fit->bands : 0;
    for (size_t k = 0; k < op.size(); ++k)
    {
        Block h = op[k];
        if (fit)
            for (size_t j = 0; j < h.size(); ++j) h[j] += fit->correction[k][j];
        for (int request : windows)
        {
            const int n = window(mo.empty[k], request);
            const Levels e = spectrum(mo.empty[k], mo.old_k[k], h, n, alpha);
            for (int j = 0; j < n; ++j)
            {
                const int band = mo.no + j + 1;
                const double before = mo.empty[k][j] * ModuleBase::Ry_to_eV;
                const double after = e[j] * ModuleBase::Ry_to_eV;
                std::printf("RIRS_VIRTUAL,%s,%.9g,%d,%d,%d,%zu,%d,%.16g,%.16g\n",
                            method, eta, trained, request, n, k + 1, band, before, after);
            }
        }
    }
}

template<class CV>
void project(const Kernel& kernel, CV& cv, const Kernel::Basis& basis, Orbitals& mo,
             const Mesh& mesh, Options& opts, double alpha)
{
    const BlochExchange* bloch = kernel.bloch.get();
    const int p = bloch ? bloch->g.aux.back() : kernel.metric_width;
    int n = bloch ? bloch->points.size() : kernel.points.size();
    const Kernel::Basis& aux = kernel.screened(cv);
    const UnitCell& cell = *kernel.cell;
    const Geometry g(cell, cv, basis, aux, kernel.tail_width);
    std::vector<Block> op(mesh.count);
    std::vector<Row> points(cell.nat);
    std::unique_ptr<ImageGrid> images;
    RadialTable radial;
    if (bloch)
    {
        images.reset(new ImageGrid(g, mesh, false, kernel.config));
        radial = bloch->fit.radial;
    }
    double extra = 0.;
    if (!opts.fits.empty())
    {
        const double tic = projection_seconds();
        if (opts.alpha)
        {
            if (bloch)
                throw std::invalid_argument("RIRS_VIRTUAL_ALPHA requires a local Gamma grid");
            ReferenceGrid local(kernel.config.atomic_grid);
            int lp = 0;
            const Kernel::Basis& bare = cv.raw_basis(false);
            for (const Kernel::Basis::value_type& orbitals : bare)
            {
                const int l = int(orbitals.size()) - 1;
                lp = std::max(l, lp);
            }
            const Points sites = local.sample(g, basis, opts.alpha, lp, g.grid_radius, 0, 1, kernel.comm);
            const Row values = g.samples(sites, g.grid_radius, basis);
            const Block x(values.begin(), values.end());
            n = dimension(sites.size());
            mo.sample(x, n, 0);
        }
        else if (bloch) bloch_samples(mo, *bloch, basis);
        else
        {
            const Block x(kernel.x.begin(), kernel.x.end());
            mo.sample(x, n, 0);
        }
        extra += projection_seconds() - tic;
    }
    const int rank = bloch ? bloch->fit.rank : kernel.rank;
    const int ranks = bloch ? bloch->fit.size : kernel.ranks;
    distributed::ProcessGrid shape = distributed::fit_layout(rank, ranks, n, p);
    shape.comm = bloch ? bloch->fit.comm : kernel.comm;
    const size_t pairs = size_t(mesh.count) * mo.no * mo.nv;
    const int pair_rows = dimension(pairs);
    shape.local_block = std::max(shape.local_block, pair_rows);
    distributed::Grid grid(shape);
    for (int q = 0; q < mesh.count; ++q)
    {
        const Point& shift = mesh.transfers[q];
        Block t;
        std::vector<TransferPanel> panels(1);
        TransferPanel& panel = panels.front();
        if (bloch)
        {
            panel.q = q;
            panel.parts = mesh.opposite(q) == q ? 1 : 2;
            panel.weight = 1.;
            const bool complex_q = panel.parts == 2;
            const Kernel::Basis& bare = cv.raw_basis(false);
            build_potential(panel.field, radial.split, g, shift, complex_q, radial.sphere.reference,
                            images->centers, bare, radial.radial, false);
            t = transfer_metric(grid, cv, cell, shift, radial, p);
        }
        else t.assign(kernel.kernel.begin(), kernel.kernel.end());
        const std::function<Block(const Row&, int)> quadrature = [&](const Row& coefficients, int count) {
            Row rhs(size_t(count) * p);
            if (!bloch)
            {
                BlasHandle work;
                fine_rhs<false>(work.handle, basis, aux, g, coefficients, count, 0, 1, rhs, &points, false,
                                nullptr, nullptr, kernel.field, kernel.config, nullptr);
                return Block(rhs.begin(), rhs.end());
            }
            Buffer density;
            density.load(coefficients);
            panel.integral.clear();
            images->integrate(basis, aux, bloch->samples, panels, count, density, nullptr, nullptr);
            if (panel.parts == 1) return Block(panel.integral.begin(), panel.integral.end());
            Block values(size_t(count) * p);
            ImageGrid::unpack(panel.integral, values);
            return values;
        };
        const std::vector<Pair> ov = mo.pairs(mesh, q, false);
        Block v = pair_panel(mo, ov, mesh, q, p, quadrature, grid);
        transform_pairs(grid, v, t, p, CUBLAS_OP_N);
        accumulate(mo, v, p, 1., op);
        const char* request = std::getenv("RIRS_VIRTUAL_RESIDUAL");
        if (request && q == 0)
        {
            const double start = projection_seconds();
            try
            {
                if (bloch) throw std::invalid_argument("residual projection requires Gamma exchange");
                ResidualMesh mesh_fft;
                mesh_fft.prepare(request, g, mo, kernel.radial.split);
                const Kernel::Basis& bare = cv.raw_basis(false);
                const Block delta = residual_exchange(grid, kernel, basis, bare, g, mo, v, t, mesh_fft);
                if (!rank)
                {
                    Augmentation residual = {-1., mesh_fft.bands, 0., {delta}};
                    emit(mo, op, &residual, "B+", opts.windows, alpha);
                    const double elapsed = projection_seconds() - start;
                    std::printf("RIRS_VIRTUAL_RESIDUAL,%d,%.9g,%d,%.9g\n",
                                mesh_fft.side, mesh_fft.cutoff, mesh_fft.bands, elapsed);
                }
            }
            catch (const std::exception& error)
            {
                if (!rank) std::fprintf(stderr, "RI-V residual unavailable: %s\n", error.what());
            }
        }
        if (opts.fits.empty()) continue;
        const double tic = projection_seconds();
        const std::vector<Pair> oo = mo.pairs(mesh, q, true);
        Block o = integrals(mo, oo, mesh, q, p, quadrature);
        transform_pairs(grid, o, t, p, CUBLAS_OP_N);
        augment(grid, mo, n, p, oo, o, ov, v, opts.fits);
        extra += projection_seconds() - tic;
    }
    local_projection(grid.domain, [&]() {
        if (!rank) emit(mo, op, nullptr, "B", opts.windows, alpha);
    });
    if (rank) return;
    for (const Augmentation& fit : opts.fits)
    {
        const double tic = projection_seconds();
        emit(mo, op, &fit, "A", opts.windows, alpha);
        const double elapsed = projection_seconds() - tic;
        extra += elapsed;
        const double cost = fit.seconds + elapsed;
        std::printf("RIRS_VIRTUAL_FIT,%.9g,%d,%.9g\n", fit.eta, fit.bands, cost);
    }
    std::printf("RIRS_VIRTUAL_COST,%d,%d,%d,%d,%d,%d,%.9g\n", mo.no, mo.nv, mo.m, n, p, mesh.count, extra);
}
}
}

template<typename T, typename D>
void Exx_LRI_Interface<T, D>::virtual_bands(const K_Vectors& kv, const Parallel_Orbitals& pv,
                                            const elecstate::ElecState& state, const psi::Psi<T>& wf,
                                            const std::string& request) const
{
    using namespace rirs;
    // The caller checks SCF convergence, including success on the last update.
    if (!ri_rs || ri_rs->linear || !two_level_step || !info_global.separate_loop)
        throw std::invalid_argument("virtual bands require converged separate-loop RI-RS");
    const Kernel& kernel = *ri_rs;
    const MPI_Comm comm = kernel.bloch ? kernel.bloch->fit.comm : kernel.comm;
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("virtual bands", comm);
    const int spins = exx_ptr->Hexxs.size();
    if (spins != 1 && spins != 2) throw std::invalid_argument("virtual bands require collinear spin");
    const CellIndex one = {1, 1, 1};
    const Point gamma;
    const Mesh single(one, gamma);
    const Mesh& mesh = kernel.bloch ? kernel.bloch->mesh : single;
    const bands::Options settings(request, mesh.count);
    const int requested = *std::max_element(settings.windows.begin(), settings.windows.end());
    for (const bands::Augmentation& fit : settings.fits)
        if (fit.bands > requested) throw std::invalid_argument("training window exceeds projection window");
    const double start = bands::projection_seconds();
    if (!world.rank())
        std::printf("RIRS_VIRTUAL_BEGIN,%.17g,%.17g,%.17g\n", state.f_en.etot, state.f_en.exx, start);
    std::vector<bands::Orbitals> channels;
    for (int s = 0; s < spins; ++s)
    {
        bands::Orbitals mo = bands::extract(wf, state, kv, mesh, *kernel.cell, pv, *exx_ptr, requested, s, comm);
        channels.push_back(std::move(mo));
    }
    for (int s = 0; s < spins; ++s)
    {
        bands::Options opts = settings;
        bands::Orbitals& mo = channels[s];
        const int spin = s + 1;
        if (!world.rank())
        {
            std::printf("RIRS_VIRTUAL_SPIN,%d,%d,%d\n", spin, mo.no, mo.nv);
            if (requested > mo.nv)
                std::printf("RIRS_VIRTUAL_LIMIT,requested=%d,available=%d\n", requested, mo.nv);
        }
        bands::project(kernel, exx_ptr->exx_objs.begin()->second.cv, exx_ptr->lcaos, mo, mesh, opts, info_global.hybrid_alpha);
        bands::check_state(mo, wf, state, pv.para_2d(), world);
    }
    if (world.rank()) return;
    const double elapsed = bands::projection_seconds() - start;
    std::printf("RIRS_VIRTUAL_END,%.17g,%.17g,%.9g\n", state.f_en.etot, state.f_en.exx, elapsed);
    std::fflush(stdout);
}

namespace rirs
{
template <typename T>
void write_virtual_bands(const Exx_NAO<T>& exchange, const Exx_Info& info, const K_Vectors& kv,
                         const Parallel_Orbitals& pv, const elecstate::ElecState& state, const psi::Psi<T>* wf)
{
    if (!info.info_global.cal_exx) return;
    const MPI_Comm comm = pv.para_2d().comm();
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("virtual bands", comm);
    try
    {
        const char* request = bands::collective_option("RIRS_VIRTUAL_BANDS", world);
        if (!request || std::string(request) == "0") return;
        const bool fit = bands::collective_option("RIRS_VIRTUAL_FIT", world) != nullptr;
        const bool alpha = bands::collective_option("RIRS_VIRTUAL_ALPHA", world) != nullptr;
        const int ranks = world.size();
        bands::check_virtual_fit(ranks, fit, alpha);
        bands::collective_option("RIRS_VIRTUAL_RESIDUAL", world);
        if (!wf) throw std::invalid_argument("virtual bands require converged wavefunctions");
        if (info.info_ri.real_number) exchange.exd->virtual_bands(kv, pv, state, *wf, request);
        else exchange.exc->virtual_bands(kv, pv, state, *wf, request);
    }
    catch (const std::exception& error)
    {
        const std::string diagnostic = std::string("RI-RS virtual band output unavailable: ") + error.what();
        ModuleBase::WARNING_QUIT("write_virtual_bands", diagnostic);
    }
}

template void write_virtual_bands(const Exx_NAO<double>&, const Exx_Info&, const K_Vectors&,
                                  const Parallel_Orbitals&, const elecstate::ElecState&, const psi::Psi<double>*);
template void write_virtual_bands(const Exx_NAO<Complex>&, const Exx_Info&, const K_Vectors&,
                                  const Parallel_Orbitals&, const elecstate::ElecState&, const psi::Psi<Complex>*);
}
#endif
