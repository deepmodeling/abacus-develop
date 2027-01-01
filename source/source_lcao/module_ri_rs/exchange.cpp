#include "exchange.h"
#include "rirs_backend.h"
#include "source_base/tool_quit.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include <chrono>

namespace rirs
{
using namespace sparse;
namespace
{
// Preserve ABACUS's (l, zeta, m) ordering without copying radial tables.
Orbitals atomic_basis(int types, const LCAO_Orbitals& orbitals)
{
    Orbitals basis(types);
    for (int t = 0; t < types; ++t)
    {
        const Numerical_Orbital& phi = orbitals.Phi[t];
        basis[t].resize(phi.getLmax()+1);
        for (int l = 0; l <= phi.getLmax(); ++l)
            for (int n = 0; n < phi.getNchi(l); ++n)
                basis[t][l].push_back(&phi.PhiLN(l,n));
    }
    return basis;
}

CellIndex periods(const K_Vectors& kv)
{
    // The real part accounts for time reversal only, not space-group rotations.
    if (ModuleSymmetry::Symmetry::symm_flag == 1)
    {
        const int full = kv.get_nkstot_nospin();
        const int nspin = kv.get_spin_mult();
        const bool reduced = kv.get_nkstot() < full * nspin;
        bool merged_star = false;
        for (size_t ik = 0; ik < kv.kstars.size(); ++ik)
        {
            if (kv.kstars[ik].size() > 1)
            {
                merged_star = true;
                break;
            }
        }
        if (reduced || merged_star)
        {
            ModuleBase::WARNING_QUIT("RI-RS", "Crystal k-point reduction is unsupported. "
                                              "Use symmetry 0, symmetry -1 or exx_method libri.");
        }
    }
    CellIndex dims{1,1,1};
    if (kv.get_is_mp())
        for (int i = 0; i < 3; ++i) dims[i] = kv.nmp[i];
    constexpr double tolerance = 1.e-9;
    for (int k = 0; k < kv.get_nks(); ++k)
        for (int i = 0; i < 3; ++i)
        {
            const double scaled = kv.kvec_d[k][i] * dims[i];
            if (std::abs(scaled-std::round(scaled)) > tolerance)
                ModuleBase::WARNING_QUIT("RI-RS", "Use a Gamma-centred mesh or exx_method libri.");
        }
    return dims;
}

double phase_factor(double, double fraction, double angle)
{
    return fraction * std::cos(angle);
}

Complex phase_factor(Complex, double fraction, double angle)
{
    return std::polar(fraction, angle);
}
}

template<class T>
struct Exchange<T>::Model
{
    const UnitCell& cell;
    const K_Vectors& kv;
    const Parallel_Blkcyclic& pv;
    const Input_para& input;
    double fraction;
    double omega;
    int rank;
    int ranks;
    MPI_Comm comm;
    Orbitals basis;
    Points points;
    std::unique_ptr<StaticOptions> options;
    std::unique_ptr<Geometry> geometry;
    std::unique_ptr<Mesh> mesh;
    std::unique_ptr<Shells> shells;
    std::unique_ptr<SharedSupport> support;
    std::unique_ptr<FittedExchange> grid;
    std::unique_ptr<AOExchange> blocks;
    std::unique_ptr<FrozenBlocks> frozen;
    Row projected[2];

    Model(const UnitCell& ucell, const K_Vectors& kpoints, const LCAO_Orbitals& orbitals,
          const Parallel_Blkcyclic& distribution, const Input_para& inp)
        : cell(ucell), kv(kpoints), pv(distribution), input(inp)
    {
        const CellIndex dims = periods(kv);
        mesh.reset(new Mesh(dims));
        rank = pv.irproc()*pv.ncproc()+pv.icproc();
        ranks = pv.nrproc()*pv.ncproc();
        comm = pv.comm();
        fraction = std::stod(inp.exx_erfc_alpha.front());
        omega = std::stod(inp.exx_erfc_omega.front());
        options.reset(new StaticOptions(inp.exx_rirs_precision, omega, inp.exx_rirs_gpu_cache_mb));
        basis = atomic_basis(cell.ntype,orbitals);
        geometry.reset(new Geometry(cell,basis));
        const Geometry& g = *geometry;
        const int alpha = inp.exx_rirs_alpha;
        points = interpolate(g,basis,alpha,rank,ranks,comm);
        const Period period = sparse::periods(*mesh,g.ao.back());
        // A block boundary splits an AO shell only if it changes the KS owner.
        const int nb = pv.nb();
        const bool split = nb < period.m && pv.owner_processor(0,0) != pv.owner_processor(nb,nb);
        const int block = split ? nb : period.m;
        shells.reset(new Shells(period,g.ao,block,pv.nrproc(),pv.ncproc()));
        const ImageCells images(g.centers,g.grid_radius);
        support.reset(new SharedSupport(g,*mesh,images,points,alpha,*options));
        if (inp.cal_force || inp.cal_stress) frozen.reset(new FrozenBlocks(*shells));
    }

    // Freeze the converged semilocal density only on the local fit supports.
    void fit(const Source& source)
    {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        const Source metric = [&](const std::vector<AOPair>& pairs, const std::vector<int>& start, Row& d) {
            source(pairs,start,d);
            if (frozen) frozen->capture(pairs,start,d);
        };
        const FitParameters params{*mesh,input.exx_rirs_alpha,rank,ranks,comm,*shells,metric,*support,*options,omega};
        const bool derivatives = bool(frozen);
        grid = fit_exchange(input.device,*geometry,basis,points,params,derivatives);
        blocks.reset(new AOExchange(grid->graph(),rank,comm));
        grid->bind(blocks->offsets());
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
        if (!rank) std::printf("RI-RS setup %.9f s\n", elapsed.count());
    }
};

template<class T>
Exchange<T>::Exchange(const UnitCell& cell, const K_Vectors& kv, const LCAO_Orbitals& orbitals,
                      const Parallel_Blkcyclic& distribution, const Input_para& input)
try
{
    model.reset(new Model(cell,kv,orbitals,distribution,input));
}
catch (const std::exception& error)
{
    const std::string reason = error.what();
    ModuleBase::WARNING_QUIT("RI-RS", reason);
}

template<class T>
Exchange<T>::~Exchange() = default;

template<class T>
void Exchange<T>::compute_exx(const Density& density)
try
{
    Model& m = *model;
    const int nk = m.kv.get_nks();
    if (!m.grid)
    {
        const SpinChannel average(m.kv.isk,nk,1,0);
        const KDensity<T> metric{*m.shells,*m.mesh,m.cell,m.kv,m.pv,density,average};
        m.fit(metric);
    }
    const int nspin = m.input.nspin;
    double trace = 0.;
    for (int spin = 0; spin < nspin; ++spin)
    {
        const SpinChannel channel(m.kv.isk,nk,nspin,spin);
        const KDensity<T> source{*m.shells,*m.mesh,m.cell,m.kv,m.pv,density,channel};
        m.blocks->gather(source);
        double* buffer = m.blocks->buffer();
        const size_t count = m.blocks->count();
        m.grid->exchange(buffer,count,spin);
        trace += m.blocks->scatter([&](const std::vector<AOPair>&, const std::vector<int>&, const Row& k) {
            m.projected[spin] = k;
        });
    }
    exchange_energy = exchange_scale(m.fraction,nspin)*trace;
}
catch (const std::exception& error)
{
    const std::string reason = error.what();
    ModuleBase::WARNING_QUIT("RI-RS", reason);
}

template<class T>
void Exchange<T>::add_hk(int ik, T* hk) const
{
    const Model& m = *model;
    if (!m.blocks) return;
    const std::vector<AOPair>& pairs = m.blocks->pairs();
    const int spin = m.kv.isk[ik];
    const std::vector<int>& offsets = m.blocks->start();
    const int ld = m.pv.nrloc();
    std::vector<T> phases(m.mesh->count);
    for (int r = 0; r < m.mesh->count; ++r)
    {
        const CellIndex& shift = m.mesh->cells[r];
        const Point image(shift[0],shift[1],shift[2]);
        const double angle = ModuleBase::TWO_PI*(m.kv.kvec_d[ik]*image);
        phases[r] = phase_factor(T(), m.fraction, angle);
    }
    for (size_t n = 0; n < pairs.size(); ++n)
    {
        const AOPair& p = pairs[n];
        const Shell& a = m.shells->pieces[p.i];
        const Shell& b = m.shells->pieces[p.j];
        const int row = m.pv.irloc(a.begin);
        const int col = m.pv.icloc(b.begin);
        const double* tile = m.projected[spin].data()+offsets[n];
        for (int j = 0; j < b.width; ++j)
            for (int i = 0; i < a.width; ++i)
                hk[row+i+size_t(ld)*(col+j)] += phases[p.cell]*tile[i+a.width*j];
    }
}

template<class T>
void Exchange<T>::iter_init(const Density& density)
{
    if (outer && !model->input.exx_separate_loop) compute_exx(density);
}

template<class T>
bool Exchange<T>::advance_exx_loop(const Density& density, int iter, double energy, double threshold)
{
    const Input_para& inp = model->input;
    if (outer)
    {
        const double delta = std::abs(energy-previous_energy)*ModuleBase::Ry_to_eV;
        if (!inp.exx_separate_loop || iter == 1 || delta < threshold || outer == inp.exx_hybrid_step)
            return true;
    }
    else XC_Functional::set_xc_type(model->cell.atoms[0].ncpp.xc_func);
    if (inp.exx_separate_loop) compute_exx(density);
    previous_energy = energy;
    ++outer;
    return false;
}

template<class T>
void Exchange<T>::compute_force_stress(ModuleBase::matrix& force, ModuleBase::matrix& stress)
try
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    Model& m = *model;
    if (!m.grid || !m.frozen)
    {
        ModuleBase::WARNING_QUIT("RI-RS", "No fitted exchange for forces or stress. "
                                         "Converge the initial semilocal SCF first or increase scf_nmax.");
    }
    const Source metric = std::ref(*m.frozen);
    const FitParameters params{*m.mesh,m.input.exx_rirs_alpha,m.rank,m.ranks,m.comm,*m.shells,
                               metric,*m.support,*m.options,m.omega};
    const int nat = m.cell.nat;
    const int dofs = 3*nat;
    const size_t count = dofs + (m.input.cal_stress ? 9 : 0);
    Row gradient(count);
    m.grid->adjoint(*m.geometry,m.points,params,gradient);
    const double scale = exchange_scale(m.fraction,m.input.nspin);
    force.create(nat,3);
    for (int i = 0; i < dofs; ++i) force.c[i] = scale*gradient[i];
    if (m.input.cal_stress)
    {
        // Match the upper-triangular strain convention of the LCAO Pulay terms.
        stress.create(3,3);
        for (int i = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j)
                stress(i,j) = stress(j,i) = scale*gradient[dofs+3*i+j]/m.cell.omega;
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    if (!m.rank) std::printf("RI-RS adjoint %.9f s\n", elapsed.count());
}
catch (const std::exception& error)
{
    const std::string reason = error.what();
    ModuleBase::WARNING_QUIT("RI-RS", reason);
}

template class Exchange<double>;
template class Exchange<Complex>;
}
