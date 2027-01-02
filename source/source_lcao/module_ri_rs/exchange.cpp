#include "exchange.h"
#include "rirs_backend.h"
#include "source_base/formatter.h"
#include "source_base/tool_quit.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_hamilt/module_xc/libxc_abacus.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include <chrono>
#include <cstdio>

namespace rirs
{
using namespace sparse;
namespace
{
// Preserve ABACUS's (l, zeta, m) ordering without copying radial tables.
NaoBySpecies atomic_basis(int types, const LCAO_Orbitals& orbitals)
{
    NaoBySpecies basis(types);
    for (int t = 0; t < types; ++t)
    {
        const Numerical_Orbital& phi = orbitals.Phi[t];
        const int nl = phi.getLmax()+1;
        basis[t].resize(nl);
        for (int l = 0; l < nl; ++l)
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
    constexpr double mesh_tol = 1.e-9;
    for (int k = 0; k < kv.get_nks(); ++k)
        for (int i = 0; i < 3; ++i)
        {
            const double scaled = kv.kvec_d[k][i] * dims[i];
            const double residual = scaled-std::round(scaled);
            if (std::abs(residual) > mesh_tol)
                ModuleBase::WARNING_QUIT("RI-RS", "Use a Gamma-centred mesh or exx_method libri.");
        }
    return dims;
}

double phase_factor(double, double exx_frac, double angle)
{
    return exx_frac * std::cos(angle);
}

Complex phase_factor(Complex, double exx_frac, double angle)
{
    return std::polar(exx_frac, angle);
}

#ifdef __LIBXC
void check_screened_xc(double alpha, double omega)
{
    const std::vector<int> ids = XC_Functional::get_func_id();
    const std::vector<std::vector<double>> params = XC_Functional_Libxc::ext_params_for(ids, alpha, omega);
    for (size_t i = 0; i < ids.size(); ++i)
    {
        const std::vector<double>& p = params[i];
        // HSE06 has separate HF and PBE ranges. CWP22 stores the range last.
        const bool hse = ids[i] == XC_HYB_GGA_XC_HSE06;
        const bool cwp = ids[i] == XC_GGA_X_ITYH || ids[i] == XC_GGA_C_LYPR;
        bool conflict = false;
        if (hse)
        {
            if (p.size() != 3) continue;
            const bool alpha_mismatch = p[0] != alpha;
            const bool omega_mismatch = p[1] != omega || p[2] != omega;
            conflict = alpha_mismatch || omega_mismatch;
        }
        else if (cwp)
        {
            if (p.empty()) continue;
            conflict = p.back() != omega;
        }
        if (conflict)
        {
            ModuleBase::WARNING_QUIT("RI-RS", "Conflicting Libxc screening parameters. Match xc_exch_ext or "
                                             "xc_corr_ext to exx_erfc_alpha and exx_erfc_omega.");
        }
    }
}
#endif
}

template<class T>
struct Exchange<T>::ExxState
{
    const UnitCell& cell;
    const K_Vectors& kv;
    const Parallel_Blkcyclic& pv;
    const Input_para& input;
    double exx_frac;
    double omega;
    int rank;
    int ranks;
    MPI_Comm comm;
    NaoBySpecies basis;
    Vec3List fit_points;
    std::unique_ptr<FitOptions> fit_opts;
    std::unique_ptr<AtomGeometry> geom;
    std::unique_ptr<BvkMesh> bvk;
    std::unique_ptr<AoTiling> ao_tiling;
    std::unique_ptr<FitDomains> domains;
    std::unique_ptr<FittedFock> fit_op;
    std::unique_ptr<AoFockRoute> dk_route;
    std::unique_ptr<FrozenDM> frozen_dm;
    RealArray k_spin_r[2];

    ExxState(const UnitCell& ucell, const K_Vectors& kpoints, const LCAO_Orbitals& orbitals,
          const Parallel_Blkcyclic& distribution, const Input_para& inp)
        : cell(ucell), kv(kpoints), pv(distribution), input(inp)
    {
        const CellIndex dims = periods(kv);
        bvk.reset(new BvkMesh(dims));
        const int nprow = pv.nrproc();
        const int npcol = pv.ncproc();
        rank = pv.irproc()*npcol+pv.icproc();
        ranks = nprow*npcol;
        comm = pv.comm();
        exx_frac = std::stod(inp.exx_erfc_alpha.front());
        omega = std::stod(inp.exx_erfc_omega.front());
        fit_opts.reset(new FitOptions(inp.exx_rirs_precision, omega, inp.exx_rirs_gpu_cache_mb));
        basis = atomic_basis(cell.ntype,orbitals);
        geom.reset(new AtomGeometry(cell,basis));
        const AtomGeometry& sites = *geom;
        const int alpha = inp.exx_rirs_alpha;
        fit_points = fit_sites(sites,basis,alpha,rank,ranks,comm);
        const int nao_cell = sites.ao.back();
        const BvkPeriod period = sparse::periods(*bvk,nao_cell);
        // A block boundary splits an AO shell only if it changes the KS owner.
        const int nb = pv.nb();
        int tile_width = nao_cell;
        if (nb < nao_cell)
        {
            constexpr int first_ao = 0;
            const int first_owner = pv.owner_processor(first_ao,first_ao);
            if (first_owner != pv.owner_processor(nb,nb)) tile_width = nb;
        }
        ao_tiling.reset(new AoTiling(period,sites.ao,tile_width,nprow,npcol));
        const ImageBins images(sites.centers,sites.grid_radius);
        domains.reset(new FitDomains(sites,*bvk,images,fit_points,alpha,*fit_opts));
        if (inp.cal_force || inp.cal_stress) frozen_dm.reset(new FrozenDM(*ao_tiling));
    }

    // Freeze the converged semilocal density only on the local fit supports.
    void fit_dm_metric(const DmReader& read_dm)
    {
        const std::chrono::steady_clock::time_point t_begin = std::chrono::steady_clock::now();
        const DmReader freeze_metric = [this,&read_dm](const std::vector<AOPair>& pairs,
                                                       const std::vector<int>& dm_offsets, RealArray& dm_r) {
            read_dm(pairs,dm_offsets,dm_r);
            if (frozen_dm) frozen_dm->freeze_dm(pairs,dm_offsets,dm_r);
        };
        const FitParams params{*bvk,input.exx_rirs_alpha,rank,ranks,comm,*ao_tiling,freeze_metric,*domains,*fit_opts,omega};
        const bool derivatives = bool(frozen_dm);
        fit_op = fit_fock(input.device,*geom,basis,fit_points,params,derivatives);
        const AoGraph& graph = fit_op->ao_graph();
        dk_route.reset(new AoFockRoute(graph,rank,comm));
        const std::vector<int>& dm_offsets = dk_route->offsets();
        fit_op->bind_dm_offsets(dm_offsets);
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - t_begin;
        if (!rank) std::printf("RI-RS setup %.9f s\n", elapsed.count());
    }
};

template<class T>
Exchange<T>::Exchange(const UnitCell& cell, const K_Vectors& kv, const LCAO_Orbitals& orbitals,
                      const Parallel_Blkcyclic& distribution, const Input_para& input)
{
    try
    {
        state.reset(new ExxState(cell,kv,orbitals,distribution,input));
    }
    catch (const std::exception& error)
    {
        const std::string reason = error.what();
        ModuleBase::WARNING_QUIT("RI-RS", reason);
    }
}

template<class T>
Exchange<T>::~Exchange() = default;

template<class T>
void Exchange<T>::compute_exx(const KSpinDM& dmk)
{
    try
    {
        ExxState& exx = *state;
        const int nk = exx.kv.get_nks();
        if (!exx.fit_op)
        {
            constexpr int all_spins = 1;
            constexpr int first_spin = 0;
            const SpinChannel average(exx.kv.isk,nk,all_spins,first_spin);
            const KToRealDM<T> avg_dm{*exx.ao_tiling,*exx.bvk,exx.cell,exx.kv,exx.pv,dmk,average};
            exx.fit_dm_metric(avg_dm);
        }
        const int nspin = exx.input.nspin;
        double trace = 0.;
        for (int spin = 0; spin < nspin; ++spin)
        {
            const SpinChannel channel(exx.kv.isk,nk,nspin,spin);
            const KToRealDM<T> read_dm{*exx.ao_tiling,*exx.bvk,exx.cell,exx.kv,exx.pv,dmk,channel};
            exx.dk_route->gather(read_dm);
            double* dm_k_buf = exx.dk_route->dm_k_buf();
            const size_t count = exx.dk_route->count();
            exx.fit_op->build_fock(dm_k_buf,count,spin);
            trace += exx.dk_route->scatter([&exx,spin](const std::vector<AOPair>&, const std::vector<int>&,
                                                       const RealArray& fock_r) {
                exx.k_spin_r[spin] = fock_r;
            });
        }
        // The screened Coulomb trace is in Ha. ABACUS accumulates energy in Ry.
        exx_energy_ry = exchange_scale(exx.exx_frac,nspin)*trace;
    }
    catch (const std::exception& error)
    {
        const std::string reason = error.what();
        ModuleBase::WARNING_QUIT("RI-RS", reason);
    }
}

template<class T>
void Exchange<T>::add_hk(int ik, T* hk) const
{
    const ExxState& exx = *state;
    if (!exx.dk_route) return;
    const std::vector<AOPair>& pairs = exx.dk_route->pairs();
    const int spin = exx.kv.isk[ik];
    const std::vector<int>& offsets = exx.dk_route->dm_offsets();
    const int ld = exx.pv.nrloc();
    std::vector<T> phases(exx.bvk->count);
    const T phase_type{};
    for (int r = 0; r < exx.bvk->count; ++r)
    {
        const CellIndex& shift = exx.bvk->cells[r];
        const Vec3d image(shift[0],shift[1],shift[2]);
        const double angle = ModuleBase::TWO_PI*(exx.kv.kvec_d[ik]*image);
        phases[r] = phase_factor(phase_type, exx.exx_frac, angle);
    }
    for (size_t n = 0; n < pairs.size(); ++n)
    {
        const AOPair& ao_pair = pairs[n];
        const AoTile& bra_tile = exx.ao_tiling->ao_tiles[ao_pair.i];
        const AoTile& ket_tile = exx.ao_tiling->ao_tiles[ao_pair.j];
        const int row = exx.pv.irloc(bra_tile.begin);
        const int col = exx.pv.icloc(ket_tile.begin);
        const double* tile = exx.k_spin_r[spin].data()+offsets[n];
        for (int j = 0; j < ket_tile.width; ++j)
            for (int i = 0; i < bra_tile.width; ++i)
                hk[row+i+size_t(ld)*(col+j)] += phases[ao_pair.cell]*tile[i+bra_tile.width*j];
    }
}

template<class T>
void Exchange<T>::iter_init(const KSpinDM& dmk)
{
    if (exx_cycle && !state->input.exx_separate_loop) compute_exx(dmk);
}

template<class T>
ExxStep Exchange<T>::next_exx_cycle(const KSpinDM& dmk, int iter, double energy, double scf_thr_ev)
{
    const Input_para& inp = state->input;
    const double delta_ry = energy-prev_etot_ry;
    const double delta_ev = std::abs(delta_ry)*ModuleBase::Ry_to_eV;
    const ExxStep step = outer_step(exx_cycle, inp.exx_hybrid_step, inp.exx_separate_loop, iter, delta_ev, scf_thr_ev);
    if (step == ExxStep::Limit && !state->rank)
    {
        const std::string warning = FmtCore::format(
            "RI-RS EXX outer loop reached exx_hybrid_step = %d without convergence. "
            "Last inner iterations = %d. |dE| = %.9g eV, threshold = %.9g eV.",
            inp.exx_hybrid_step, iter, delta_ev, scf_thr_ev);
        const char* message = warning.c_str();
        std::puts(message);
        ModuleBase::WARNING("RI-RS", warning);
    }
    if (step != ExxStep::Repeat) return step;
    if (!exx_cycle)
    {
        XC_Functional::set_xc_type(state->cell.atoms[0].ncpp.xc_func);
#ifdef __LIBXC
        check_screened_xc(state->exx_frac, state->omega);
#endif
    }
    if (inp.exx_separate_loop) compute_exx(dmk);
    prev_etot_ry = energy;
    ++exx_cycle;
    return step;
}

template<class T>
void Exchange<T>::exx_derivatives(ModuleBase::matrix& force, ModuleBase::matrix& stress)
{
    try
    {
        const std::chrono::steady_clock::time_point t_begin = std::chrono::steady_clock::now();
        ExxState& exx = *state;
        if (!exx.fit_op || !exx.frozen_dm)
        {
            ModuleBase::WARNING_QUIT("RI-RS", "No fitted exchange for forces or stress. "
                                             "Converge the initial semilocal SCF first or increase scf_nmax.");
        }
        const DmReader frozen_src = std::ref(*exx.frozen_dm);
        const FitParams params{*exx.bvk,exx.input.exx_rirs_alpha,exx.rank,exx.ranks,exx.comm,*exx.ao_tiling,
                                   frozen_src,*exx.domains,*exx.fit_opts,exx.omega};
        const int nat = exx.cell.nat;
        const int dofs = 3*nat;
        const size_t count = dofs + (exx.input.cal_stress ? 9 : 0);
        RealArray gradient(count);
        exx.fit_op->fock_adjoint(*exx.geom,exx.fit_points,params,gradient);
        const double scale = exchange_scale(exx.exx_frac,exx.input.nspin);
        // Positions in Bohr give forces in Ry/Bohr after the Ha-to-Ry scaling.
        force.create(nat,3);
        for (int i = 0; i < dofs; ++i) force.c[i] = scale*gradient[i];
        if (exx.input.cal_stress)
        {
            // Upper-triangular strain derivatives divided by volume give Ry/Bohr^3.
            stress.create(3,3);
            for (int i = 0; i < 3; ++i)
                for (int j = i; j < 3; ++j)
                    stress(i,j) = stress(j,i) = scale*gradient[dofs+3*i+j]/exx.cell.omega;
        }
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - t_begin;
        if (!exx.rank) std::printf("RI-RS adjoint %.9f s\n", elapsed.count());
    }
    catch (const std::exception& error)
    {
        const std::string reason = error.what();
        ModuleBase::WARNING_QUIT("RI-RS", reason);
    }
}

template class Exchange<double>;
template class Exchange<Complex>;
}
