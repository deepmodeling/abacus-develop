#include "vnl_pw.h"

#include "source_base/clebsch_gordan_coeff.h"
#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/parameter.h"
#include "vnl_pw_qrad.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace
{
// A radial beta channel owns a contiguous shell of 2l+1 real harmonics.
// The local magnetic index is the offset within that shell.
struct BetaShell
{
    int beta;
    int first;
    int l;
    double j;
};

std::vector<BetaShell> index_shells(pseudopot_cell_vnl &vnl, const int type, const Atom_pseudo &pp)
{
    std::vector<BetaShell> shells;
    int first = 0;
    for (int beta = 0; beta < pp.nbeta; ++beta)
    {
        const int l = pp.lll[beta];
        const BetaShell shell = {beta, first, l, pp.jjj[beta]};
        shells.push_back(shell);
        for (int offset = 0; offset <= 2 * l; ++offset)
        {
            const int channel = first + offset;
            vnl.indv(type, channel) = beta;
            vnl.nhtol(type, channel) = l;
            vnl.nhtolm(type, channel) = l * l + offset;
            vnl.nhtoj(type, channel) = shell.j;
        }
        first += 2 * l + 1;
    }
    return shells;
}

void spin_orbit_block(
    ModuleBase::ComplexArray &bare,
    Soc &soc,
    const int type,
    const BetaShell &a,
    const BetaShell &b,
    const double coupling)
{
    const double delta_j = a.j - b.j;
    if (std::abs(delta_j) >= 1e-7)
    {
        return;
    }
    for (int block = 0; block < 4; ++block)
    {
        const int spin = block / 2;
        const int other = block % 2;
        for (int ma = 0; ma <= 2 * a.l; ++ma)
        {
            const int i = a.first + ma;
            for (int mb = 0; mb <= 2 * b.l; ++mb)
            {
                const int j = b.first + mb;
                soc.set_fcoef(a.l, b.l, spin, other, ma, mb, a.j, b.j, type, i, j);
                std::complex<double> &rotation = soc.fcoef(type, spin, other, i, j);
                bare(block, type, i, j) = coupling * rotation;
                // The rotation itself acts within one radial shell. D can
                // couple distinct radial functions with the same l and j.
                if (a.beta != b.beta)
                {
                    rotation = 0.0;
                }
            }
        }
    }
}

void build_bare_blocks(
    pseudopot_cell_vnl &vnl,
    Soc &soc,
    const int type,
    const Atom_pseudo &pp,
    const bool spinor)
{
    const std::vector<BetaShell> shells = index_shells(vnl, type, pp);
    for (const BetaShell &a : shells)
    {
        for (const BetaShell &b : shells)
        {
            if (a.l != b.l)
            {
                continue;
            }
            const double coupling = pp.dion(a.beta, b.beta);
            if (spinor && pp.has_so)
            {
                spin_orbit_block(vnl.dvan_so, soc, type, a, b, coupling);
                continue;
            }

            // A scalar radial operator is the identity on the angular
            // subspace, and on both spin components in a spinor basis.
            for (int m = 0; m <= 2 * a.l; ++m)
            {
                const int i = a.first + m;
                const int j = b.first + m;
                if (spinor)
                {
                    vnl.dvan_so(0, type, i, j) = coupling;
                    vnl.dvan_so(3, type, i, j) = coupling;
                }
                else
                {
                    vnl.dvan(type, i, j) = coupling;
                }
            }
        }
    }
}

// Orthogonality leaves only the monopole at zero momentum. The radial
// transform includes 4*pi/Omega, while the overlap is a cell integral.
// Every rank owns these tables, independently of the FFT partition.
void build_overlap(
    pseudopot_cell_vnl &vnl,
    const UnitCell &cell,
    const bool spinor,
    const Fcoef &rotation)
{
    const double volume_factor = cell.omega / ModuleBase::FOUR_PI;
    vnl.qq_nt.zero_out();
    vnl.qq_so.zero_out();
    for (int type = 0; type < cell.ntype; ++type)
    {
        const Atom_pseudo &pp = cell.atoms[type].ncpp;
        if (!pp.tvanp || pp.nqlc == 0)
        {
            continue;
        }
        for (int i = 0; i < pp.nh; ++i)
        {
            const int beta = vnl.indv(type, i);
            for (int j = 0; j < pp.nh; ++j)
            {
                if (vnl.nhtolm(type, i) != vnl.nhtolm(type, j))
                {
                    continue;
                }
                const int other = vnl.indv(type, j);
                const int pair = pw::uspp::radial_pair(beta, other);
                const double integral = volume_factor * vnl.qrad(type, 0, pair, 0);
                vnl.qq_nt(type, i, j) = integral;
                if (!spinor)
                {
                    continue;
                }
                if (!pp.has_so)
                {
                    vnl.qq_so(type, 0, i, j) = integral;
                    vnl.qq_so(type, 3, i, j) = integral;
                    continue;
                }
                for (int block = 0; block < 4; ++block)
                {
                    const int left = block / 2;
                    const int right = block % 2;
                    for (int row = 0; row < pp.nh; ++row)
                    {
                        for (int col = 0; col < pp.nh; ++col)
                        {
                            const std::complex<double> up =
                                rotation(type, left, 0, row, i) * rotation(type, 0, right, j, col);
                            const std::complex<double> down =
                                rotation(type, left, 1, row, i) * rotation(type, 1, right, j, col);
                            vnl.qq_so(type, block, row, col) += integral * (up + down);
                        }
                    }
                }
            }
        }
    }
}
} // namespace

void pseudopot_cell_vnl::init_vnl(UnitCell &cell, const ModulePW::PW_Basis *rho_basis)
{
    ModuleBase::TITLE("pseudopot_cell_vnl", "init_vnl");
    ModuleBase::timer::start("ppcell_vnl", "init_vnl");

    static_cast<void>(rho_basis); // The G=0 overlap comes directly from the radial table.
    table_dq_ = PARAM.globalv.dq;
    if (!std::isfinite(table_dq_) || table_dq_ <= 0.0)
    {
        ModuleBase::WARNING_QUIT("init_vnl", "Radial projector table spacing must be finite and positive.");
    }
    ++table_version_;
    omega_old = cell.omega;
    const bool spinor = PARAM.inp.lspinorb;
    if (spinor && nhm > 0)
    {
        soc.fcoef.create(cell.ntype, nhm, nhm);
        soc.rot_ylm(lmaxkb);
    }

    dvan.zero_out();
    dvan_so.zero_out();
    bool has_augmentation = false;
    std::vector<int> next(cell.ntype);
    int offset = 0;
    for (int type = 0; type < cell.ntype; ++type)
    {
        Atom_pseudo &pp = cell.atoms[type].ncpp;
        next[type] = offset;
        offset += pp.nh * cell.atoms[type].na;
        build_bare_blocks(*this, soc, type, pp, spinor);
        if (pp.tvanp && pp.nbeta > 0)
        {
            // A local-only channel can increase the file's declared lmax.
            const int available = std::min(pp.nqlc, lmaxq);
            pp.nqlc = std::max(0, available);
            has_augmentation = true;
        }
    }

    indv_ijkb0.resize(cell.nat);
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const int type = cell.iat2it[atom];
        indv_ijkb0[atom] = next[type];
        next[type] += cell.atoms[type].ncpp.nh;
    }
    if (has_augmentation)
    {
        const int channels = lmaxkb + 1;
        ModuleBase::Clebsch_Gordan::clebsch_gordan(channels, ap, lpx, lpl);
        compute_qrad(cell);
        build_overlap(*this, cell, spinor, soc.fcoef);
    }

    this->fill_vnl_table(cell);
    if (this->use_gpu_)
    {
        if (PARAM.globalv.has_float_data)
        {
            castmem_d2s_h2d_op()(this->s_indv, this->indv.c, this->indv.nr * this->indv.nc);
            castmem_d2s_h2d_op()(this->s_nhtol, this->nhtol.c, this->nhtol.nr * this->nhtol.nc);
            castmem_d2s_h2d_op()(this->s_nhtolm, this->nhtolm.c, this->nhtolm.nr * this->nhtolm.nc);
            castmem_d2s_h2d_op()(this->s_tab, this->tab.ptr, this->tab.getSize());
            if (this->nhm > 0)
            {
                castmem_d2s_h2d_op()(this->s_qq_nt, this->qq_nt.ptr, this->qq_nt.getSize());
                castmem_z2c_h2d_op()(this->c_qq_so, this->qq_so.ptr, this->qq_so.getSize());
            }
        }
        // Always keep the double buffer in sync for force/stress.
        if (this->nhm > 0)
        {
            syncmem_z2z_h2d_op()(this->z_qq_so, this->qq_so.ptr, this->qq_so.getSize());
        }
        // Even when the single precision flag is enabled,
        // these variables are utilized in the Force/Stress calculation as well.
        // modified by denghuilu at 2023-05-15
        syncmem_d2d_h2d_op()(this->d_indv, this->indv.c, this->indv.nr * this->indv.nc);
        syncmem_d2d_h2d_op()(this->d_nhtol, this->nhtol.c, this->nhtol.nr * this->nhtol.nc);
        syncmem_d2d_h2d_op()(this->d_nhtolm, this->nhtolm.c, this->nhtolm.nr * this->nhtolm.nc);
        syncmem_d2d_h2d_op()(this->d_tab, this->tab.ptr, this->tab.getSize());
        if (this->nhm > 0)
        {
            syncmem_d2d_h2d_op()(this->d_qq_nt, this->qq_nt.ptr, this->qq_nt.getSize());
        }
    }
    else
    {
        if (PARAM.globalv.has_float_data)
        {
            castmem_d2s_h2h_op()(this->s_indv, this->indv.c, this->indv.nr * this->indv.nc);
            castmem_d2s_h2h_op()(this->s_nhtol, this->nhtol.c, this->nhtol.nr * this->nhtol.nc);
            castmem_d2s_h2h_op()(this->s_nhtolm, this->nhtolm.c, this->nhtolm.nr * this->nhtolm.nc);
            castmem_d2s_h2h_op()(this->s_tab, this->tab.ptr, this->tab.getSize());
            if (this->nhm > 0)
            {
                castmem_d2s_h2h_op()(this->s_qq_nt, this->qq_nt.ptr, this->qq_nt.getSize());
                castmem_z2c_h2h_op()(this->c_qq_so, this->qq_so.ptr, this->qq_so.getSize());
            }
        }
        // There's no need to synchronize double precision pointers while in a CPU environment.
    }
    ModuleBase::timer::end("ppcell_vnl", "init_vnl");
    GlobalV::ofs_running << "\n Init Non-Local-Pseudopotential done." << std::endl;
    return;
}
