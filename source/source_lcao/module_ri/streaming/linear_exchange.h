#ifndef ABACUS_RIRS_LINEAR_EXCHANGE_H
#define ABACUS_RIRS_LINEAR_EXCHANGE_H

#include "gamma_kernel.h"
#include "linear_solver.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_lcao/module_ri/conv_coulomb_pot_k.h"
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>

namespace rirs
{
namespace linear
{
struct LinearState
{
    typedef std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> Basis;
    LinearConfig cfg;
    LinearLayout layout;
    Basis aux_screened;
    const Basis* ao_basis = nullptr;
    double ao_cutoff = 0.0;
    std::unique_ptr<Geometry> base_geom;
    std::unique_ptr<Geometry> aux_geom;
    std::unique_ptr<ImageCells> aux_cells;
    SparseX sx;
    BlockPCGSolver solver;
    std::vector<Row> quad_cache;
    std::vector<Row> c_prev;
    std::vector<Row> y_prev;

    explicit LinearState(const LinearConfig& config) : cfg(config) {}

    void build_screened_aux(const Basis& bare, double omega)
    {
        const CoulombParam terms = short_range_terms(omega);
        aux_screened.resize(bare.size());
        for (size_t t = 0; t < bare.size(); ++t)
        {
            aux_screened[t].resize(bare[t].size());
            for (size_t l = 0; l < bare[t].size(); ++l)
            {
                for (const Numerical_Orbital_Lm& f : bare[t][l])
                {
                    const int nr = f.getNr();
                    const double dr = f.get_rab().back();
                    const double ratio = screened_mesh_ratio(nr, dr, omega, cfg.tail);
                    aux_screened[t][l].push_back(Conv_Coulomb_Pot_K::cal_orbs_ccp(f, terms, ratio));
                }
            }
        }
        for (ModuleBase::Sph_Bessel_Recursive::D2& table : ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool)
            table.release_workspace();
    }

    template<class CV, class Cell>
    void initialize(CV& cv, const Cell& cell, const Basis& basis, const Points& points,
                    int alpha, double cutoff, double omega, double base_tail_width,
                    const Basis& base_aux, RadialTable& radial, int rank, int size)
    {
        if (!(omega > 0.0))
            throw std::invalid_argument("RIRS_LINEAR requires screened exchange (omega > 0)");
        ao_basis = &basis;
        ao_cutoff = cutoff;
        const Basis& bare = cv.raw_basis(false);
        build_screened_aux(bare, omega);

        base_geom.reset(new Geometry(cell, cv, basis, base_aux, base_tail_width));
        const double full_tail = 0.4 / omega;
        aux_geom.reset(new Geometry(cell, cv, basis, aux_screened, full_tail));
        aux_cells.reset(new ImageCells(aux_geom->centers, std::max(cutoff, 8.0)));

        const GridPlan& plan = grid_plan();
        layout = LinearLayout::build(*base_geom, alpha, cutoff, cfg, plan.anchored, rank, size);

        std::vector<bool> needed(layout.nat, false);
        for (int blk_g : layout.local_blocks)
        {
            for (int a : layout.blocks[blk_g].atoms) needed[a] = true;
            for (int blk_h : layout.q_nbrs[blk_g])
            {
                for (int b : layout.blocks[blk_h].atoms) needed[b] = true;
            }
        }
        for (int c : layout.local_atoms)
        {
            for (int blk_g : layout.quad_nbrs[c])
            {
                for (int a : layout.blocks[blk_g].atoms) needed[a] = true;
            }
        }
        sx.build(*base_geom, points, cutoff, basis, layout, needed);

        sparse_fourier(cv, cell, layout, &solver.v_blocks, nullptr, false, radial);
        solver.factor_v_diagonals(layout);

        if (!rank)
        {
            const double frac = double(layout.c_total) / (double(layout.n) * double(layout.p));
            std::printf("RIRS_LINEAR_PREP,mode=%s,nblocks=%d,active=%zu,frac=%.6f,rq=%.4g,ro=%.4g,tail=%.4g\n",
                        layout.clustered ? "cell" : "atom", layout.nblocks, layout.c_total,
                        frac, cfg.rq, cfg.ro, cfg.tail);
        }
    }

    double exchange_spin(size_t spin, const Points& points, const Row& d, Row& h,
                         bool keep_y, MPI_Comm comm)
    {
        if (c_prev.size() <= spin) c_prev.resize(spin + 1);
        if (y_prev.size() <= spin) y_prev.resize(spin + 1);

        Row y_packed;
        linear_quadrature_pass(*base_geom, *aux_geom, *aux_cells, *ao_basis, aux_screened, points,
                               ao_cutoff, layout, sx, d, nullptr, &y_packed, nullptr, nullptr, quad_cache);
        sum_matrix(y_packed.data(), y_packed.size(), comm);
        if (keep_y) y_prev[spin] = y_packed;
        else Row().swap(y_prev[spin]);

        h.assign(size_t(layout.m) * layout.m, 0.0);
        const bool warm = (c_prev[spin].size() == layout.c_total);
        const double energy = solver.solve_and_differentiate(
            *base_geom, *ao_basis, points, ao_cutoff, layout, cfg, sx, d, y_packed,
            c_prev[spin], warm, cfg.tol, comm, &h, nullptr, nullptr);

        linear_quadrature_pass(*base_geom, *aux_geom, *aux_cells, *ao_basis, aux_screened, points,
                               ao_cutoff, layout, sx, d, &c_prev[spin], nullptr, &h, nullptr, quad_cache);
        sum_matrix(h.data(), h.size(), comm);
        return energy;
    }

    template<class CV, class Cell>
    void differentiate_spin(size_t spin, CV& cv, const Cell& cell, const Points& points,
                            const Row& d, bool strain, RadialTable& radial, MPI_Comm comm,
                            double spin_factor, Row& sum_forces)
    {
        if (c_prev.size() <= spin) c_prev.resize(spin + 1);
        if (y_prev.size() <= spin) y_prev.resize(spin + 1);

        Row y_packed;
        if (y_prev[spin].size() == layout.c_total) y_packed = y_prev[spin];
        else
        {
            linear_quadrature_pass(*base_geom, *aux_geom, *aux_cells, *ao_basis, aux_screened, points,
                                   ao_cutoff, layout, sx, d, nullptr, &y_packed, nullptr, nullptr, quad_cache);
            sum_matrix(y_packed.data(), y_packed.size(), comm);
        }

        Row forces(sum_forces.size(), 0.0);
        SparseBlocks m_blocks;
        const bool warm = (c_prev[spin].size() == layout.c_total);
        solver.solve_and_differentiate(
            *base_geom, *ao_basis, points, ao_cutoff, layout, cfg, sx, d, y_packed,
            c_prev[spin], warm, cfg.force_tol, comm, nullptr, &m_blocks, &forces);

        linear_quadrature_pass(*base_geom, *aux_geom, *aux_cells, *ao_basis, aux_screened, points,
                               ao_cutoff, layout, sx, d, &c_prev[spin], nullptr, nullptr, &forces, quad_cache);

        const Row dv = sparse_fourier(cv, cell, layout, nullptr, &m_blocks, strain, radial);
        for (size_t i = 0; i < sum_forces.size(); ++i)
            sum_forces[i] += spin_factor * (forces[i] - dv[i]);
    }
};
} // namespace linear
} // namespace rirs
#endif
