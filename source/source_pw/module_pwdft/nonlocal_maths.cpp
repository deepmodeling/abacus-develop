#include "nonlocal_maths.h"

#include "source_base/constants.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace hamilt
{

namespace
{

struct SolidHarmonicTables
{
    std::size_t num_l = 0;
    std::vector<double> norm0;
    std::vector<double> normm;
    std::vector<double> diag_pi;
    std::vector<double> sub_coeff;
    std::vector<double> a_coeff;
    std::vector<double> b_coeff;
};

struct SolidHarmonicPoint
{
    int ig = 0;
    int ngy = 0;
    double inv_r = 0.0;
    double u_ipol = 0.0;
    double c_cur = 1.0;
    double s_cur = 0.0;
    double dc = 0.0;
    double ds = 0.0;
};

int resolve_lmax_from_nylm(const int nylm)
{
    const double nylm_double = static_cast<double>(nylm);
    const double root = std::sqrt(nylm_double);
    const double rounded = root + 0.5;
    const int lmax = static_cast<int>(std::floor(rounded)) - 1;
    const std::int64_t dim = static_cast<std::int64_t>(lmax) + 1;
    const std::int64_t nylm64 = static_cast<std::int64_t>(nylm);
    if (lmax < 0 || dim * dim != nylm64)
    {
        ModuleBase::WARNING_QUIT("Nonlocal_maths::dylmr2", "nylm must be a positive perfect square (lmax + 1)^2.");
    }
    return lmax;
}

SolidHarmonicTables build_solid_harmonic_tables(const int lmax)
{
    SolidHarmonicTables tables;
    const std::size_t num_l = static_cast<std::size_t>(lmax + 1);
    const std::size_t coeff_size = num_l * num_l;
    tables.num_l = num_l;
    tables.norm0.assign(num_l, 0.0);
    tables.normm.assign(num_l, 0.0);
    tables.diag_pi.assign(num_l, 0.0);
    tables.sub_coeff.assign(num_l, 0.0);
    tables.a_coeff.assign(coeff_size, 0.0);
    tables.b_coeff.assign(coeff_size, 0.0);

    for (int l = 0; l <= lmax; ++l)
    {
        const std::size_t idx = static_cast<std::size_t>(l);
        const double two_l_plus_1 = static_cast<double>(2 * l + 1);
        const double ratio0 = two_l_plus_1 / ModuleBase::FOUR_PI;
        const double ratiom = two_l_plus_1 / ModuleBase::TWO_PI;
        tables.norm0[idx] = std::sqrt(ratio0);
        tables.normm[idx] = std::sqrt(ratiom);
        tables.sub_coeff[idx] = std::sqrt(two_l_plus_1);
    }

    tables.diag_pi[0] = 1.0;
    for (int m = 1; m <= lmax; ++m)
    {
        const std::size_t cur = static_cast<std::size_t>(m);
        const std::size_t prev = cur - 1;
        const double ratio = static_cast<double>(2 * m - 1) / static_cast<double>(2 * m);
        tables.diag_pi[cur] = -std::sqrt(ratio) * tables.diag_pi[prev];
    }

    for (int m = 0; m <= lmax; ++m)
    {
        for (int l = m + 2; l <= lmax; ++l)
        {
            const std::size_t pos = static_cast<std::size_t>(l) * num_l + static_cast<std::size_t>(m);
            const double denom = static_cast<double>((l - m) * (l + m));
            const double num_b = static_cast<double>((l - m - 1) * (l + m - 1));
            const double b_ratio = num_b / denom;
            tables.a_coeff[pos] = static_cast<double>(2 * l - 1) / std::sqrt(denom);
            tables.b_coeff[pos] = std::sqrt(b_ratio);
        }
    }

    return tables;
}

void advance_azimuthal_harmonics(
    const int m,
    const int ipol,
    const double ux,
    const double uy,
    SolidHarmonicPoint &pt)
{
    const double c_prev = pt.c_cur;
    const double s_prev = pt.s_cur;
    pt.c_cur = ux * c_prev - uy * s_prev;
    pt.s_cur = uy * c_prev + ux * s_prev;

    const double m_double = static_cast<double>(m);
    if (ipol == 0)
    {
        pt.dc = m_double * c_prev;
        pt.ds = m_double * s_prev;
    }
    else if (ipol == 1)
    {
        pt.dc = -m_double * s_prev;
        pt.ds = m_double * c_prev;
    }
    else
    {
        pt.dc = 0.0;
        pt.ds = 0.0;
    }
}

template <typename FPTYPE>
void store_solid_harmonic_derivative(
    const int l,
    const int m,
    const double pi_val,
    const double dpi_val,
    const SolidHarmonicTables &tables,
    const SolidHarmonicPoint &pt,
    FPTYPE *dylm)
{
    const std::size_t stride = static_cast<std::size_t>(pt.ngy);
    const std::size_t col = static_cast<std::size_t>(pt.ig);
    const std::size_t l_idx = static_cast<std::size_t>(l);
    const double l_double = static_cast<double>(l);
    const std::size_t base_lm = static_cast<std::size_t>(l * l);

    if (m == 0)
    {
        const double norm0_l = tables.norm0[l_idx];
        const double y_val = norm0_l * pi_val;
        const double dr_val = norm0_l * dpi_val;
        const double dy_val = pt.inv_r * (dr_val - l_double * pt.u_ipol * y_val);
        dylm[base_lm * stride + col] = static_cast<FPTYPE>(dy_val);
        return;
    }

    const double normm_l = tables.normm[l_idx];
    const std::size_t lm_cos = base_lm + static_cast<std::size_t>(2 * m - 1);
    const std::size_t lm_sin = lm_cos + 1;

    const double y_cos = normm_l * pi_val * pt.c_cur;
    const double dr_cos = normm_l * (dpi_val * pt.c_cur + pi_val * pt.dc);
    const double dy_cos = pt.inv_r * (dr_cos - l_double * pt.u_ipol * y_cos);
    dylm[lm_cos * stride + col] = static_cast<FPTYPE>(dy_cos);

    const double y_sin = normm_l * pi_val * pt.s_cur;
    const double dr_sin = normm_l * (dpi_val * pt.s_cur + pi_val * pt.ds);
    const double dy_sin = pt.inv_r * (dr_sin - l_double * pt.u_ipol * y_sin);
    dylm[lm_sin * stride + col] = static_cast<FPTYPE>(dy_sin);
}

template <typename FPTYPE>
void eval_dylmr2_at_point(
    const int ig,
    const int ngy,
    const int lmax,
    const int ipol,
    const SolidHarmonicTables &tables,
    const FPTYPE *gk,
    FPTYPE *dylm)
{
    const double zero_norm_threshold = 1.0e-9;
    const std::size_t g_base = static_cast<std::size_t>(ig) * 3;
    const double gx = static_cast<double>(gk[g_base]);
    const double gy = static_cast<double>(gk[g_base + 1]);
    const double gz = static_cast<double>(gk[g_base + 2]);
    const double norm2 = gx * gx + gy * gy + gz * gz;
    const double norm = std::sqrt(norm2);

    if (norm <= zero_norm_threshold)
    {
        const std::size_t stride = static_cast<std::size_t>(ngy);
        const std::size_t col = static_cast<std::size_t>(ig);
        const int nylm = (lmax + 1) * (lmax + 1);
        for (int lm = 0; lm < nylm; ++lm)
        {
            const std::size_t row = static_cast<std::size_t>(lm);
            dylm[row * stride + col] = static_cast<FPTYPE>(0.0);
        }
        return;
    }

    const double inv_r = 1.0 / norm;
    const double ux = gx * inv_r;
    const double uy = gy * inv_r;
    const double uz = gz * inv_r;
    const double u_vec[3] = {ux, uy, uz};
    const double dz_mask = (ipol == 2) ? 1.0 : 0.0;

    SolidHarmonicPoint pt;
    pt.ig = ig;
    pt.ngy = ngy;
    pt.inv_r = inv_r;
    pt.u_ipol = u_vec[ipol];

    for (int m = 0; m <= lmax; ++m)
    {
        if (m > 0)
        {
            advance_azimuthal_harmonics(m, ipol, ux, uy, pt);
        }

        const std::size_t m_idx = static_cast<std::size_t>(m);
        double pi_prev2 = tables.diag_pi[m_idx];
        double dpi_prev2 = 0.0;
        store_solid_harmonic_derivative(m, m, pi_prev2, dpi_prev2, tables, pt, dylm);

        if (m + 1 > lmax)
        {
            continue;
        }

        const int l1 = m + 1;
        double pi_prev1 = tables.sub_coeff[m_idx] * uz * pi_prev2;
        double dpi_prev1 = dz_mask * tables.sub_coeff[m_idx] * pi_prev2;
        store_solid_harmonic_derivative(l1, m, pi_prev1, dpi_prev1, tables, pt, dylm);

        for (int l = m + 2; l <= lmax; ++l)
        {
            const std::size_t pos = static_cast<std::size_t>(l) * tables.num_l + m_idx;
            const double a_lm = tables.a_coeff[pos];
            const double b_lm = tables.b_coeff[pos];
            const double pi_cur = a_lm * uz * pi_prev1 - b_lm * pi_prev2;
            const double dpi_cur =
                a_lm * (dz_mask * pi_prev1 + uz * dpi_prev1) - b_lm * (2.0 * pt.u_ipol * pi_prev2 + dpi_prev2);

            store_solid_harmonic_derivative(l, m, pi_cur, dpi_cur, tables, pt, dylm);

            pi_prev2 = pi_prev1;
            pi_prev1 = pi_cur;
            dpi_prev2 = dpi_prev1;
            dpi_prev1 = dpi_cur;
        }
    }
}

} // namespace

template <typename FPTYPE, typename Device>
Nonlocal_maths<FPTYPE, Device>::Nonlocal_maths(const pseudopot_cell_vnl *nlpp_in, const UnitCell *ucell_in)
{
    this->device = base_device::get_device_type(this->ctx);
    this->nhtol_ = nlpp_in->nhtol;
    this->lmax_ = nlpp_in->lmaxkb;
    this->ucell_ = ucell_in;
}

template <typename FPTYPE, typename Device>
Nonlocal_maths<FPTYPE, Device>::Nonlocal_maths(
    const ModuleBase::matrix &nhtol, const int lmax, const UnitCell *ucell_in)
{
    this->device = base_device::get_device_type(this->ctx);
    this->nhtol_ = nhtol;
    this->lmax_ = lmax;
    this->ucell_ = ucell_in;
}

// prepare a memory block containing information of vector G+k, this function can be named as eval_q or eval_gk
// seems this operation is not on gpu
template <typename FPTYPE, typename Device>
std::vector<FPTYPE> Nonlocal_maths<FPTYPE, Device>::cal_gk(int ik, const ModulePW::PW_Basis_K *pw_basis)
{
    int npw = pw_basis->npwk[ik];
    std::vector<FPTYPE> gk(npw * 5);
    ModuleBase::Vector3<FPTYPE> q;
    for (int ig = 0; ig < npw; ++ig)
    {
        // written in memory block from 0 to 3*npw. This is like a matrix with npw rows and 3 columns
        q = pw_basis->getgpluskcar(ik, ig);
        gk[ig * 3] = q.x;
        gk[ig * 3 + 1] = q.y;
        gk[ig * 3 + 2] = q.z;
        // the following written in memory block from 3*npw to 5*npw, the excess 2*npw is for norm and 1/norm
        // for memory consecutive consideration, there are blocks storing the norm and 1/norm.
        FPTYPE norm = sqrt(q.norm2());
        gk[3 * npw + ig] = norm * this->ucell_->tpiba; // one line with length npw, storing the norm
        gk[4 * npw + ig] =
            norm < 1e-8 ? 0.0 : 1.0 / norm * this->ucell_->tpiba; // one line with length npw, storing 1/norm
    }
    return gk;
}

// tabulate the spherical haromonic functions up to lmax. The q vector is given as input.
// I would rather call this function as cal_ylm_cpu2gpu, distincting from the pure cpu implementation
template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::cal_ylm(
    int lmax,
    int npw,
    const FPTYPE *q,
    FPTYPE *ylm)
{
    const int ntot_ylm = (lmax + 1) * (lmax + 1);
    if (this->device == base_device::GpuDevice)
    {
        // alias
        using syncmem_var_h2d_op = base_device::memory::synchronize_memory_op<FPTYPE, Device, base_device::DEVICE_CPU>;
        // allocate
        std::vector<FPTYPE> ylm_cpu(ntot_ylm * npw);
        // calculate
        ModuleBase::YlmReal::Ylm_Real(cpu_ctx, ntot_ylm, npw, q, ylm_cpu.data());
        // send from cpu to gpu
        syncmem_var_h2d_op()(ylm, ylm_cpu.data(), ylm_cpu.size());
    }
    else
    {
        // calculate. Why not implement this logic branch inside some function???
        ModuleBase::YlmReal::Ylm_Real(cpu_ctx, ntot_ylm, npw, q, ylm);
    }
    return;
}

// Compute the Cartesian derivatives of real spherical harmonics with respect to the G vector.
// maybe called eval_dylmdq_cpu2gpu?
template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::cal_ylm_deri(
    int lmax,
    int npw,
    const FPTYPE *q,
    FPTYPE *out)
{
    const int ntot_ylm = (lmax + 1) * (lmax + 1);

    if (this->device == base_device::GpuDevice)
    {
        // alias
        using syncmem_var_h2d_op = base_device::memory::synchronize_memory_op<FPTYPE, Device, base_device::DEVICE_CPU>;
        // allocate
        std::vector<FPTYPE> dylmdq_cpu(3 * ntot_ylm * npw);
        // calculate
        for (int ipol = 0; ipol < 3; ipol++)
        {
            Nonlocal_maths<FPTYPE, Device>::dylmr2(ntot_ylm, npw, q, &dylmdq_cpu[ipol * ntot_ylm * npw], ipol);
        }
        // send from cpu to gpu
        syncmem_var_h2d_op()(out, dylmdq_cpu.data(), dylmdq_cpu.size());
    }
    else
    {
        for (int ipol = 0; ipol < 3; ipol++)
        {
            Nonlocal_maths<FPTYPE, Device>::dylmr2(ntot_ylm, npw, q, &out[ipol * ntot_ylm * npw], ipol);
        }
    }

    return;
}
// cal_pref
template <typename FPTYPE, typename Device>
std::vector<std::complex<FPTYPE>> Nonlocal_maths<FPTYPE, Device>::cal_pref(int it, const int nh)
{
    // nh is the total number of m-channels of the beta functions
    // for example, if angular momentum of beta functions are 0, 0, 1, 1, 1, 1, the nh will be
    // 1 + 1 + 3 + 3 + 3 + 3 = 14
    std::vector<std::complex<FPTYPE>> pref(nh);
    for (int ih = 0; ih < nh; ih++)
    {
        pref[ih] = std::pow(std::complex<FPTYPE>(0.0, -1.0), this->nhtol_(it, ih));
        // it is actually nh2l, which means to get the angular momentum...
    }
    return pref;
}

// cal_vkb
// cpu version first, gpu version later
template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::cal_vkb(
    int it,
    int ia,
    int npw,
    const FPTYPE *vq_in,
    const FPTYPE *ylm_in,
    const std::complex<FPTYPE> *sk_in,
    const std::complex<FPTYPE> *pref_in,
    std::complex<FPTYPE> *vkb_out)
{
    int ih = 0;
    // loop over all beta functions
    for (int ib = 0; ib < this->ucell_->atoms[it].ncpp.nbeta; ib++)
    {
        int l = this->nhtol_(it, ih);
        // loop over all m angular momentum
        for (int m = 0; m < 2 * l + 1; m++)
        {
            int lm = l * l + m;
            std::complex<FPTYPE> *vkb_ptr = &vkb_out[ih * npw];
            const FPTYPE *ylm_ptr = &ylm_in[lm * npw];
            const FPTYPE *vq_ptr = &vq_in[ib * npw];
            // loop over all G-vectors
            for (int ig = 0; ig < npw; ig++)
            {
                vkb_ptr[ig] = ylm_ptr[ig] * vq_ptr[ig] * sk_in[ig] * pref_in[ih];
            }
            ih++;
        }
    }
}

// cal_vkb
// cpu version first, gpu version later
template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::cal_vkb_deri(
    int it,
    int ia,
    int npw,
    int ipol,
    int jpol,
    const FPTYPE *vq_in,
    const FPTYPE *vq_deri_in,
    const FPTYPE *ylm_in,
    const FPTYPE *ylm_deri_in,
    const std::complex<FPTYPE> *sk_in,
    const std::complex<FPTYPE> *pref_in,
    const FPTYPE *gk_in,
    std::complex<FPTYPE> *vkb_out)
{
    const int x1 = (this->lmax_ + 1) * (this->lmax_ + 1);
    int ih = 0;
    // loop over all beta functions
    for (int nb = 0; nb < this->ucell_->atoms[it].ncpp.nbeta; nb++)
    {
        const int l = this->nhtol_(it, ih);
        // loop over all m angular momentum
        for (int m = 0; m < 2 * l + 1; m++)
        {
            const int lm = l * l + m;
            std::complex<FPTYPE> *vkb_ptr = &vkb_out[ih * npw];
            const FPTYPE *ylm_ptr = &ylm_in[lm * npw];
            const FPTYPE *vq_ptr = &vq_in[nb * npw];
            // set vkb to zero
            for (int ig = 0; ig < npw; ig++)
            {
                vkb_ptr[ig] = std::complex<FPTYPE>(0.0, 0.0);
            }
            // first term: ylm * vq * sk * pref
            // loop over all G-vectors
            if (ipol == jpol)
            {
                for (int ig = 0; ig < npw; ig++)
                {
                    vkb_ptr[ig] -= ylm_ptr[ig] * vq_ptr[ig] * sk_in[ig] * pref_in[ih];
                }
            }
            // second term: ylm_deri * vq_deri * sk * pref
            //  loop over all G-vectors
            const FPTYPE *ylm_deri_ptr1 = &ylm_deri_in[(ipol * x1 + lm) * npw];
            const FPTYPE *ylm_deri_ptr2 = &ylm_deri_in[(jpol * x1 + lm) * npw];
            const FPTYPE *vq_deri_ptr = &vq_deri_in[nb * npw];
            const FPTYPE *qnorm = &gk_in[4 * npw];
            for (int ig = 0; ig < npw; ig++)
            {
                vkb_ptr[ig] -= (gk_in[ig * 3 + ipol] * ylm_deri_ptr2[ig] + gk_in[ig * 3 + jpol] * ylm_deri_ptr1[ig]) *
                               vq_ptr[ig] * sk_in[ig] * pref_in[ih];
            }
            // third term: ylm * vq_deri * sk * pref
            //  loop over all G-vectors
            for (int ig = 0; ig < npw; ig++)
            {
                vkb_ptr[ig] -= 2.0 * ylm_ptr[ig] * vq_deri_ptr[ig] * sk_in[ig] * pref_in[ih] * gk_in[ig * 3 + ipol] *
                               gk_in[ig * 3 + jpol] * qnorm[ig];
            }
            ih++;
        }
    }
}

template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::prepare_vkb_ptr(
    int nbeta,
    double *nhtol,
    int nhtol_nc,
    int npw,
    int it,
    std::complex<FPTYPE> *vkb_out,
    std::complex<FPTYPE> **vkb_ptrs,
    FPTYPE *ylm_in,
    FPTYPE **ylm_ptrs,
    FPTYPE *vq_in,
    FPTYPE **vq_ptrs)
{
    // std::complex<FPTYPE>** vkb_ptrs[nh];
    // const FPTYPE** ylm_ptrs[nh];
    // const FPTYPE** vq_ptrs[nh];
    int ih = 0;
    for (int nb = 0; nb < nbeta; nb++)
    {
        int l = nhtol[it * nhtol_nc + ih];
        for (int m = 0; m < 2 * l + 1; m++)
        {
            int lm = l * l + m;
            vkb_ptrs[ih] = &vkb_out[ih * npw];
            ylm_ptrs[ih] = &ylm_in[lm * npw];
            vq_ptrs[ih] = &vq_in[nb * npw];
            ih++;
        }
    }
}

template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::cal_dvkb_index(
    const int nbeta,
    const double *nhtol,
    const int nhtol_nc,
    const int npw,
    const int it,
    const int ipol,
    const int jpol,
    int *indexes)
{
    int ih = 0;
    const int x1 = (this->lmax_ + 1) * (this->lmax_ + 1);
    for (int nb = 0; nb < nbeta; nb++)
    {
        int l = nhtol[it * nhtol_nc + ih];
        for (int m = 0; m < 2 * l + 1; m++)
        {
            // std::cout << "in function cal_dvkb_index, nhtol(" << it << ", " << ih << ") = " << l << std::endl;
            int lm = l * l + m;
            indexes[ih * 4] = lm;     // the index of ylm matrix, for given l and m, together with ig to get value
            indexes[ih * 4 + 1] = nb; // the iproj of present atom type
            indexes[ih * 4 + 2] = (ipol * x1 + lm);
            indexes[ih * 4 + 3] = (jpol * x1 + lm);

            ih++;
        }
    }
}

template <typename FPTYPE, typename Device>
void Nonlocal_maths<FPTYPE, Device>::dylmr2(
    const int nylm,
    const int ngy,
    const FPTYPE *gk,
    FPTYPE *dylm,
    const int ipol)
{
    if (ngy <= 0 || nylm <= 0)
    {
        return;
    }
    if (ipol < 0 || ipol >= 3)
    {
        ModuleBase::WARNING_QUIT("Nonlocal_maths::dylmr2", "ipol must be 0, 1, or 2.");
    }

    // Analytic Cartesian derivative of real spherical harmonics Y_lm(g / |g|)
    // via regular solid harmonics R_lm(g) = |g|^l Y_lm(g / |g|):
    //   dY_lm / dg_a = (1 / |g|) * (dR_lm / du_a|_{u = g/|g|} - l * u_a * Y_lm(u))
    // Evaluating the scaled solid Legendre recurrence and harmonic (x + i y)^m
    // polynomials directly in Cartesian coordinates avoids spherical-coordinate
    // pole singularities along the z-axis and finite-difference truncation error.
    const int lmax = resolve_lmax_from_nylm(nylm);
    const SolidHarmonicTables tables = build_solid_harmonic_tables(lmax);

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int ig = 0; ig < ngy; ++ig)
    {
        eval_dylmr2_at_point(ig, ngy, lmax, ipol, tables, gk, dylm);
    }
}

template <typename FPTYPE, typename Device>
FPTYPE Nonlocal_maths<FPTYPE, Device>::Polynomial_Interpolation_nl(
    const ModuleBase::realArray &table,
    const int &dim1,
    const int &dim2,
    const FPTYPE &table_interval,
    const FPTYPE &x // input value
)
{

    assert(table_interval > 0.0);
    const FPTYPE position = x / table_interval;
    const int iq = static_cast<int>(position);

    const FPTYPE x0 = position - static_cast<FPTYPE>(iq);
    const FPTYPE x1 = 1.0 - x0;
    const FPTYPE x2 = 2.0 - x0;
    const FPTYPE x3 = 3.0 - x0;
    const FPTYPE y = (table(dim1, dim2, iq) * (-x2 * x3 - x1 * x3 - x1 * x2) / 6.0 +
                         table(dim1, dim2, iq + 1) * (+x2 * x3 - x0 * x3 - x0 * x2) / 2.0 -
                         table(dim1, dim2, iq + 2) * (+x1 * x3 - x0 * x3 - x0 * x1) / 2.0 +
                         table(dim1, dim2, iq + 3) * (+x1 * x2 - x0 * x2 - x0 * x1) / 6.0) /
                     table_interval;

    return y;
}

// Explicit template instantiation
template class Nonlocal_maths<double, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Nonlocal_maths<double, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
