#include "overlap_fold.h"

#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/matrix3.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"

namespace
{

void add_spatial_block(
    const std::vector<std::complex<double>> &spatial,
    const int row_begin,
    const int col_begin,
    const int row_size,
    const int col_size,
    const int npol,
    std::complex<double> *sk,
    const int sk_ld,
    const int sk_type)
{
    for (int spin = 0; spin < npol; ++spin)
    {
        for (int irow = 0; irow < row_size; ++irow)
        {
            for (int icol = 0; icol < col_size; ++icol)
            {
                const int spatial_index = irow * col_size + icol;
                const int output_row = npol * row_begin + npol * irow + spin;
                const int output_col = npol * col_begin + npol * icol + spin;
                if (sk_type == 0)
                {
                    sk[output_row * sk_ld + output_col] += spatial[spatial_index];
                }
                else
                {
                    sk[output_col * sk_ld + output_row] += spatial[spatial_index];
                }
            }
        }
    }
}

void fold_overlap_with_phase(
    const hamilt::HContainer<double> &sR,
    const int npol,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> *phase_hybrid,
    const int sk_ld,
    const int sk_type)
{
    if (npol == 1)
    {
        for (int iap = 0; iap < sR.size_atom_pairs(); ++iap)
        {
            hamilt::AtomPair<double> &pair = sR.get_atom_pair(iap);
            for (int iR = 0; iR < pair.get_R_size(); ++iR)
            {
                const ModuleBase::Vector3<int> r_index = pair.get_R_index(iR);
                const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);
                const double arg = (kvec_d * dR) * ModuleBase::TWO_PI;
                double sinp = 0.0;
                double cosp = 0.0;
                ModuleBase::libm::sincos(arg, &sinp, &cosp);
                std::complex<double> kphase(cosp, sinp);
                kphase *= phase_hybrid->at(r_index);
                pair.add_to_matrix(iR, sk, sk_ld, kphase, sk_type);
            }
        }
        return;
    }
    if (npol != 2)
    {
        ModuleBase::WARNING_QUIT("fold_overlap_with_phase", "Overlap folding supports npol = 1 or 2.");
    }
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iap = 0; iap < sR.size_atom_pairs(); ++iap)
    {
        hamilt::AtomPair<double> &pair = sR.get_atom_pair(iap);
        const int row_size = pair.get_row_size();
        const int col_size = pair.get_col_size();
        std::vector<std::complex<double>> spatial(row_size * col_size, 0.0);
        for (int iR = 0; iR < pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> r_index = pair.get_R_index(iR);
            const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);
            const double arg = (kvec_d * dR) * ModuleBase::TWO_PI;
            double sinp = 0.0;
            double cosp = 0.0;
            ModuleBase::libm::sincos(arg, &sinp, &cosp);
            std::complex<double> kphase(cosp, sinp);
            if (phase_hybrid != nullptr)
            {
                kphase *= phase_hybrid->at(r_index);
            }
            const double *sr_values = pair.get_pointer(iR);
            for (int index = 0; index < row_size * col_size; ++index)
            {
                spatial[index] += kphase * sr_values[index];
            }
        }
        const int row_begin = pair.get_begin_row();
        const int col_begin = pair.get_begin_col();
        add_spatial_block(spatial, row_begin, col_begin, row_size, col_size, npol, sk, sk_ld, sk_type);
    }
}

void fold_partial_overlap(
    const hamilt::HContainer<double> &sR,
    const ModuleBase::Matrix3 &latvec,
    const double lat0,
    const int npol,
    std::complex<double> *partial_sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> *phase_hybrid,
    const int ix,
    const int sk_ld,
    const int sk_type)
{
    if (npol != 1 && npol != 2)
    {
        ModuleBase::WARNING_QUIT("fold_partial_overlap", "Overlap folding supports npol = 1 or 2.");
    }
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iap = 0; iap < sR.size_atom_pairs(); ++iap)
    {
        hamilt::AtomPair<double> &pair = sR.get_atom_pair(iap);
        const int row_size = pair.get_row_size();
        const int col_size = pair.get_col_size();
        std::vector<std::complex<double>> partial(row_size * col_size, 0.0);
        for (int iR = 0; iR < pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> r_index = pair.get_R_index(iR);
            const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);
            const double arg = (kvec_d * dR) * ModuleBase::TWO_PI;
            double sinp = 0.0;
            double cosp = 0.0;
            ModuleBase::libm::sincos(arg, &sinp, &cosp);
            std::complex<double> factor(cosp, sinp);
            if (phase_hybrid != nullptr)
            {
                factor *= phase_hybrid->at(r_index);
            }
            const ModuleBase::Vector3<double> dR_car = dR * latvec * lat0;
            factor *= ModuleBase::IMAG_UNIT * std::complex<double>(dR_car[ix]);
            const double *sr_values = pair.get_pointer(iR);
            for (int index = 0; index < row_size * col_size; ++index)
            {
                partial[index] += factor * sr_values[index];
            }
        }
        const int row_begin = pair.get_begin_row();
        const int col_begin = pair.get_begin_col();
        add_spatial_block(partial, row_begin, col_begin, row_size, col_size, npol, partial_sk, sk_ld, sk_type);
    }
}

std::unique_ptr<hamilt::HContainer<std::complex<double>>> expand_overlap_spinor(
    const hamilt::HContainer<double> &sR, const Parallel_Orbitals *spinor_paraV)
{
    if (spinor_paraV == nullptr)
    {
        ModuleBase::WARNING_QUIT("expand_overlap_spinor", "The spinor matrix layout is missing.");
    }
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> spinor(
        new hamilt::HContainer<std::complex<double>>(spinor_paraV));
    for (int iap = 0; iap < sR.size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<double> &pair = sR.get_atom_pair(iap);
        const int iat1 = pair.get_atom_i();
        const int iat2 = pair.get_atom_j();
        for (int iR = 0; iR < pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> r_index = pair.get_R_index(iR);
            hamilt::AtomPair<std::complex<double>> spinor_pair(iat1, iat2, r_index, spinor_paraV);
            spinor->insert_pair(spinor_pair);
        }
    }
    spinor->allocate(nullptr, true);

    for (int iap = 0; iap < sR.size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<double> &pair = sR.get_atom_pair(iap);
        hamilt::AtomPair<std::complex<double>> *spinor_pair = spinor->find_pair(pair.get_atom_i(), pair.get_atom_j());
        for (int iR = 0; iR < pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> r_index = pair.get_R_index(iR);
            hamilt::BaseMatrix<std::complex<double>> *output = spinor_pair->find_matrix(r_index);
            const double *input = pair.get_pointer(iR);
            for (int irow = 0; irow < pair.get_row_size(); ++irow)
            {
                for (int icol = 0; icol < pair.get_col_size(); ++icol)
                {
                    const double value = input[irow * pair.get_col_size() + icol];
                    for (int spin = 0; spin < 2; ++spin)
                    {
                        output->get_value(2 * irow + spin, 2 * icol + spin) = value;
                    }
                }
            }
        }
    }
    return spinor;
}

} // namespace

namespace hamilt
{

void folding_overlap(
    const HContainer<double> &sR,
    const int,
    double *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int sk_ld,
    const int sk_type)
{
    folding_HR(sR, sk, kvec_d, sk_ld, sk_type);
}

void folding_overlap(
    const HContainer<double> &sR,
    const int npol,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int sk_ld,
    const int sk_type)
{
    if (npol == 1)
    {
        folding_HR(sR, sk, kvec_d, sk_ld, sk_type);
        return;
    }
    fold_overlap_with_phase(sR, npol, sk, kvec_d, nullptr, sk_ld, sk_type);
}

void folding_overlap(
    const HContainer<std::complex<double>> &sR,
    const int,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int sk_ld,
    const int sk_type)
{
    folding_HR(sR, sk, kvec_d, sk_ld, sk_type);
}

void folding_overlap_hybrid(
    const HContainer<double> &sR,
    const int npol,
    std::complex<double> *sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> &phase_hybrid,
    const int sk_ld,
    const int sk_type)
{
    fold_overlap_with_phase(sR, npol, sk, kvec_d, &phase_hybrid, sk_ld, sk_type);
}

void folding_partial_overlap(
    const HContainer<double> &sR,
    const ModuleBase::Matrix3 &latvec,
    const double lat0,
    const int npol,
    std::complex<double> *partial_sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const int ix,
    const int sk_ld,
    const int sk_type)
{
    fold_partial_overlap(sR, latvec, lat0, npol, partial_sk, kvec_d, nullptr, ix, sk_ld, sk_type);
}

void folding_partial_overlap_hybrid(
    const HContainer<double> &sR,
    const ModuleBase::Matrix3 &latvec,
    const double lat0,
    const int npol,
    std::complex<double> *partial_sk,
    const ModuleBase::Vector3<double> &kvec_d,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> &phase_hybrid,
    const int ix,
    const int sk_ld,
    const int sk_type)
{
    fold_partial_overlap(sR, latvec, lat0, npol, partial_sk, kvec_d, &phase_hybrid, ix, sk_ld, sk_type);
}

template <>
std::unique_ptr<HContainer<double>> make_output_overlap<double>(const HContainer<double> &sR, const Parallel_Orbitals *)
{
    std::unique_ptr<HContainer<double>> output(new HContainer<double>(sR));
    output->add_value_intersection(sR);
    return output;
}

template <>
std::unique_ptr<HContainer<std::complex<double>>> make_output_overlap<std::complex<double>>(
    const HContainer<double> &sR, const Parallel_Orbitals *spinor_paraV)
{
    return expand_overlap_spinor(sR, spinor_paraV);
}

} // namespace hamilt
