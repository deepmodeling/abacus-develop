#include "dftu_nao_occ_legacy_mix.h"

namespace DFTU_LCAO
{
namespace detail
{
// Legacy LCAO dft_plus_u=2 only: keep the original k/gamma linear-mixing kernel.
// Mix the newly projected nested matrix with its saved previous input. For
// nspin=1/2 retain both stored spin channels; nspin=4 retains one spinor block.
// Onsite dft_plus_u=1 and PW do not use this legacy kernel.
void mix_plain(
    std::vector<std::vector<std::vector<ModuleBase::matrix>>> &occ_mat,
    const std::vector<std::vector<std::vector<ModuleBase::matrix>>> &occ_mat_save,
    const UnitCell &cell,
    const std::vector<int> &l_channel,
    const int nspin,
    const double beta)
{
    for (int T = 0; T < cell.ntype; T++)
    {
        const int target_l = l_channel[T];
        if (target_l == -1)
        {
            continue;
        }
        for (int I = 0; I < cell.atoms[T].na; I++)
        {
            const int iat = cell.itia2iat(T, I);
            const int nchan = (nspin == 4) ? 1 : 2;
            for (int is = 0; is < nchan; is++)
            {
                ModuleBase::matrix &occ = occ_mat[iat][target_l][is];
                const ModuleBase::matrix &occ_save = occ_mat_save[iat][target_l][is];
                const int size = occ.nr * occ.nc;
                for (int mm = 0; mm < size; mm++)
                {
                    occ.c[mm] = occ.c[mm] * beta + occ_save.c[mm] * (1.0 - beta);
                }
            }
        }
    }
}

} // namespace detail
} // namespace DFTU_LCAO
