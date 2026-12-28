#ifndef CAL_PDOS_H
#define CAL_PDOS_H
#include <vector>

namespace ModuleIO
{
/// Gaussian PDOS kernel in states/eV; kweight already includes spin degeneracy.
/// No occupation factor: empty eigenstates contribute to DOS too.
void cal_pdos_gaussian(std::vector<double>& gaussian, double eigenvalue_ev,
                       double emin, double de, double sigma, double kweight);
}
#endif
