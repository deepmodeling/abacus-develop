#ifndef MAGNETISM_H
#define MAGNETISM_H

#include "source_base/global_function.h"
#include "source_base/vector3.h"
#include <vector>

/**
 * @brief Class for magnetism calculations.
 */
class Magnetism
{
public:
    /// @brief Constructor
    Magnetism();
    /// @brief Destructor
    ~Magnetism();

    /// @brief notice : bcast (MPI operation) is done in unitcell
    std::vector<double> start_mag;

    /// @brief Signed total spin magnetic moment for nspin=2: N_up - N_down, in Bohr magnetons per cell.
    double tot_mag;

    /// @brief Total spin magnetic moment vector for nspin=4, in Bohr magnetons per cell.
    double tot_mag_nc[3]={0.0};

    /// @brief Integral of the local spin magnetic moment density magnitude, in Bohr magnetons per cell.
    /// Uses |n_up - n_down| for nspin=2 and the local vector magnitude for nspin=4; not an average or |tot_mag|.
    double abs_mag;

    /**
     * @brief Integrate total and absolute spin magnetic moments over the simulation cell.
     *
     * @param omega unit cell volume
     * @param nrxx number of grid points in real space
     * @param nxyz total number of grid points
     * @param rho charge density
     * @param nspin number of spin states
     * @param two_fermi whether to use two Fermi levels
     * @param nelec total number of electrons
     * @param nelec_spin number of electrons per spin channel
     */
    void compute_mag(const double& omega,
            const int& nrxx,
            const int& nxyz,
            const double* const * rho,
            const int& nspin,
            const bool& two_fermi,
            const double& nelec,
            double* nelec_spin);

    /// @brief ux_
    double ux_[3]={0.0};

    /// @brief lsign_
    bool lsign_=false;

};

/**
 * @brief A comment about variables nelup, neldw, multiplicity and tot_mag.
 *
 * All these variables contain the same information and must be kept harmonized.
 * Variables nelup and neldw will be removed in future versions of the code.
 * Variables multiplicity and tot_mag, though redundent will probably
 * coexist since multiplicity is the more natural way (?)for defining the spin
 * configuratio in the quantum-chemistry community while tot_mag is
 * more natural (?) when dealing with extended systems.
 */

#endif
