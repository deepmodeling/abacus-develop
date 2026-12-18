#ifndef PW_HYBRID_SOURCE_H
#define PW_HYBRID_SOURCE_H

#include "source_base/matrix.h"

#include <fstream>
#include <string>
#include <vector>

namespace pw
{
// Metadata already present in the existing binary PW wavefunction format.
struct ExxSourceHeader
{
    int ik;
    int nks;
    int npw;
    int nbands;
    double kvec_c[3];
    double weight;
    double ecutwfc;
    double lat0;
    double tpiba;
};

ExxSourceHeader read_exx_source_header(std::istream &in, int npol);

//! Preserve the k-weighted occupations produced by the source SCF smearing.
void read_exx_source_occupations(
    std::istream &in,
    const std::vector<ExxSourceHeader> &headers,
    int nspin,
    const std::string &smearing,
    ModuleBase::matrix &weights);

//! Open the unique source occupation file. Return 0 for fixed names or the ionic step for numbered names.
int open_exx_occ(const std::string &directory, int out_app_flag, std::ifstream *in);

//! Read the final electronic iteration from the occupation file header.
int read_occ_iter(std::istream &in);

} // namespace pw
#endif
