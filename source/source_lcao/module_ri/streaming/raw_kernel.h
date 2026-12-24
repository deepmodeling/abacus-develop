#ifndef ABACUS_RIRS_RAW_KERNEL_H
#define ABACUS_RIRS_RAW_KERNEL_H
#include "sphere_fit.h"
namespace rirs
{
inline Row metric_eigenvectors(Row a,int p,Row& spectrum)
{
    LocalSolver solver;
    Buffer d;
    Buffer w;
    d.load(a);
    w.reserve(p);
    solver.diagonalize(p,d.data,w.data);
    spectrum.resize(p);
    if (cudaMemcpy(spectrum.data(),w.data,p*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess ||
        cudaMemcpy(a.data(),d.data,a.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("Bloch eigensystem download");
    return a;
}

}
#endif
